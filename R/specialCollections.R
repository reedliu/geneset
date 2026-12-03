#' Get signed regulons or weighted pathway signatures
#'
#' @param source CollecTRI transcription factor regulons or PROGENy footprints.
#' @param org Human or mouse. CollecTRI uses the native human regulons.
#' @param top Maximum number of targets per PROGENy pathway, ranked by p-value.
#' @param version A release ID from \code{annotationVersions()} or `"latest"`.
#' @param data_dir Data cache location.
#' @param offline Use cached data without accessing the network.
#' @return A gene-set object with a `network` table that retains signed
#'   CollecTRI directions or numeric PROGENy weights and p-values.
#' @details PROGENy uses the versioned OSS snapshot when available.
#'   CollecTRI and the PROGENy upstream fallback use a local cache.
#'   For direct access, use \code{getCollecTRI()} or \code{getPROGENy()}.
#' @export
getRegulatorySet <- function(source = c("collectri", "progeny"), org = "human",
                             top = 500L, version = NULL, data_dir = NULL, offline = FALSE) {
  read_regulatory_sets(match.arg(source), org, top, version, data_dir, offline)
}

#' Get signed transcription factor regulons from CollecTRI
#'
#' @inheritParams getRegulatorySet
#' @param org Human.
#' @return A gene-set object using gene symbols, with signed interactions in `network`.
#' @md
#' @export
getCollecTRI <- function(org = "human", version = NULL, data_dir = NULL, offline = FALSE) {
  read_regulatory_sets("collectri", org, 500L, version, data_dir, offline)
}

#' Get weighted pathway footprints from PROGENy
#'
#' @inheritParams getRegulatorySet
#' @param org Human or mouse.
#' @return A gene-set object using gene symbols, with weights and p-values in `network`.
#' @md
#' @export
getPROGENy <- function(org = "human", top = 500L, version = NULL, data_dir = NULL,
                       offline = FALSE) {
  read_regulatory_sets("progeny", org, top, version, data_dir, offline)
}

read_regulatory_sets <- function(source, org, top, version, data_dir, offline) {
  org <- collection_organism(org, source)
  if (!is.numeric(top) || length(top) != 1L || !is.finite(top) ||
      top < 1 || top != floor(top) || top > .Machine$integer.max) {
    stop("'top' must be a positive integer.", call. = FALSE)
  }
  result <- if (source == "progeny") {
    pins <- getOption("geneset.annotation_versions")
    if (is.null(version) && source %in% names(pins)) version <- pins[[source]]
    read_published_progeny(org, version, data_dir, offline)
  }
  if (is.null(result)) {
    result <- read_special_collection(source, org, version, data_dir, offline, function() {
      regulatory_payload(source, org)
    })
  } else {
    upstream_annotation_message(attr(result, "annotation"))
  }
  network <- result$network
  if (source == "progeny") {
    selected <- lapply(split(seq_len(nrow(network)), network$source), utils::head, n = top)
    network <- network[unlist(selected, use.names = FALSE), , drop = FALSE]
  }
  output <- collection_gene_sets(network$source, network$target, org, source)
  output$network <- network
  attr(output, "annotation") <- attr(result, "annotation")
  invisible(output)
}

regulatory_payload <- function(source, org, revision = NULL) {
  loaded <- if (source == "collectri") read_collectri_network() else read_progeny_model(org, revision)
  network <- loaded$network
  columns <- if (source == "collectri") c("source", "target", "mor") else {
    c("source", "target", "weight", "p_value")
  }
  if (!all(columns %in% names(network)) || !nrow(network) ||
      anyNA(network[columns]) || any(!nzchar(network$source) | !nzchar(network$target)) ||
      !all(vapply(network[columns[-c(1L, 2L)]], function(x) {
        is.numeric(x) && all(is.finite(x))
      }, logical(1)))) {
    stop("Unexpected ", source, " network format.", call. = FALSE)
  }
  network <- unique(network[columns])
  if (source == "progeny") {
    network <- network[order(network$source, network$p_value, network$target), , drop = FALSE]
    network <- network[!duplicated(network[c("source", "target")]), , drop = FALSE]
  } else {
    network <- network[order(network$source, network$target, network$mor), , drop = FALSE]
  }
  rownames(network) <- NULL
  list(network = network, upstream = loaded$upstream)
}

progeny_snapshot_paths <- function(org) {
  c(network = paste0(org, "_network.fst"))
}

read_published_progeny <- function(org, version, data_dir, offline) {
  pin <- if (!identical(version, "latest")) version
  if (!is.null(pin) && (!is.character(pin) || length(pin) != 1L || is.na(pin) ||
      !grepl("^\\d{4}-\\d{2}-\\d{2}-[0-9a-f]{12}$", pin))) {
    stop("Invalid PROGENy release ID.", call. = FALSE)
  }

  for (base in annotation_base_urls("progeny")) {
    result <- read_published_gene_sets("progeny", progeny_snapshot_paths(org), data_dir,
                                       NULL, pin, base, offline = offline)
    if (!is.null(result)) return(result)
  }
  NULL
}

read_collectri_network <- function() {
  url <- paste0("https://omnipathdb.org/interactions?datasets=collectri",
                "&resources=CollecTRI&genesymbols=1&fields=evidences&loops=1")
  file <- tempfile(fileext = ".tsv")
  on.exit(unlink(file))
  if (!geneset_download(url, file, dirname(file))) stop("CollecTRI download failed.")
  table <- utils::read.delim(file, quote = "", check.names = FALSE, colClasses = "character",
                            encoding = "UTF-8")
  fields <- c("source_genesymbol", "target_genesymbol", "evidences")
  if (!all(fields %in% names(table))) stop("Unexpected OmniPath interaction table.")
  signs <- lapply(table$evidences, function(json) {
    evidence <- jsonlite::fromJSON(json, simplifyVector = FALSE)
    has_collectri <- function(items) any(vapply(items, function(item) {
      identical(item$dataset, "collectri") && identical(item$resource, "CollecTRI")
    }, logical(1)))
    c(1L, -1L)[c(has_collectri(evidence$positive), has_collectri(evidence$negative))]
  })
  network <- data.frame(source = rep(table$source_genesymbol, lengths(signs)),
                        target = rep(table$target_genesymbol, lengths(signs)),
                        mor = as.integer(unlist(signs, use.names = FALSE)))
  list(network = network, upstream = list(provider = "OmniPath", url = url,
                                          citation = "10.1093/nar/gkad841"))
}

read_progeny_model <- function(org, revision = NULL) {
  if (is.null(revision)) revision <- "c10e270121fb01b5cec6c078013f8991d66efba5"
  name <- paste0("model_", org, "_full")
  url <- paste0("https://raw.githubusercontent.com/saezlab/progeny/", revision,
                "/data/", name, ".rda")
  file <- tempfile(fileext = ".rda")
  on.exit(unlink(file))
  if (!geneset_download(url, file, dirname(file))) stop("PROGENy download failed.")
  model <- new.env(parent = emptyenv())
  if (!identical(load(file, envir = model), name) || !is.data.frame(model[[name]])) {
    stop("Unexpected PROGENy model.")
  }
  network <- model[[name]]
  network <- data.frame(source = as.character(network$pathway), target = as.character(network$gene),
                        weight = network$weight, p_value = network$p.value)
  list(network = network, upstream = list(provider = "PROGENy", version = revision, url = url,
                                          citation = "10.1038/s41467-017-02391-6"))
}

#' Get brain cell-type marker sets from PanglaoDB
#'
#' @param org Human or mouse.
#' @param version A locally cached release ID or `"latest"`.
#' @param data_dir Data cache location.
#' @param offline Use cached data without connecting to PanglaoDB.
#' @return A gene-set object using gene symbols and a `markers` table.
#' @details Selects PanglaoDB entries labelled Brain with the requested species.
#'   Mouse symbols are mapped from the supplied human gene symbols using
#'   babelgene. The reference organ is Brain. Anatomical subregions and
#'   developmental stages are unavailable in this input.
#' @export
getPanglaoDB <- function(org = "human", version = NULL, data_dir = NULL, offline = FALSE) {
  source <- "brain_markers"
  org <- collection_organism(org, source)
  result <- read_special_collection(source, org, version, data_dir, offline, function() {
    brain_marker_payload(org)
  })
  markers <- result$markers
  output <- collection_gene_sets(markers$cell_type, markers$gene, org, source)
  output$markers <- markers
  attr(output, "annotation") <- attr(result, "annotation")
  invisible(output)
}

#' Get brain cell-type markers from PanglaoDB
#'
#' @inheritParams getPanglaoDB
#' @return A gene-set object with a `markers` table.
#' @seealso \code{getPanglaoDB()}
#' @export
getBrainMarkers <- getPanglaoDB

brain_marker_payload <- function(org,
    url = "https://panglaodb.se/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz",
    official_date = "2020-03-27", file = NULL) {
  if (is.null(file)) {
    file <- tempfile(fileext = ".tsv.gz")
    on.exit(unlink(file), add = TRUE)
    if (!geneset_download(url, file, dirname(file))) stop("PanglaoDB download failed.")
  }
  upstream <- list(provider = "PanglaoDB", version = official_date,
                   url = url, sha256 = annotation_sha256(file))
  table <- utils::read.delim(file, check.names = FALSE, colClasses = "character")
  fields <- c("species", "organ", "cell type", "official gene symbol", "canonical marker")
  if (!all(fields %in% names(table))) stop("Unexpected PanglaoDB marker table.")
  species <- if (org == "human") "Hs" else "Mm"
  keep <- table$organ %in% "Brain" &
    grepl(paste0("(^| )", species, "( |$)"), table$species)
  markers <- unique(data.frame(cell_type = table[["cell type"]][keep],
                               gene = table[["official gene symbol"]][keep],
                               canonical = table[["canonical marker"]][keep] %in% "1",
                               region = "Brain", developmental_stage = NA_character_))
  if (org == "mouse") {
    orthologs <- babelgene::orthologs(unique(markers$gene), species = "mouse")
    mapped <- merge(markers, orthologs[c("human_symbol", "symbol")],
                    by.x = "gene", by.y = "human_symbol")
    mapped$human_symbol <- mapped$gene
    mapped$gene <- mapped$symbol
    mapped$symbol <- NULL
    upstream$orthology_version <- as.character(utils::packageVersion("babelgene"))
    upstream$unmapped_human_symbols <- length(setdiff(markers$gene, mapped$human_symbol))
    markers <- mapped
  }
  if (!nrow(markers)) stop("No usable brain marker associations in PanglaoDB.")
  markers <- markers[order(markers$cell_type, markers$gene), , drop = FALSE]
  rownames(markers) <- NULL
  list(markers = markers, upstream = upstream)
}

collection_gene_sets <- function(group, gene, org, source) {
  names <- unique(group)
  list(geneset = unique(data.frame(id = group, gene = gene)),
       geneset_name = data.frame(id = names, name = names),
       organism = paste0(org, " (", source, ")"), type = source)
}

collection_organism <- function(org, source) {
  key <- catalog_species_key(custom_go_label(org, "org"))
  aliases <- c(human = "human", "homo sapiens" = "human", hsa = "human", "9606" = "human",
               mouse = "mouse", "mus musculus" = "mouse", mmu = "mouse", "10090" = "mouse")
  if (!key %in% names(aliases) || (source == "collectri" && aliases[[key]] != "human")) {
    stop(if (source == "collectri") "CollecTRI supports native human regulons." else
      "Choose human or mouse.", call. = FALSE)
  }
  aliases[[key]]
}

special_collection_dir <- function(source, org, data_dir) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  file.path(data_dir, "upstream", source, org)
}

special_collection_metadata <- function(cache) {
  files <- sort(list.files(cache, pattern = "^[0-9-]+-[0-9a-f]{12}[.]rds$", full.names = TRUE),
                decreasing = TRUE)
  lapply(files, function(file) {
    tryCatch({
      saved <- readRDS(file)
      info <- saved$annotation
      if (identical(basename(file), paste0(annotation_release_id(info), ".rds")) &&
          identical(info$sha256, digest::digest(saved$payload, algo = "sha256"))) saved
    }, error = function(e) NULL)
  })
}

read_special_collection <- function(source, org, version, data_dir, offline, fetch, refresh = FALSE) {
  cache <- special_collection_dir(source, org, data_dir)
  records <- Filter(Negate(is.null), special_collection_metadata(cache))
  pinned <- !is.null(version) && !identical(version, "latest")
  selected <- if (length(records)) records[[1L]]
  if (pinned) {
    releases <- vapply(records, function(record) annotation_release_id(record$annotation), "")
    if (!version %in% releases) stop("Requested ", source, " release is absent from the cache.")
    selected <- records[[match(version, releases)]]
  } else if (!offline && (refresh || is.null(selected) ||
                          Sys.Date() - as.Date(file.mtime(file.path(cache, paste0(
                            annotation_release_id(selected$annotation), ".rds")))) >= 30L)) {
    selected <- tryCatch({
      payload <- fetch()
      hash <- digest::digest(payload, algo = "sha256")
      if (!is.null(selected) && identical(selected$annotation$sha256, hash)) {
        path <- file.path(cache, paste0(annotation_release_id(selected$annotation), ".rds"))
        Sys.setFileTime(path, Sys.time())
        selected
      } else {
        info <- list(source = source, date = format(Sys.Date(), "%Y-%m-%d"),
                     version = substr(hash, 1L, 12L), sha256 = hash, id_type = "SYMBOL",
                     upstream = payload$upstream, downloaded_date = format(Sys.Date(), "%Y-%m-%d"),
                     official_date = if (source == "brain_markers") payload$upstream$version)
        save <- list(annotation = info, payload = payload)
        make_dir(cache)
        staged <- tempfile(tmpdir = cache)
        on.exit(unlink(staged), add = TRUE)
        saveRDS(save, staged)
        path <- file.path(cache, paste0(annotation_release_id(info), ".rds"))
        if (!file.rename(staged, path) && !file.exists(path)) {
          stop("Could not save the ", source, " snapshot.")
        }
        save
      }
    }, error = function(e) {
      if (is.null(selected) || refresh) stop(conditionMessage(e), call. = FALSE)
      warning("Using cached ", source, " after update failed: ", conditionMessage(e), call. = FALSE)
      selected
    })
  }
  if (is.null(selected)) stop("No cached ", source, " snapshot is available.", call. = FALSE)
  info <- selected$annotation
  path <- file.path(cache, paste0(annotation_release_id(info), ".rds"))
  info$checked_date <- format(file.mtime(path), "%Y-%m-%d")
  upstream_annotation_message(info)
  structure(selected$payload, annotation = info)
}
