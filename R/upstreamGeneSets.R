read_gmt_pairs <- function(file) {
  lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
  records <- strsplit(lines[nzchar(lines)], "\t", fixed = TRUE)
  valid <- lengths(records) >= 2L
  if (!length(records) || !all(valid)) {
    stop("Invalid or empty upstream GMT file.", call. = FALSE)
  }
  terms <- vapply(records, "[[", character(1), 1L)
  members <- lapply(records, function(record) record[-c(1L, 2L)])
  ids <- rep(terms, lengths(members))
  genes <- unlist(members, use.names = FALSE)
  keep <- nzchar(ids) & nzchar(genes)
  if (!any(keep)) stop("The upstream GMT has no gene associations.", call. = FALSE)
  unique(data.frame(id = ids[keep], gene = genes[keep], stringsAsFactors = FALSE))
}

upstream_annotation_message <- function(annotation) {
  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    release <- if (is.na(annotation$date)) annotation$version else {
      paste0(annotation$date, " (", annotation$version, ")")
    }
    checked <- annotation$checked_date
    if (!is.null(checked)) release <- paste0(release, ", checked ", checked)
    message("geneset ", annotation$source, " annotation ", release)
  }
}

msigdb_release_cache <- new.env(parent = emptyenv())
msigdb_archive <- "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/"

msigdb_cache_dir <- function(data_dir) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  file.path(data_dir, "upstream", "msigdb")
}

parse_msigdb_versions <- function(json) {
  items <- jsonlite::fromJSON(json)$releases
  keep <- grepl("^[0-9]{4}\\.[0-9]+\\.(Hs|Mm)$", items$versionId) &
    grepl("^[0-9]{4}-[0-9]{2}$", items$releaseDate)
  items <- items[keep, , drop = FALSE]
  items <- items[order(items$releaseDate, items$versionId, decreasing = TRUE), ]
  if (!all(c("Human", "Mouse") %in% items$species)) {
    stop("Incomplete MSigDB release catalog.", call. = FALSE)
  }
  data.frame(id = items$versionId, date = items$releaseDate,
             version = items$versionId, latest = !duplicated(items$species),
             species = items$species, stringsAsFactors = FALSE)
}

msigdb_versions <- function(data_dir = NULL, refresh = TRUE) {
  cache <- msigdb_cache_dir(data_dir)
  catalog <- file.path(cache, "releases.json")
  cached <- function() {
    tryCatch(
      if (file.exists(catalog)) parse_msigdb_versions(catalog),
      error = function(e) NULL
    )
  }
  entry <- msigdb_release_cache[[cache]]
  if (!refresh) return(if (is.null(entry)) cached() else entry$versions)
  if (!is.null(entry) && entry$expires > Sys.time()) return(entry$versions)

  fresh <- tryCatch({
    json <- RCurl::getURL(paste0(msigdb_archive, "msigdb_releases.json"),
                         followlocation = TRUE, failonerror = TRUE,
                         connecttimeout = 5L, timeout = 20L)
    list(json = json, versions = parse_msigdb_versions(json))
  }, error = function(e) NULL)
  if (is.null(fresh)) {
    versions <- if (is.null(entry)) cached() else entry$versions
    if (is.null(versions)) {
      stop("Could not reach the official MSigDB release catalog.", call. = FALSE)
    }
    msigdb_release_cache[[cache]] <- list(versions = versions, expires = Sys.time() + 30)
    return(versions)
  }

  tryCatch({
    make_dir(cache)
    staged <- tempfile(tmpdir = cache)
    on.exit(unlink(staged), add = TRUE)
    writeLines(fresh$json, staged, useBytes = TRUE)
    invisible(file.rename(staged, catalog))
  }, error = function(e) NULL)
  msigdb_release_cache[[cache]] <- list(versions = fresh$versions, expires = Sys.time() + 300)
  fresh$versions
}

msigdb_gmt <- function(path) {
  tryCatch({
    pairs <- read_gmt_pairs(path)
    if (all(grepl("^[1-9][0-9]*$", pairs$gene))) pairs
  }, error = function(e) NULL)
}

msigdb_annotation_versions <- function(data_dir, offline) {
  catalog <- tryCatch(msigdb_versions(data_dir, refresh = !offline),
                      error = function(error) error)
  if (!is.null(catalog) && !inherits(catalog, "error")) return(catalog)
  source <- "msigdb_hallmark"
  indexes <- available_cached_indexes(source, annotation_base_urls(source), data_dir)
  rows <- lapply(indexes, function(index) {
    do.call(rbind, lapply(c(Human = "human", Mouse = "mouse"), function(edition) {
      version <- index$upstream[[paste0(edition, "_version")]]
      date <- index$upstream[[paste0(edition, "_date")]]
      if (!is.null(version) && !is.null(date)) {
        data.frame(id = version, date = date, version = version, latest = FALSE,
                   species = if (edition == "human") "Human" else "Mouse")
      }
    }))
  })
  versions <- unique(do.call(rbind, rows))
  if (is.null(versions)) {
    if (inherits(catalog, "error")) stop(catalog)
    stop("No MSigDB versions are cached.", call. = FALSE)
  }
  versions <- versions[order(versions$date, decreasing = TRUE), , drop = FALSE]
  versions$latest <- !duplicated(versions$species)
  rownames(versions) <- NULL
  attr(versions, "cached") <- TRUE
  versions
}

read_msigdb_hallmark <- function(category, org, version, data_dir, method) {
  expected <- if (org == "Homo_sapiens") "H" else "MH"
  if (!identical(category, expected)) return(NULL)
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  source <- "msigdb_hallmark"
  field <- if (org == "Homo_sapiens") "human" else "mouse"
  paths <- c(geneset = paste0(org, "_geneset.fst"))
  version_field <- paste0(field, "_version")
  date_field <- paste0(field, "_date")
  accepts <- function(index) {
    published <- index$upstream[[version_field]]
    !is.null(published) && !is.null(index$upstream[[date_field]]) &&
      (is.null(version) || identical(version, "latest") || identical(version, published))
  }
  result <- NULL
  for (url in annotation_base_urls(source)) {
    result <- read_published_gene_sets(source, paths, data_dir, method, NULL, url, accepts)
    if (!is.null(result)) break
  }
  if (is.null(result)) return(NULL)
  info <- attr(result, "annotation")
  published <- info$upstream[[version_field]]
  released <- info$upstream[[date_field]]
  result$geneset <- stats::setNames(result$geneset, c("gs_name", "entrez_gene"))
  result$geneset_name <- NA
  info$snapshot <- annotation_release_id(info)
  info$source <- "msigdb"
  info$version <- published
  info$date <- released
  attr(result, "annotation") <- info
  result
}

read_msigdb_native <- function(category, org, version, data_dir, method, show_message = TRUE) {
  cache <- msigdb_cache_dir(data_dir)
  species <- if (org == "Homo_sapiens") "Human" else "Mouse"
  edition <- if (species == "Human") "Hs" else "Mm"
  latest <- is.null(version) || identical(version, "latest")
  if (!latest && (!is.character(version) || length(version) != 1L || is.na(version) ||
      !grepl(paste0("^[0-9]{4}\\.[0-9]+\\.", edition, "$"), version))) {
    stop("Select a ", species, " MSigDB release from annotationVersions('msigdb').", call. = FALSE)
  }

  collection <- if (identical(category, "C2-CP-KEGG")) "C2-CP-KEGG_LEGACY" else category
  collection <- tolower(gsub("-", ".", collection, fixed = TRUE))
  if (!grepl(".", collection, fixed = TRUE)) collection <- paste0(collection, ".all")
  filename <- function(id) paste0(collection, ".v", id, ".entrez.gmt")
  read_cache <- function(id) {
    path <- file.path(cache, id, filename(id))
    if (file.exists(path)) msigdb_gmt(path)
  }

  pairs <- if (!latest) read_cache(version)
  if (is.null(pairs)) {
    mirrored <- read_msigdb_hallmark(category, org, version, data_dir, method)
    if (!is.null(mirrored)) {
      if (show_message) upstream_annotation_message(attr(mirrored, "annotation"))
      return(mirrored)
    }
  }
  versions <- if (latest) {
    tryCatch(msigdb_versions(data_dir), error = function(e) NULL)
  } else {
    msigdb_versions(data_dir, refresh = FALSE)
  }
  if (latest) {
    version <- versions$version[versions$species == species & versions$latest]
    if (length(version)) pairs <- read_cache(version)
  }
  if (is.null(pairs) && length(version)) {
    if (!latest && is.null(versions)) {
      versions <- tryCatch(msigdb_versions(data_dir), error = function(e) NULL)
    }
    dest <- file.path(cache, version, filename(version))
    make_dir(dirname(dest))
    staged <- tempfile(tmpdir = dirname(dest))
    on.exit(unlink(staged), add = TRUE)
    url <- paste0(msigdb_archive, version, "/", filename(version))
    if (geneset_download(url, staged, dirname(dest), method = method)) {
      pairs <- msigdb_gmt(staged)
      if (!is.null(pairs) && !file.rename(staged, dest) && !file.exists(dest)) {
        stop("Could not cache the MSigDB release.", call. = FALSE)
      }
    }
  }
  if (is.null(pairs) && latest) {
    ids <- list.dirs(cache, recursive = FALSE, full.names = FALSE)
    pattern <- paste0("^[0-9]{4}\\.[0-9]+\\.", edition, "$")
    ids <- ids[grepl(pattern, ids)]
    if (length(ids)) {
      by_version <- numeric_version(sub("\\.(Hs|Mm)$", "", ids))
      for (id in ids[order(by_version, decreasing = TRUE)]) {
        pairs <- read_cache(id)
        if (!is.null(pairs)) {
          version <- id
          break
        }
      }
    }
  }
  if (is.null(pairs)) {
    selected <- if (length(version)) paste(" in release", version) else ""
    stop("MSigDB collection ", category, " is unavailable", selected, ".", call. = FALSE)
  }

  table <- stats::setNames(pairs, c("gs_name", "entrez_gene"))
  release_date <- versions$date[match(version, versions$version)]
  if (!length(release_date)) release_date <- NA_character_
  annotation <- list(source = "msigdb", date = release_date, version = version,
                     upstream = list(url = paste0(msigdb_archive, version, "/", filename(version))),
                     license = "https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp")
  if (show_message) upstream_annotation_message(annotation)
  structure(list(geneset = table, geneset_name = NA), annotation = annotation)
}

read_msigdb_orthologs <- function(category, org, version, data_dir, method) {
  result <- read_msigdb_native(category, "Homo_sapiens", version, data_dir, method,
                               show_message = FALSE)
  pairs <- result$geneset
  species <- gsub("_", " ", org, fixed = TRUE)
  mapping <- babelgene::orthologs(unique(pairs$entrez_gene), species = species)
  mapping <- unique(data.frame(entrez_gene = as.character(mapping$human_entrez),
                               ortholog = as.character(mapping$entrez),
                               stringsAsFactors = FALSE))
  mapping <- mapping[!is.na(mapping$ortholog) & nzchar(mapping$ortholog), , drop = FALSE]
  projected <- merge(pairs, mapping, by = "entrez_gene", sort = FALSE)
  if (!nrow(projected)) {
    stop("No orthologs were found for ", species, " in this MSigDB collection.", call. = FALSE)
  }
  result$geneset <- unique(stats::setNames(projected[c("gs_name", "ortholog")],
                                           c("gs_name", "entrez_gene")))
  annotation <- attr(result, "annotation")
  annotation$orthology <- list(species = species, package = "babelgene",
                               version = as.character(utils::packageVersion("babelgene")))
  attr(result, "annotation") <- annotation
  upstream_annotation_message(annotation)
  result
}

enrichr_sites <- c(human = "Enrichr", fly = "FlyEnrichr", yeast = "YeastEnrichr",
                   worm = "WormEnrichr", zebrafish = "FishEnrichr")

enrichr_cache_dir <- function(org, library, data_dir) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  key <- digest::digest(library, algo = "sha256", serialize = FALSE)
  file.path(data_dir, "upstream", "enrichrdb", org, key)
}

cached_enrichr <- function(cache, version = NULL, limit = Inf) {
  files <- list.files(cache, full.names = TRUE, pattern = "\\.rds$")
  files <- files[order(file.mtime(files), files, decreasing = TRUE)]
  if (!is.null(version)) files <- files[basename(files) == paste0(version, ".rds")]
  versions <- list()
  for (path in files) {
    entry <- tryCatch(readRDS(path), error = function(e) NULL)
    annotation <- attr(entry, "annotation")
    if (is.list(entry) && is.list(annotation) &&
        identical(basename(path), paste0(annotation_release_id(annotation), ".rds")) &&
        identical(annotation$sha256, digest::digest(entry$geneset, algo = "sha256"))) {
      versions <- c(versions, list(entry))
      if (length(versions) >= limit) break
    }
  }
  versions
}

enrichr_versions <- function(org, library, data_dir) {
  if (is.null(library) || length(library) != 1L || is.na(library) || !nzchar(library)) {
    stop("Supply an Enrichr library name.", call. = FALSE)
  }
  org <- normalize_enrichr_org(org)
  cache <- enrichr_cache_dir(org, library, data_dir)
  records <- cached_enrichr(cache)
  annotations <- lapply(records, attr, "annotation")
  ids <- vapply(annotations, annotation_release_id, character(1))
  data.frame(id = ids, date = vapply(annotations, "[[", character(1), "date"),
             version = vapply(annotations, "[[", character(1), "version"),
             latest = seq_along(ids) == 1L, stringsAsFactors = FALSE)
}

normalize_enrichr_org <- function(org) {
  if (!is.character(org) || length(org) != 1L || is.na(org) ||
      !map_enrichrdb_org(org) %in% names(enrichr_sites)) {
    stop("Choose an Enrichr organism from human, fly, yeast, worm, or zebrafish.", call. = FALSE)
  }
  map_enrichrdb_org(org)
}

enrichr_checks <- new.env(parent = emptyenv())

read_enrichr_upstream <- function(org, library, version, data_dir, method) {
  if (is.null(library) || length(library) != 1L || is.na(library) || !nzchar(library)) {
    stop("Supply an Enrichr library name.", call. = FALSE)
  }
  cache <- enrichr_cache_dir(org, library, data_dir)
  if (identical(version, "latest")) version <- NULL
  if (!is.null(version) && (!is.character(version) || length(version) != 1L ||
      is.na(version) || !grepl("^\\d{4}-\\d{2}-\\d{2}-[0-9a-f]{12}$", version))) {
    stop("Select an Enrichr snapshot from annotationVersions('enrichrdb').", call. = FALSE)
  }
  records <- cached_enrichr(cache, version, limit = 1L)
  result <- if (length(records)) records[[1L]]
  if (!is.null(version)) {
    if (is.null(result)) stop("That Enrichr snapshot has not been cached locally.", call. = FALSE)
  } else if (is.null(result) || is.null(enrichr_checks[[cache]]) ||
             difftime(Sys.time(), enrichr_checks[[cache]], units = "mins") >= 60) {
    make_dir(cache)
    staged <- tempfile(tmpdir = cache)
    on.exit(unlink(staged), add = TRUE)
    url <- paste0("https://maayanlab.cloud/", enrichr_sites[[org]],
                  "/geneSetLibrary?mode=text&libraryName=", utils::URLencode(library, reserved = TRUE))
    refresh <- tryCatch({
      if (!geneset_download(url, staged, cache, method = method)) stop("Enrichr download failed.")
      geneset <- read_gmt_pairs(staged)
      geneset$gene <- sub(",[+-]?[0-9.]+([eE][+-]?[0-9]+)?$", "", geneset$gene)
      geneset <- unique(geneset)
      enrichr_checks[[cache]] <- Sys.time()
      hash <- digest::digest(geneset, algo = "sha256")
      if (is.null(result) || !identical(attr(result, "annotation")$sha256, hash)) {
        annotation <- list(source = "enrichrdb", date = format(Sys.Date(), "%Y-%m-%d"),
                           version = substr(hash, 1L, 12L), sha256 = hash,
                           upstream = list(url = url, library = library))
        new <- structure(list(geneset = geneset, geneset_name = NA), annotation = annotation)
        path <- file.path(cache, paste0(annotation_release_id(annotation), ".rds"))
        saveRDS(new, staged)
        if (!file.rename(staged, path) && !file.exists(path)) {
          stop("Could not cache the Enrichr snapshot.")
        }
        new
      } else {
        result
      }
    }, error = function(e) {
      if (is.null(result)) stop("Enrichr library '", library, "' is unavailable.", call. = FALSE)
      result
    })
    result <- refresh
  }
  upstream_annotation_message(attr(result, "annotation"))
  result
}

read_kegg_upstream <- function(org, category, data_dir) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  cache <- file.path(data_dir, "upstream", "kegg", org, paste0(category, ".rds"))
  saved <- tryCatch(if (file.exists(cache)) readRDS(cache), error = function(e) NULL)
  result <- tryCatch({
    base_url <- "https://rest.kegg.jp"
    read_kegg <- function(path) {
      body <- RCurl::getURL(paste0(base_url, "/", path), followlocation = TRUE,
                            failonerror = TRUE, connecttimeout = 5L, timeout = 20L)
      rows <- strsplit(body, "\n", fixed = TRUE)[[1L]]
      delimiter <- regexpr("\t", rows, fixed = TRUE)
      if (!length(rows) || any(delimiter < 2L)) {
        stop("Invalid or empty response from KEGG.", call. = FALSE)
      }
      cbind(substring(rows, 1L, delimiter - 1L), substring(rows, delimiter + 1L))
    }
    links <- read_kegg(paste("link", org, category, sep = "/"))
    Sys.sleep(0.35)
    target <- if (category == "pathway") paste(category, org, sep = "/") else category
    terms <- read_kegg(paste0("list/", target))

    if (!all(startsWith(links[, 2L], paste0(org, ":")))) {
      stop("Unexpected organism in KEGG gene associations.", call. = FALSE)
    }
    term <- sub("^[^:]+:", "", links[, 1L])
    if (category == "module") term <- sub(paste0("^", org, "_"), "", term)
    geneset <- unique(data.frame(id = term, gene = sub("^[^:]+:", "", links[, 2L]),
                                 stringsAsFactors = FALSE))
    terms[, 1L] <- sub("^[^:]+:", "", terms[, 1L])
    names <- unique(data.frame(id = terms[, 1L], name = terms[, 2L],
                               stringsAsFactors = FALSE))
    unnamed <- !nzchar(names$name)
    names$name[unnamed] <- names$id[unnamed]
    missing_names <- setdiff(geneset$id, names$id)
    if (length(missing_names)) {
      names <- rbind(names, data.frame(id = missing_names, name = missing_names))
    }
    data <- list(geneset = geneset, geneset_name = names)
    hash <- digest::digest(data, algo = "sha256")
    if (identical(attr(saved, "annotation")$sha256, hash)) {
      saved
    } else {
      attr(data, "annotation") <- list(source = "kegg", date = format(Sys.Date(), "%Y-%m-%d"),
                                       version = substr(hash, 1L, 12L), sha256 = hash,
                                       license = "https://www.kegg.jp/kegg/rest/")
      make_dir(dirname(cache))
      staged <- tempfile(tmpdir = dirname(cache))
      on.exit(unlink(staged), add = TRUE)
      saveRDS(data, staged)
      if (!file.rename(staged, cache)) stop("Could not store the KEGG cache.", call. = FALSE)
      data
    }
  }, error = function(e) {
    if (is.null(saved)) stop(conditionMessage(e), call. = FALSE)
    saved
  })
  upstream_annotation_message(attr(result, "annotation"))
  result
}
