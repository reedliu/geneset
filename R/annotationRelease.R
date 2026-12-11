annotation_indexes <- new.env(parent = emptyenv())
managed_annotations <- c("interpro", "bgee", "hpa", "rhea", "string",
                         "complexportal", "go", "reactome", "wikipathway", "hpo", "orphadata",
                         "do", "covid19_clinical", "ncg_v6", "ncg_v7", "disgenet", "perturbseqr")

annotation_sha256 <- function(path) {
  digest::digest(path, algo = "sha256", file = TRUE)
}

annotation_release_id <- function(index) {
  paste(index$date, index$version, sep = "-")
}

parse_annotation_index <- function(json, source) {
  index <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  valid_string <- function(value, pattern) {
    is.character(value) && length(value) == 1L && !is.na(value) && grepl(pattern, value)
  }
  valid_release <- function(release) {
    is.list(release) && valid_string(release$date, "^\\d{4}-\\d{2}-\\d{2}$") &&
      identical(as.character(as.Date(release$date, format = "%Y-%m-%d")), release$date) &&
      valid_string(release$version, "^[0-9a-f]{12}$")
  }
  if (!is.list(index) || !identical(index$schema_version, 1L) ||
      !identical(index$source, source) || !valid_release(index) ||
      !is.list(index$files) || !length(index$files) || anyDuplicated(names(index$files)) ||
      (!is.null(index$releases) && (!is.list(index$releases) ||
        !all(vapply(index$releases, valid_release, logical(1)))))) {
    stop("Invalid geneset annotation manifest.", call. = FALSE)
  }
  index
}

fetch_annotation_index <- function(url, source) {
  cached <- annotation_indexes[[url]]
  if (!is.null(cached) && cached$expires > Sys.time()) {
    return(cached$index)
  }
  tryCatch({
    json <- RCurl::getURL(url, followlocation = TRUE, failonerror = TRUE,
                         connecttimeout = 5L, timeout = 15L)
    index <- parse_annotation_index(json, source)
    lifetime <- if (endsWith(url, "/latest.json")) 300 else Inf
    annotation_indexes[[url]] <- list(index = index, expires = Sys.time() + lifetime)
    index
  }, error = function(e) {
    annotation_indexes[[url]] <- list(index = NULL, expires = Sys.time() + 30)
    NULL
  })
}

read_annotation_release <- function(index, paths, base_url, cache_dir, method,
                                    download = TRUE, release_dir = NULL, download_attempts = 1L) {
  if (is.null(index) || !all(paths %in% names(index$files))) {
    return(NULL)
  }

  release <- annotation_release_id(index)
  root <- if (is.null(release_dir)) file.path(cache_dir, "releases", release) else release_dir
  tables <- lapply(paths, function(path) {
    sha256 <- index$files[[path]]
    if (!is.character(sha256) || length(sha256) != 1L || is.na(sha256) ||
        !grepl("^[0-9a-f]{64}$", sha256)) {
      stop("Invalid geneset annotation checksum.", call. = FALSE)
    }

    file <- file.path(root, path)
    valid <- function(path) file.exists(path) && identical(annotation_sha256(path), sha256)
    if (!valid(file)) {
      if (!download) {
        stop("Verified annotation file is unavailable in the local cache.", call. = FALSE)
      }
      make_dir(dirname(file))
      staged <- tempfile(tmpdir = dirname(file))
      on.exit(unlink(staged), add = TRUE)
      url <- paste(base_url, "releases", release, path, sep = "/")
      quiet <- identical(index$source, "kegg")
      fetch <- function() geneset_download(url, staged, dirname(file), method = method)
      for (attempt in seq_len(download_attempts)) {
        if (attempt > 1L) Sys.sleep(0.25 * (attempt - 1L))
        downloaded <- if (quiet || attempt < download_attempts) {
          suppressMessages(fetch())
        } else {
          fetch()
        }
        if (downloaded && valid(staged)) break
        unlink(staged)
      }
      if (!valid(staged)) {
        stop("Annotation download failed verification: ", if (quiet) path else url, call. = FALSE)
      }
      if (!file.rename(staged, file) && !valid(file)) {
        stop("Could not cache the verified annotation: ", file, call. = FALSE)
      }
    }
    if (identical(index$source, "hpo")) {
      utils::read.delim(file, colClasses = "character", na.strings = NULL,
                        quote = "", check.names = FALSE)
    } else if (identical(index$source, "kegg")) {
      suppressPackageStartupMessages(fst::read.fst(file))
    } else {
      fst::read.fst(file)
    }
  })
  if (identical(index$source, "hpo")) {
    raw <- tables[[1L]]
    tables <- list(
      geneset = unique(data.frame(id = raw$hpo_id, gene = raw$ncbi_gene_id, stringsAsFactors = FALSE)),
      geneset_name = unique(data.frame(id = raw$hpo_id, name = raw$hpo_name, stringsAsFactors = FALSE))
    )
  }

  annotation <- index[intersect(c("source", "date", "version", "license", "checked_date",
                                   "official_date", "downloaded_date", "published_date"),
                                names(index))]
  if (index$source == "go" && "geneset" %in% names(paths)) {
    org <- sub("_(bp|cc|mf)_geneset[.]fst$", "", basename(paths[["geneset"]]))
    annotation$id_type <- annotation_id_type("go", org, release, index$upstream)
  } else if (index$source != "kegg") {
    annotation$id_type <- annotation_id_type(index$source)
  }
  if (identical(index$source, "kegg") && "geneset" %in% names(paths)) {
    category <- sub("/.*", "", paths[["geneset"]])
    date <- index$upstream$category_dates[[category]]
    if (!is.null(date)) annotation$official_date <- date
  }
  fields <- c("version", "name", "date", "human_version", "human_date", "mouse_version", "mouse_date", "gene2pubmed", "pubmed", "attribution", "status", "archive_modified_date", "protein_reference_version")
  attribution_fields <- intersect(fields, names(index$upstream))
  annotation$upstream <- index$upstream[attribution_fields]
  if (!is.null(index$upstream$archive_modified_dates)) {
    dates <- unlist(index$upstream$archive_modified_dates[unname(paths)], use.names = FALSE)
    if (length(dates)) annotation$upstream$archive_modified_date <- max(dates)
  }
  attr(tables, "annotation") <- annotation
  tables
}

annotation_base_urls <- function(source) {
  endpoint <- getOption("geneset.annotation_url")
  if (is.null(endpoint)) {
    staging <- paste0(web.url(), "/anno/geneset/v1/staging")
    return(paste(c(paste0(staging, "/reedliu/v2"), paste0(staging, "/reedliu"), staging),
                 source, sep = "/"))
  }
  if (!is.character(endpoint) || length(endpoint) != 1L || is.na(endpoint) ||
      !grepl("^https://[^/?#[:space:]]+(/[^?#[:space:]]*)?$", endpoint)) {
    stop("'geneset.annotation_url' must be an HTTPS base URL.", call. = FALSE)
  }
  paste(sub("/+$", "", endpoint), source, sep = "/")
}

#' List published gene set annotation versions
#'
#' @param source Annotation source.
#' @param org Organism for Enrichr or a KEGG category.
#' @param library Enrichr library name. Used for Enrichr only.
#' @param data_dir Data cache location.
#' @param offline Read locally cached version information without accessing the network.
#' @param category Optional KEGG category, such as \code{"ko"} or
#'   \code{"enzyme"}. With a category, \code{latest} refers to the newest
#'   release available for that category and organism.
#' @return A data frame with \code{id}, \code{date}, \code{version}, and
#'   \code{latest}. Pass an \code{id} to the corresponding getter's
#'   \code{version} argument. For versioned OSS snapshots, \code{official_date},
#'   \code{downloaded_date} and \code{published_date} record the known upstream,
#'   local download and OSS publication dates. Unknown dates are \code{NA}.
#' @keywords internal
#' @export
annotationVersions <- function(source = c("go", "reactome", "wikipathway", "hpo",
                                           "orphadata", "msigdb", "enrichrdb", "mesh_gene2pubmed",
                                           "complexportal", "progeny",
                                           "do", "covid19_clinical", "covid19", "ncg_v6", "ncg_v7", "disgenet",
                                           "interpro", "bgee", "hpa", "rhea", "string",
                                           "perturbseqr", "kegg", "mesh", "msigdb_archive"),
                               org = "human", library = NULL, data_dir = NULL,
                               offline = FALSE, category = NULL) {
  source <- match.arg(source)
  if (!is.null(category) && source != "kegg") {
    stop("'category' is only used for KEGG.", call. = FALSE)
  }
  if (source == "covid19") source <- "covid19_clinical"
  if (source == "msigdb") return(msigdb_annotation_versions(data_dir, offline))
  if (source == "enrichrdb") return(enrichr_versions(org, library, data_dir, offline))
  bases <- annotation_base_urls(source)
  if (source == "kegg" && is.null(getOption("geneset.annotation_url"))) {
    bases <- c(kegg_oss_base(), bases)
  }
  if (!is.null(category)) {
    category <- match.arg(category, c("pathway", "module", "enzyme", "disease",
                                      "drug", "network", "brite", "ko"))
    org <- map_kegg_org(org, data_dir, check_catalog = !offline)
    return(kegg_annotation_versions(bases, category, org, data_dir, offline))
  }
  indexes <- if (!offline) Filter(Negate(is.null), lapply(
    paste0(bases, "/latest.json"), fetch_annotation_index, source = source
  ))
  cached <- !length(indexes)
  if (cached) {
    indexes <- available_cached_indexes(source, bases, data_dir)
    indexes <- indexes[order(vapply(indexes, annotation_release_id, ""), decreasing = TRUE)]
  }

  if (!length(indexes)) {
    stop("No published or cached version information for ", source, ".", call. = FALSE)
  }
  versions <- annotation_version_table(indexes, include_history = !cached)
  if (cached) attr(versions, "cached") <- TRUE
  versions
}

annotation_version_table <- function(indexes, include_history = TRUE) {
  releases <- if (include_history) {
    do.call(c, lapply(indexes, function(index) c(list(index), index$releases)))
  } else {
    indexes
  }
  ids <- vapply(releases, annotation_release_id, character(1))
  releases <- releases[!duplicated(ids)]
  data.frame(
    id = unique(ids),
    date = vapply(releases, function(x) x$date, character(1)),
    version = vapply(releases, function(x) x$version, character(1)),
    latest = unique(ids) == annotation_release_id(indexes[[1L]]),
    official_date = vapply(releases, function(x) annotation_date(x, "official_date"), ""),
    downloaded_date = vapply(releases, function(x) annotation_date(x, "downloaded_date"), ""),
    published_date = vapply(releases, function(x) annotation_date(x, "published_date"), ""),
    stringsAsFactors = FALSE
  )
}

annotation_date <- function(index, field) {
  value <- index[[field]]
  if (is.null(value) && field == "official_date") value <- index$upstream$date
  if (is.null(value) && field == "official_date" && identical(index$source, "brain_markers")) {
    value <- index$upstream$version
  }
  if (is.character(value) && length(value) == 1L) value else NA_character_
}

annotation_cache_note <- function(annotation) {
  if (isTRUE(annotation$cache_fallback)) " | Using local cache" else ""
}

annotation_dates_message <- function(annotation) {
  fields <- c("official_date", "downloaded_date", "published_date")
  dates <- vapply(fields, function(field) annotation_date(annotation, field), "")
  if (!any(!is.na(dates)) && !identical(annotation$upstream$status, "historical_archive")) {
    return(invisible(NULL))
  }
  dates[is.na(dates)] <- "unknown"
  message("Official data ", dates[[1L]], " | Local download ", dates[[2L]],
          " | OSS publication ", dates[[3L]])
  if (identical(annotation$upstream$status, "historical_archive")) {
    message("Historical archive", if (!is.null(annotation$upstream$archive_modified_date)) {
      paste0(" | Original OSS file date ", annotation$upstream$archive_modified_date)
    })
  }
}

versioned_gene_sets <- function(source, paths, data_dir, method, version, offline = FALSE) {
  pins <- getOption("geneset.annotation_versions")
  pin <- version
  if (is.null(pin) && source %in% names(pins)) pin <- pins[[source]]
  if (identical(pin, "latest")) pin <- NULL
  if (!is.null(pin) && (!is.character(pin) || length(pin) != 1L || is.na(pin) ||
      !grepl("^\\d{4}-\\d{2}-\\d{2}-[0-9a-f]{12}$", pin))) {
    stop("Invalid pinned annotation version for ", source, ".", call. = FALSE)
  }

  for (base_url in annotation_base_urls(source)) {
    result <- read_published_gene_sets(source, paths, data_dir, method, pin, base_url,
                                       offline = offline)
    if (!is.null(result)) return(result)
  }
  if (!is.null(pin)) {
    stop("Pinned ", source, " annotation ", pin, " is unavailable.", call. = FALSE)
  }
  NULL
}

annotation_cache_dir <- function(data_dir, base_url) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  file.path(data_dir, "annotations", digest::digest(base_url, algo = "sha256", serialize = FALSE))
}

available_cached_indexes <- function(source, bases, data_dir, paths = NULL) {
  unlist(lapply(bases, function(base) {
    root <- annotation_cache_dir(data_dir, base)
    cached <- cached_annotation_indexes(file.path(root, "indexes"), source, recursive = TRUE)
    Filter(function(index) {
      files <- if (is.null(paths)) names(index$files) else paths
      files <- file.path(root, "releases", annotation_release_id(index), files)
      if (is.null(paths)) any(file.exists(files)) else all(file.exists(files))
    }, cached)
  }), recursive = FALSE)
}

cached_annotation_indexes <- function(directory, source, pin = NULL, recursive = FALSE) {
  files <- if (is.null(pin)) {
    list.files(directory, pattern = "\\.json$", full.names = TRUE, recursive = recursive)
  } else {
    file.path(directory, paste0(pin, ".json"))
  }
  files <- files[order(basename(files), decreasing = TRUE)]
  Filter(Negate(is.null), lapply(files[file.exists(files)], function(file) {
    tryCatch({
      index <- parse_annotation_index(file, source)
      if (identical(basename(file), paste0(annotation_release_id(index), ".json"))) index
    }, error = function(e) NULL)
  }))
}

read_published_gene_sets <- function(source, paths, data_dir, method, pin, base_url,
                                     accepts = function(index) TRUE, offline = FALSE,
                                     download_attempts = 1L) {
  cache_dir <- annotation_cache_dir(data_dir, base_url)
  set_id <- digest::digest(paths, algo = "sha256")
  indexes <- file.path(cache_dir, "indexes", set_id)
  index_path <- if (is.null(pin)) "latest.json" else paste0("releases/", pin, "/manifest.json")
  index <- if (!offline) fetch_annotation_index(paste(base_url, index_path, sep = "/"), source)
  if (!is.null(index) && !is.null(pin) && annotation_release_id(index) != pin) index <- NULL
  if (!is.null(index) && !accepts(index)) index <- NULL
  result <- tryCatch(read_annotation_release(index, paths, base_url, cache_dir, method,
                                             download_attempts = download_attempts),
                     error = function(e) NULL)
  if (!is.null(result)) {
    make_dir(indexes)
    staged <- tempfile(tmpdir = indexes)
    on.exit(unlink(staged), add = TRUE)
    jsonlite::write_json(index, staged, auto_unbox = TRUE)
    target <- file.path(indexes, paste0(annotation_release_id(index), ".json"))
    if (!file.exists(target)) invisible(file.rename(staged, target))
    return(result)
  }

  for (cached in cached_annotation_indexes(indexes, source, pin)) {
    if (!accepts(cached)) next
    result <- tryCatch(read_annotation_release(cached, paths, base_url, cache_dir,
                                               method, download = FALSE),
                       error = function(e) NULL)
    if (!is.null(result)) {
      attr(result, "annotation")$cached <- TRUE
      if (!offline) attr(result, "annotation")$cache_fallback <- TRUE
      return(result)
    }
  }
  NULL
}

read_gene_sets <- function(source, stem, data_dir, method,
                           parts = c("geneset", "geneset_name"),
                           name_stem = stem, legacy_stem = stem,
                           legacy_name_stem = legacy_stem,
                           version = NULL, versioned = source %in% managed_annotations,
                           allow_legacy = !versioned) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")

  stems <- c(geneset = stem, geneset_name = name_stem)
  paths <- stats::setNames(paste0(stems[parts], "_", parts, ".fst"), parts)
  if (source == "hpo") paths <- "genes_to_phenotype.txt"
  if (!versioned && !is.null(version)) {
    stop("Annotation version selection is unavailable for this ", source, " dataset.", call. = FALSE)
  }
  published_paths <- paths
  if (source == "mesh") {
    published_paths[] <- paste0(gsub(".", "_", tools::file_path_sans_ext(paths), fixed = TRUE), ".fst")
  }
  result <- if (versioned) versioned_gene_sets(source, published_paths, data_dir, method, version)
  if (!is.null(result)) {
    annotation <- attr(result, "annotation")
    if (source != "kegg" && isTRUE(getOption("geneset.annotation_message", TRUE))) {
      message("geneset ", source, " annotation ", annotation_release_id(annotation),
              annotation_cache_note(annotation))
      annotation_dates_message(annotation)
      if (source == "hpo") {
        message("Uses Human Phenotype Ontology ", annotation$upstream$version,
                " (K\u00f6hler et al., doi:10.1093/nar/gkt1026).")
      }
    }
    return(result)
  }
  if (!allow_legacy) {
    stop("No published or verified cached annotation is available for ", source, ".", call. = FALSE)
  }

  legacy_root <- file.path(data_dir, "anno", source)
  old_stems <- c(geneset = legacy_stem, geneset_name = legacy_name_stem)
  result <- lapply(parts, function(part) {
    remote <- paste0(web.url(), "/anno/", source, "/", paths[[part]])
    file <- file.path(legacy_root, paste0(old_stems[[part]], "_", part, ".fst"))
    # WikiPathways and Reactome used title-cased species names in earlier clients.
    if (source %in% c("wikipathway", "reactome") && !file.exists(file)) {
      cached <- list.files(legacy_root)
      old_file <- match(tolower(basename(file)), tolower(cached))
      if (!is.na(old_file)) file <- file.path(legacy_root, cached[[old_file]])
    }
    fetch <- function() {
      geneset_download(remote, file, dirname(file), method = method,
                       web_f_size = check_web_size(remote), local_f_size = file.size(file))
    }
    if (source == "kegg") suppressMessages(fetch()) else fetch()
    if (!file.exists(file)) {
      stop("Annotation file is unavailable: ", if (source == "kegg") paths[[part]] else remote,
           call. = FALSE)
    }
    if (source == "kegg") {
      suppressPackageStartupMessages(suppressWarnings(fst::read.fst(file)))
    } else {
      suppressWarnings(fst::read.fst(file))
    }
  })
  names(result) <- parts
  if (!"geneset_name" %in% parts) result$geneset_name <- NA
  attr(result, "annotation") <- list(source = source, date = NA_character_, version = NA_character_)
  if (source %in% c("wikipathway", "reactome")) {
    attr(result, "annotation")$id_type <- "NCBI Gene"
  }
  if (source != "kegg" && isTRUE(getOption("geneset.annotation_message", TRUE))) {
    message("geneset ", source, " annotation from legacy OSS (date and version unavailable)")
  }
  result
}
