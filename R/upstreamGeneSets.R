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
    message("geneset ", annotation$source, " annotation ", annotation$date, " (",
            annotation$version, ")")
  }
}

msigdb_release_cache <- new.env(parent = emptyenv())

msigdb_versions <- function() {
  if (!is.null(msigdb_release_cache$versions) && msigdb_release_cache$expires > Sys.time()) {
    return(msigdb_release_cache$versions)
  }
  url <- paste0("https://data.broadinstitute.org/gsea-msigdb/msigdb/release/",
                "msigdb_releases.json")
  text <- RCurl::getURL(url, followlocation = TRUE, failonerror = TRUE,
                       connecttimeout = 5L, timeout = 20L)
  items <- jsonlite::fromJSON(text)$releases
  keep <- grepl("^\\d{4}\\.\\d+\\.(Hs|Mm)$", items$versionId) &
    grepl("^\\d{4}-\\d{2}$", items$releaseDate)
  items <- items[keep, , drop = FALSE]
  items <- items[order(items$releaseDate, items$versionId, decreasing = TRUE), ]
  if (!all(c("Human", "Mouse") %in% items$species)) {
    stop("Incomplete MSigDB release catalog.", call. = FALSE)
  }
  versions <- data.frame(id = items$versionId, date = items$releaseDate,
                         version = items$versionId, latest = !duplicated(items$species),
                         species = items$species, stringsAsFactors = FALSE)
  msigdb_release_cache$versions <- versions
  msigdb_release_cache$expires <- Sys.time() + 300
  versions
}

read_msigdb_native <- function(category, org, version, data_dir, method) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  species <- if (org == "Homo_sapiens") "Human" else "Mouse"
  versions <- msigdb_versions()
  if (is.null(version) || identical(version, "latest")) {
    version <- versions$version[versions$species == species & versions$latest]
  }
  if (!is.character(version) || length(version) != 1L || is.na(version) ||
      !version %in% versions$version[versions$species == species]) {
    stop("Select a ", species, " MSigDB release from annotationVersions('msigdb').", call. = FALSE)
  }

  collection <- if (identical(category, "C2-CP-KEGG")) "C2-CP-KEGG_LEGACY" else category
  collection <- tolower(gsub("-", ".", collection, fixed = TRUE))
  if (!grepl(".", collection, fixed = TRUE)) collection <- paste0(collection, ".all")
  filename <- paste0(collection, ".v", version, ".entrez.gmt")
  url <- paste0("https://data.broadinstitute.org/gsea-msigdb/msigdb/release/", version, "/", filename)
  cache <- file.path(data_dir, "upstream", "msigdb", version)
  cached <- file.path(cache, filename)
  valid <- function(path) {
    tryCatch({
      pairs <- read_gmt_pairs(path)
      if (all(grepl("^[1-9]\\d*$", pairs$gene))) pairs else NULL
    }, error = function(e) NULL)
  }
  pairs <- if (file.exists(cached)) valid(cached)
  if (is.null(pairs)) {
    make_dir(cache)
    staged <- tempfile(tmpdir = cache)
    on.exit(unlink(staged), add = TRUE)
    if (!geneset_download(url, staged, cache, method = method)) {
      stop("MSigDB collection ", category, " is unavailable in release ", version, ".", call. = FALSE)
    }
    pairs <- valid(staged)
    if (is.null(pairs)) stop("The MSigDB file does not contain valid Entrez IDs.", call. = FALSE)
    if (!file.rename(staged, cached) && !file.exists(cached)) {
      stop("Could not cache the MSigDB release.", call. = FALSE)
    }
  }
  table <- stats::setNames(pairs, c("gs_name", "entrez_gene"))
  annotation <- list(source = "msigdb", date = versions$date[match(version, versions$version)],
                     version = version, upstream = list(url = url),
                     license = "https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp")
  upstream_annotation_message(annotation)
  structure(list(geneset = table, geneset_name = NA), annotation = annotation)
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
