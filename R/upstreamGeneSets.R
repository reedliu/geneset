read_gmt_pairs <- function(file, include_names = FALSE) {
  lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
  records <- strsplit(lines[nzchar(lines)], "\t", fixed = TRUE)
  valid <- lengths(records) >= (if (include_names) 3L else 2L)
  origin <- if (include_names) "custom" else "upstream"
  if (!length(records) || !all(valid)) {
    stop("Invalid or empty ", origin, " GMT file.", call. = FALSE)
  }
  terms <- vapply(records, "[[", character(1), 1L)
  members <- lapply(records, function(record) record[-c(1L, 2L)])
  ids <- rep(terms, lengths(members))
  genes <- unlist(members, use.names = FALSE)
  keep <- nzchar(ids) & nzchar(genes)
  if (!any(keep)) stop("The ", origin, " GMT has no gene associations.", call. = FALSE)
  pairs <- data.frame(id = ids[keep], gene = genes[keep], stringsAsFactors = FALSE)
  if (include_names) {
    descriptions <- trimws(vapply(records, "[[", character(1), 2L))
    descriptions[tolower(descriptions) == "na"] <- ""
    pairs$name <- rep(descriptions, lengths(members))[keep]
  }
  unique(pairs)
}

upstream_annotation_message <- function(annotation) {
  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    release <- if (is.na(annotation$date) && is.na(annotation$version)) {
      "from the legacy OSS archive (date and version unavailable)"
    } else if (is.na(annotation$date)) annotation$version else {
      paste0(annotation$date, " (", annotation$version, ")")
    }
    checked <- annotation$checked_date
    if (!is.null(checked)) release <- paste0(release, ", checked ", checked)
    message("geneset ", annotation$source, " annotation ", release)
    annotation_dates_message(annotation)
  }
}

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

cached_msigdb_versions <- function(data_dir) {
  catalog <- file.path(msigdb_cache_dir(data_dir), "releases.json")
  tryCatch(if (file.exists(catalog)) parse_msigdb_versions(catalog),
           error = function(error) NULL)
}

msigdb_gmt <- function(path) {
  tryCatch({
    pairs <- read_gmt_pairs(path)
    if (all(grepl("^[1-9][0-9]*$", pairs$gene))) pairs
  }, error = function(e) NULL)
}

msigdb_annotation_versions <- function(data_dir, offline) {
  indexes <- collection_indexes("msigdb", data_dir, offline)
  paths <- unique(as.character(unlist(lapply(indexes, function(index) names(index$files)))))
  ids <- unique(sub("/.*", "", paths))
  ids <- ids[grepl("^[0-9]{4}_[0-9]+_(Hs|Mm)$", ids)]
  ids <- gsub("_", ".", ids, fixed = TRUE)
  dates <- stats::setNames(rep(NA_character_, length(ids)), ids)
  for (index in indexes) {
    for (edition in c("human", "mouse")) {
      id <- index$upstream[[paste0(edition, "_version")]]
      date <- index$upstream[[paste0(edition, "_date")]]
      if (!is.null(id) && id %in% ids && !is.null(date)) dates[id] <- date
    }
  }
  hallmark <- collection_indexes("msigdb_hallmark", data_dir, offline)
  for (index in hallmark) {
    for (edition in c("human", "mouse")) {
      id <- index$upstream[[paste0(edition, "_version")]]
      date <- index$upstream[[paste0(edition, "_date")]]
      if (!is.null(id) && !is.null(date) && !id %in% names(dates)) dates[id] <- date
    }
  }
  ids <- names(dates)
  if (!length(ids)) {
    cached <- cached_msigdb_versions(data_dir)
    if (is.null(cached)) stop("No published or locally cached MSigDB releases.", call. = FALSE)
    return(cached)
  }
  order <- order(numeric_version(sub("[.](Hs|Mm)$", "", ids)), decreasing = TRUE)
  ids <- ids[order]
  species <- ifelse(endsWith(ids, ".Hs"), "Human", "Mouse")
  data.frame(id = ids, date = unname(dates[ids]), version = ids,
             latest = !duplicated(species), species = species)
}

collection_indexes <- function(source, data_dir, offline = FALSE) {
  bases <- annotation_base_urls(source)
  remote <- if (!offline) lapply(paste0(bases, "/latest.json"), fetch_annotation_index,
                                source = source)
  c(Filter(Negate(is.null), remote), available_cached_indexes(source, bases, data_dir))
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
  edition <- if (org == "Homo_sapiens") "Hs" else "Mm"
  latest <- is.null(version) || identical(version, "latest")
  archive_pin <- !latest && is.character(version) && length(version) == 1L &&
    !is.na(version) && grepl("^\\d{4}-\\d{2}-\\d{2}-[0-9a-f]{12}$", version)
  pattern <- paste0("^[0-9]{4}\\.[0-9]+\\.", edition, "$")
  if (!latest && !archive_pin && (!is.character(version) || length(version) != 1L || is.na(version) ||
      !grepl(pattern, version))) {
    stop("Select an MSigDB ", edition, " release from annotationVersions('msigdb').", call. = FALSE)
  }
  stem <- if (edition == "Mm") file.path("MM", category, org) else file.path(category, org)
  if (archive_pin) {
    result <- read_gene_sets("msigdb_archive", stem, data_dir, method, parts = "geneset",
                             version = version, versioned = TRUE, allow_legacy = FALSE)
    result$geneset_name <- NA
    return(result)
  }

  collection <- if (identical(category, "C2-CP-KEGG")) "C2-CP-KEGG_LEGACY" else category
  collection <- tolower(gsub("-", ".", collection, fixed = TRUE))
  if (!grepl(".", collection, fixed = TRUE)) collection <- paste0(collection, ".all")
  if (!grepl("^[a-z0-9_]+([.][a-z0-9_]+)*$", collection)) {
    stop("Invalid MSigDB collection name.", call. = FALSE)
  }

  source <- "msigdb"
  indexes <- collection_indexes(source, data_dir)
  paths <- unique(as.character(unlist(lapply(indexes, function(index) names(index$files)))))
  fst_name <- paste0(gsub(".", "-", collection, fixed = TRUE), "_geneset.fst")
  published <- sub("/.*", "", paths[basename(paths) == fst_name])
  published <- unique(gsub("_", ".", published, fixed = TRUE))
  candidates <- if (latest) published[grepl(pattern, published)] else version
  if (length(candidates)) {
    candidates <- candidates[order(numeric_version(sub("[.](Hs|Mm)$", "", candidates)),
                                   decreasing = TRUE)]
  }
  result <- NULL
  for (id in candidates) {
    path <- c(geneset = paste(gsub(".", "_", id, fixed = TRUE), fst_name, sep = "/"))
    result <- versioned_gene_sets(source, path, data_dir, method, "latest")
    if (!is.null(result)) {
      info <- attr(result, "annotation")
      info$snapshot <- annotation_release_id(info)
      key <- if (edition == "Hs") "human" else "mouse"
      info$version <- id
      info$date <- if (identical(id, info$upstream[[paste0(key, "_version")]])) {
        info$upstream[[paste0(key, "_date")]]
      } else NA_character_
      result$geneset <- stats::setNames(result$geneset, c("gs_name", "entrez_gene"))
      result$geneset_name <- NA
      attr(result, "annotation") <- info
      break
    }
  }
  if (is.null(result)) result <- read_msigdb_hallmark(category, org, version, data_dir, method)
  if (is.null(result) && latest) {
    path <- c(geneset = paste0(stem, "_geneset.fst"))
    result <- versioned_gene_sets("msigdb_archive", path, data_dir, method, "latest")
    if (is.null(result) && category == "C2-CP-KEGG_LEGACY") {
      path[] <- sub("C2-CP-KEGG_LEGACY/", "C2-CP-KEGG/", path, fixed = TRUE)
      result <- versioned_gene_sets("msigdb_archive", path, data_dir, method, "latest")
    }
  }
  if (is.null(result)) {
    cached <- basename(list.dirs(cache, recursive = FALSE))
    cached <- if (latest) cached[grepl(pattern, cached)] else version
    if (length(cached)) {
      cached <- cached[order(numeric_version(sub("[.](Hs|Mm)$", "", cached)), decreasing = TRUE)]
    }
    for (id in cached) {
      file <- file.path(cache, id, paste0(collection, ".v", id, ".entrez.gmt"))
      pairs <- if (file.exists(file)) msigdb_gmt(file)
      if (is.null(pairs)) next
      result <- list(geneset = stats::setNames(pairs, c("gs_name", "entrez_gene")),
                     geneset_name = NA)
      known <- cached_msigdb_versions(data_dir)
      date <- if (is.null(known)) NA_character_ else known$date[match(id, known$id)]
      attr(result, "annotation") <- list(source = source, date = date, version = id,
                                         cached = TRUE)
      break
    }
  }
  if (is.null(result) && latest) {
    result <- read_legacy_collection(source, stem, data_dir, method)
  }
  if (is.null(result)) {
    stop("MSigDB collection ", category, " has no published OSS snapshot or local cache for this version.",
         call. = FALSE)
  }
  if (show_message) upstream_annotation_message(attr(result, "annotation"))
  result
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
  key <- digest::digest(enc2utf8(library), algo = "sha256", serialize = FALSE)
  file.path(data_dir, "upstream", "enrichrdb", org, key)
}

cached_enrichr <- function(cache, version = NULL, limit = Inf) {
  files <- list.files(cache, full.names = TRUE, pattern = "\\.(rds|gmt)$")
  files <- files[order(file.mtime(files), files, decreasing = TRUE)]
  if (!is.null(version)) files <- files[tools::file_path_sans_ext(basename(files)) == version]
  versions <- list()
  for (path in files) {
    if (endsWith(path, ".gmt")) {
      id <- tools::file_path_sans_ext(basename(path))
      hash <- annotation_sha256(path)
      if (!grepl("^\\d{4}-\\d{2}-\\d{2}-[0-9a-f]{12}$", id) ||
          !identical(substr(id, 12L, 23L), substr(hash, 1L, 12L))) next
      pairs <- tryCatch(read_gmt_pairs(path), error = function(error) NULL)
      if (is.null(pairs)) next
      pairs$gene <- sub(",[+-]?[0-9.]+([eE][+-]?[0-9]+)?$", "", pairs$gene)
      pairs <- unique(pairs[nzchar(pairs$gene), , drop = FALSE])
      if (!nrow(pairs)) next
      annotation <- list(source = "enrichrdb", date = substr(id, 1L, 10L),
                         version = substr(hash, 1L, 12L), sha256 = hash, cached = TRUE)
      versions <- c(versions, list(structure(list(geneset = pairs, geneset_name = NA),
                                             annotation = annotation)))
      if (length(versions) >= limit) break
      next
    }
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

enrichr_mirror_path <- function(org, library) {
  key <- digest::digest(enc2utf8(library), algo = "sha256", serialize = FALSE)
  c(geneset = paste0(org, "/", key, "_geneset.fst"))
}

enrichr_versions <- function(org, library, data_dir, offline) {
  if (!is.character(library) || length(library) != 1L || is.na(library) || !nzchar(library)) {
    stop("Supply an Enrichr library name.", call. = FALSE)
  }
  org <- normalize_enrichr_org(org)
  path <- enrichr_mirror_path(org, library)
  indexes <- c(enrichr_published_indexes("enrichrdb", path, data_dir, offline),
               enrichr_published_indexes("enrichrdb_archive", path, data_dir, offline))
  if (length(indexes)) {
    versions <- annotation_version_table(indexes, include_history = FALSE)
  } else {
    versions <- data.frame(id = character(), date = character(),
                           version = character(), latest = logical(),
                           official_date = character(), downloaded_date = character(),
                           published_date = character())
  }
  cached <- lapply(cached_enrichr(enrichr_cache_dir(org, library, data_dir)), attr, "annotation")
  if (length(cached)) {
    versions <- rbind(versions, annotation_version_table(cached, include_history = FALSE))
    versions <- versions[!duplicated(versions$id), , drop = FALSE]
    versions$latest <- seq_len(nrow(versions)) == 1L
  }
  versions
}

enrichr_published_indexes <- function(source, path, data_dir, offline) {
  indexes <- Filter(function(index) path %in% names(index$files),
                    collection_indexes(source, data_dir, offline))
  if (length(indexes) && !offline) {
    releases <- unique(unlist(lapply(indexes, function(index) {
      vapply(index$releases, annotation_release_id, character(1))
    })))
    releases <- setdiff(releases, vapply(indexes, annotation_release_id, character(1)))
    for (base in annotation_base_urls(source)) {
      for (id in releases) {
        url <- paste(base, "releases", id, "manifest.json", sep = "/")
        previous <- fetch_annotation_index(url, source)
        if (!is.null(previous) && identical(annotation_release_id(previous), id) &&
            path %in% names(previous$files)) indexes <- c(indexes, list(previous))
      }
    }
  }
  indexes
}

normalize_enrichr_org <- function(org) {
  if (!is.character(org) || length(org) != 1L || is.na(org) ||
      !map_enrichrdb_org(org) %in% names(enrichr_sites)) {
    stop("Choose an Enrichr organism from human, fly, yeast, worm, or zebrafish.", call. = FALSE)
  }
  map_enrichrdb_org(org)
}

read_legacy_collection <- function(source, stem, data_dir, method) {
  tryCatch(
    suppressMessages(read_gene_sets(source, stem, data_dir, method, parts = "geneset",
                                    versioned = FALSE, allow_legacy = TRUE)),
    error = function(error) NULL
  )
}

read_enrichr_mirror <- function(org, library, version, data_dir, method) {
  if (!is.character(library) || length(library) != 1L || is.na(library) || !nzchar(library)) {
    stop("Supply an Enrichr library name.", call. = FALSE)
  }
  if (identical(version, "latest")) version <- NULL
  if (!is.null(version) && (!is.character(version) || length(version) != 1L || is.na(version) ||
      !grepl("^\\d{4}-\\d{2}-\\d{2}-[0-9a-f]{12}$", version))) {
    stop("Select an Enrichr snapshot from annotationVersions('enrichrdb').", call. = FALSE)
  }
  path <- enrichr_mirror_path(org, library)
  result <- NULL
  for (source in c("enrichrdb", "enrichrdb_archive")) {
    for (base in annotation_base_urls(source)) {
      result <- read_published_gene_sets(source, path, data_dir, method, version, base)
      if (!is.null(result)) break
    }
    if (!is.null(result)) break
  }
  if (is.null(result)) {
    records <- cached_enrichr(enrichr_cache_dir(org, library, data_dir), version, limit = 1L)
    if (length(records)) result <- records[[1L]]
  }
  bundled <- geneset::enrichr_metadata
  if (is.null(result) && is.null(version) &&
      library %in% bundled$library[bundled$organism == org] &&
      !grepl("[/\\\\%]", library)) {
    result <- read_legacy_collection("enrichrdb", file.path(org, library), data_dir, method)
  }
  if (is.null(result)) {
    stop("Enrichr library '", library, "' has no published OSS snapshot or local cache for this version.",
         call. = FALSE)
  }
  result$geneset_name <- NA
  upstream_annotation_message(attr(result, "annotation"))
  result
}

read_kegg_table <- function(body, allow_empty = FALSE) {
  if (allow_empty && !nzchar(body)) return(matrix(character(), ncol = 2L))
  rows <- strsplit(body, "\n", fixed = TRUE)[[1L]]
  delimiter <- regexpr("\t", rows, fixed = TRUE)
  if (!length(rows) || any(delimiter < 2L)) {
    stop("Invalid or empty response from KEGG.", call. = FALSE)
  }
  cbind(substring(rows, 1L, delimiter - 1L), substring(rows, delimiter + 1L))
}

assemble_kegg_gene_sets <- function(links, terms, org, category) {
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
  list(geneset = geneset, geneset_name = names)
}

read_kegg_checkpoint <- function(org, category, data_dir) {
  file <- file.path(data_dir, "upstream", "kegg", "kegg.sqlite")
  if (!file.exists(file) || !requireNamespace("RSQLite", quietly = TRUE)) return(NULL)
  db <- RSQLite::dbConnect(RSQLite::SQLite(), file, flags = RSQLite::SQLITE_RO)
  on.exit(RSQLite::dbDisconnect(db), add = TRUE)
  link <- paste("link", org, category, sep = "/")
  lookup <- paste("list", category, sep = "/")
  rows <- RSQLite::dbGetQuery(
    db, "SELECT route, version, checked, content FROM responses WHERE route IN (?, ?)",
    params = list(link, lookup)
  )
  if (!all(c(link, lookup) %in% rows$route)) return(NULL)
  links <- rows[match(link, rows$route), , drop = FALSE]
  names <- rows[match(lookup, rows$route), , drop = FALSE]
  reference <- read_kegg_table(memDecompress(names$content[[1L]], "gzip", asChar = TRUE))
  membership <- read_kegg_table(
    memDecompress(links$content[[1L]], "gzip", asChar = TRUE), allow_empty = TRUE
  )
  if (category == "pathway") {
    reference[, 1L] <- sub("^map", org, reference[, 1L])
    reference <- reference[reference[, 1L] %in% sub("^path:", "", membership[, 1L]), , drop = FALSE]
  }
  result <- assemble_kegg_gene_sets(membership, reference, org, category)
  official <- strsplit(links$version, "/", fixed = TRUE)[[1L]]
  acquired <- as.Date(as.POSIXct(links$checked, format = "%Y-%m-%dT%H:%M:%S", tz = "UTC"),
                      tz = "Asia/Shanghai")
  hash <- digest::digest(result, algo = "sha256")
  attr(result, "annotation") <- list(
    source = "kegg", date = as.character(acquired), version = substr(hash, 1L, 12L),
    sha256 = hash, official_date = official[[1L]], downloaded_date = as.character(acquired),
    upstream = list(genes_date = official[[2L]], names_date = names$version),
    license = "https://www.kegg.jp/kegg/rest/"
  )
  result
}

read_kegg_upstream <- function(org, category, data_dir) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  checkpoint <- tryCatch(read_kegg_checkpoint(org, category, data_dir),
                         error = function(error) NULL)
  if (!is.null(checkpoint)) {
    upstream_annotation_message(attr(checkpoint, "annotation"))
    return(checkpoint)
  }
  cache <- file.path(data_dir, "upstream", "kegg", org, paste0(category, ".rds"))
  saved <- tryCatch(if (file.exists(cache)) readRDS(cache), error = function(e) NULL)
  result <- tryCatch({
    base_url <- "https://rest.kegg.jp"
    read_kegg <- function(path) {
      body <- RCurl::getURL(paste0(base_url, "/", path), followlocation = TRUE,
                            failonerror = TRUE, connecttimeout = 5L, timeout = 20L)
      read_kegg_table(body)
    }
    links <- read_kegg(paste("link", org, category, sep = "/"))
    Sys.sleep(0.35)
    target <- if (category == "pathway") paste(category, org, sep = "/") else category
    terms <- read_kegg(paste0("list/", target))

    data <- assemble_kegg_gene_sets(links, terms, org, category)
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
