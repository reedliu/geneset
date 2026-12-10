kegg_oss_base <- function() {
  "https://genekitr-geneset.oss-cn-shenzhen.aliyuncs.com/anno/geneset/v2/kegg"
}

kegg_name_archive <- "2026-12-08-c4a5396c72f3"

kegg_paths <- function(org, category) {
  stem <- file.path(category, org)
  names_stem <- if (category %in% c("brite", "ko")) file.path(category, "terms") else stem
  c(geneset = paste0(stem, "_geneset.fst"),
    geneset_name = paste0(names_stem, "_geneset_name.fst"))
}

kegg_annotation_versions <- function(bases, category, org, data_dir, offline) {
  paths <- kegg_paths(org, category)
  name_path <- paths[["geneset_name"]]
  archive_bases <- setdiff(bases, kegg_oss_base())
  has_archived_names <- category %in% c("pathway", "module", "disease", "drug") &&
    kegg_oss_base() %in% bases && any(vapply(archive_bases, function(base) {
    if (offline) {
      archives <- available_cached_indexes("kegg", base, data_dir, name_path)
      return(kegg_name_archive %in% vapply(archives, annotation_release_id, ""))
    }
    archive <- fetch_annotation_index(paste0(base, "/releases/", kegg_name_archive, "/manifest.json"),
                                      "kegg")
    !is.null(archive) && annotation_release_id(archive) == kegg_name_archive &&
      name_path %in% names(archive$files)
  }, logical(1)))

  indexes <- lapply(bases, function(base) {
    reads_archive <- identical(base, kegg_oss_base()) && has_archived_names
    compatible <- function(index) {
      files <- names(index$files)
      all(paths %in% files) ||
        (reads_archive && paths[["geneset"]] %in% files && !name_path %in% files)
    }
    if (offline) {
      indexes <- available_cached_indexes("kegg", base, data_dir, paths)
      if (reads_archive) {
        memberships <- available_cached_indexes("kegg", base, data_dir, paths[["geneset"]])
        indexes <- c(indexes, Filter(function(index) !name_path %in% names(index$files), memberships))
      }
      return(list(history = Filter(compatible, indexes)))
    }

    index <- fetch_annotation_index(paste0(base, "/latest.json"), "kegg")
    if (is.null(index)) return(list())
    current <- annotation_release_id(index)
    history <- unique(vapply(index$releases, annotation_release_id, ""))
    older <- lapply(setdiff(history, current), function(version) {
      old <- fetch_annotation_index(paste0(base, "/releases/", version, "/manifest.json"), "kegg")
      if (!is.null(old) && annotation_release_id(old) == version) old
    })
    list(current = Filter(compatible, list(index)),
         history = Filter(compatible, Filter(Negate(is.null), older)))
  })
  current <- unlist(lapply(indexes, `[[`, "current"), recursive = FALSE)
  history <- unlist(lapply(indexes, `[[`, "history"), recursive = FALSE)
  history <- history[order(vapply(history, `[[`, "", "date"), decreasing = TRUE)]
  indexes <- c(current, history)
  if (!length(indexes)) {
    if (!offline) return(kegg_annotation_versions(bases, category, org, data_dir, offline = TRUE))
    stop("No published or cached KEGG ", category, " release for ", org, ".", call. = FALSE)
  }
  for (i in seq_along(indexes)) {
    date <- indexes[[i]]$upstream$category_dates[[category]]
    if (!is.null(date)) indexes[[i]]$official_date <- date
  }
  versions <- annotation_version_table(indexes, include_history = FALSE)
  if (offline) attr(versions, "cached") <- TRUE
  versions
}

kegg_version_error <- function(error, org, category, data_dir) {
  detail <- conditionMessage(error)
  if (!grepl("^Pinned kegg annotation |^KEGG release .* does not include ", detail)) stop(error)
  versions <- tryCatch(annotationVersions("kegg", org = org, data_dir = data_dir, category = category),
                       error = function(e) NULL)
  choices <- versions$id
  choices <- choices[!vapply(choices, grepl, logical(1), x = detail, fixed = TRUE)]
  if (!length(choices)) stop(error)
  stop(detail, ' Try version = "', choices[1L], '" for ', category, " / ", org, ".",
       call. = FALSE)
}

read_kegg_oss <- function(stem, category, data_dir, method, version) {
  if (!is.null(getOption("geneset.annotation_url")) ||
      !category %in% c("pathway", "module", "disease", "drug", "brite", "ko")) return(NULL)

  pins <- getOption("geneset.annotation_versions")
  if (is.null(version) && "kegg" %in% names(pins)) version <- pins[["kegg"]]
  if (identical(version, "latest")) version <- NULL
  if (!is.null(version) && (!is.character(version) || length(version) != 1L || is.na(version) ||
      !grepl("^\\d{4}-\\d{2}-\\d{2}-[0-9a-f]{12}$", version))) return(NULL)

  orthology <- category %in% c("brite", "ko")
  paths <- kegg_paths(basename(stem), category)
  base <- kegg_oss_base()
  result <- read_published_gene_sets("kegg", paths, data_dir, method, version, base,
                                     download_attempts = 3L)
  if (!is.null(result)) return(result)

  if (orthology) {
    if (!is.null(version)) {
      index <- fetch_annotation_index(paste0(base, "/releases/", version, "/manifest.json"), "kegg")
      if (!is.null(index) && identical(annotation_release_id(index), version) &&
          !all(paths %in% names(index$files))) {
        stop("KEGG release ", version, " does not include ", category, " for ",
             basename(stem), ".", call. = FALSE)
      }
    }
    return(NULL)
  }

  # Releases that omit names use the frozen KEGG name archive.
  result <- read_published_gene_sets(
    "kegg", paths["geneset"], data_dir, method, version, base,
    accepts = function(index) !paths[["geneset_name"]] %in% names(index$files),
    download_attempts = 3L
  )
  if (is.null(result)) return(NULL)

  archive <- versioned_gene_sets("kegg", paths["geneset_name"], data_dir, method, kegg_name_archive)
  result$geneset_name <- archive$geneset_name
  ids <- unique(result$geneset$id)
  unnamed <- setdiff(ids, result$geneset_name$id)
  result$geneset_name <- rbind(result$geneset_name, data.frame(id = unnamed, name = unnamed))
  attr(result, "annotation")$name_version <- kegg_name_archive
  result
}

read_kegg_snapshot <- function(annotation_dir, stem, version) {
  manifest <- file.path(path.expand(annotation_dir), "manifest.json")
  if (!file.exists(manifest)) stop("No KEGG manifest at ", manifest, call. = FALSE)
  index <- parse_annotation_index(manifest, "kegg")
  release <- annotation_release_id(index)
  if (!is.null(version) && !identical(version, "latest") && !identical(version, release)) {
    stop("This KEGG snapshot contains version ", release, ".", call. = FALSE)
  }

  parts <- c("geneset", "geneset_name")
  paths <- stats::setNames(paste0(stem, "_", parts, ".fst"), parts)
  shared <- paste0(dirname(stem), "/terms_geneset_name.fst")
  if (shared %in% names(index$files)) paths["geneset_name"] <- shared
  result <- read_annotation_release(index, paths, base_url = NULL, cache_dir = NULL,
                                    method = NULL, download = FALSE,
                                    release_dir = dirname(manifest))
  if (is.null(result)) stop("No KEGG annotation for ", stem, " in this snapshot.", call. = FALSE)
  result
}

kegg_rest_text <- function(path) {
  # KEGG asks clients to stay within three requests per second.
  Sys.sleep(0.35)
  RCurl::getURL(paste0("https://rest.kegg.jp/", path), failonerror = TRUE,
                 connecttimeout = 5L, timeout = 30L)
}

kegg_rest_table <- function(path, columns) {
  content <- kegg_rest_text(path)
  if (!nzchar(trimws(content))) stop("No KEGG records for ", path, ".", call. = FALSE)
  data <- utils::read.delim(text = content, header = FALSE, col.names = columns,
                            colClasses = "character", quote = "", comment.char = "",
                            na.strings = NULL)
  data$id <- sub("^[^:]+:", "", data$id)
  data
}

fetch_kegg_rest <- function(org, category) {
  geneset <- kegg_rest_table(paste("link", org, category, sep = "/"), c("id", "gene"))
  geneset$gene <- sub(paste0("^", org, ":"), "", geneset$gene)
  if (category == "module") geneset$id <- sub(paste0("^", org, "_"), "", geneset$id)

  names_table <- kegg_rest_table(paste0("list/", category), c("id", "name"))
  if (category == "pathway") names_table$id <- sub("^map", org, names_table$id)
  unnamed <- setdiff(geneset$id, names_table$id)
  names_table <- rbind(names_table, data.frame(id = unnamed, name = unnamed))

  info <- strsplit(kegg_rest_text("info/kegg"), "\n", fixed = TRUE)[[1L]]
  line <- grep(paste0("^\\s*", category, "\\s+"), info, value = TRUE)
  date <- regmatches(line, regexpr("[0-9]{4}/[0-9]{2}/[0-9]{2}", line))
  date <- if (length(date)) gsub("/", "-", date[[1L]], fixed = TRUE) else NA_character_
  annotation <- list(source = "kegg_rest", date = date, official_date = date,
                     downloaded_date = as.character(Sys.Date()))
  structure(list(geneset = unique(geneset), geneset_name = names_table), annotation = annotation)
}

read_kegg_rest <- function(org, category, data_dir, refresh) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  directory <- file.path(data_dir, "upstream", "kegg_rest", org)
  path <- file.path(directory, paste0(category, ".rds"))
  cached <- if (file.exists(path)) tryCatch(readRDS(path), error = function(e) NULL)
  age <- as.numeric(difftime(Sys.time(), file.mtime(path), units = "hours"))
  use_cache <- !refresh && !is.null(cached) && isTRUE(age < 24)
  result <- if (use_cache) cached else tryCatch(fetch_kegg_rest(org, category), error = identity)
  if (inherits(result, "error")) {
    if (refresh || is.null(cached)) stop(result)
    warning("KEGG download failed. Using the cached data. ", conditionMessage(result), call. = FALSE)
    result <- cached
    use_cache <- TRUE
  }

  if (!use_cache) {
    make_dir(directory)
    staged <- tempfile(tmpdir = directory)
    on.exit(unlink(staged))
    saveRDS(result, staged)
    file.rename(staged, path)
  }
  annotation <- attr(result, "annotation")
  annotation$cached <- use_cache
  attr(result, "annotation") <- annotation
  result
}
