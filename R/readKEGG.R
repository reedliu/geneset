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
  result <- read_annotation_release(index, paths, base_url = NULL, cache_dir = NULL,
                                    method = NULL, download = FALSE,
                                    release_dir = dirname(manifest))
  if (is.null(result)) stop("No KEGG annotation for ", stem, " in this snapshot.", call. = FALSE)
  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    message("geneset local KEGG annotation ", release)
  }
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

read_kegg_rest <- function(org, category) {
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
  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    message("geneset KEGG REST ", category, " for ", org,
            if (!is.na(date)) paste0(" (", date, ")"))
  }
  structure(list(geneset = unique(geneset), geneset_name = names_table), annotation = annotation)
}
