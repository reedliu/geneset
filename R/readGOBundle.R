custom_go_label <- function(value, argument) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(trimws(value))) {
    stop("'", argument, "' must be a non-empty character string.", call. = FALSE)
  }
  trimws(value)
}

custom_go_result <- function(tables, ont, metadata) {
  tables$organism <- paste0(metadata$organism, " (custom GO)")
  tables$type <- ont
  attr(tables, "annotation") <- metadata
  tables
}

custom_go_stem <- function(org, ont) {
  label <- gsub("[^a-zA-Z0-9]+", "_", org)
  label <- tolower(gsub("^_+|_+$", "", label))
  if (!nzchar(label)) label <- "organism"
  paste0(ont, "/", substr(label, 1L, 80L), "_", ont)
}

read_custom_go_bundle <- function(annotation_dir, ont, org, version) {
  annotation_dir <- path.expand(custom_go_label(annotation_dir, "annotation_dir"))
  manifest <- file.path(annotation_dir, "manifest.json")
  if (!file.exists(manifest)) stop("No custom GO manifest at ", manifest, call. = FALSE)
  index <- parse_annotation_index(
    paste(readLines(manifest, warn = FALSE, encoding = "UTF-8"), collapse = "\n"), "custom_go"
  )
  organism <- custom_go_label(index$organism, "manifest organism")
  if (!is.null(org) && !identical(tolower(custom_go_label(org, "org")), tolower(organism))) {
    stop("This GO bundle is for ", organism, ".", call. = FALSE)
  }
  release <- annotation_release_id(index)
  if (!is.null(version) && !identical(version, "latest") && !identical(version, release)) {
    stop("This GO bundle contains version ", release, ".", call. = FALSE)
  }
  parts <- c("geneset", "geneset_name")
  paths <- stats::setNames(paste0(custom_go_stem(organism, ont), "_", parts, ".fst"), parts)
  tables <- read_annotation_release(index, paths, base_url = NULL, cache_dir = annotation_dir,
                                     method = NULL, download = FALSE)
  if (is.null(tables)) stop("No ", toupper(ont), " annotations in this GO bundle.", call. = FALSE)
  metadata <- index[setdiff(names(index), c("schema_version", "files", "unmapped_go"))]
  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    message("geneset custom GO annotation ", release, " for ", organism)
  }
  custom_go_result(tables, ont, metadata)
}
