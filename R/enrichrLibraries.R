#' List available Enrichr gene-set libraries
#'
#' @param org Enrichr organism, as in [getEnrichrdb()].
#' @param data_dir Optional directory for the local catalog cache.
#' @param refresh Fetch the published OSS catalog when TRUE. Use FALSE to
#'   read the catalog offline. Both modes include libraries in the local
#'   research cache. The bundled inventory is used when neither is available.
#' @return A data frame of library names and coverage statistics. The
#'   `catalog` attribute records its source, retrieval date and whether it
#'   was read from cache.
#' @param search Optional case-insensitive regular expression for library names.
#' @md
#' @keywords internal
#' @export
#' @examples
#' libraries <- enrichrLibraries("human", refresh = FALSE)
#' head(libraries)
#' enrichrLibraries("human", refresh = FALSE, search = "CellMarker|LINCS|ChEA")
enrichrLibraries <- function(org = "human", data_dir = NULL, refresh = TRUE, search = NULL) {
  org <- normalize_enrichr_org(org)
  if (!is.logical(refresh) || length(refresh) != 1L || is.na(refresh)) {
    stop("'refresh' must be TRUE or FALSE.", call. = FALSE)
  }
  source <- "enrichrdb"
  paths <- c(catalog = paste0(org, "/catalog.fst"))
  table <- NULL
  info <- NULL
  for (base in annotation_base_urls(source)) {
    result <- read_published_gene_sets(source, paths, data_dir, NULL, NULL, base,
                                       offline = !refresh)
    if (is.null(result)) next
    table <- result$catalog
    table$organism <- org
    info <- attr(result, "annotation")
    info <- list(source = base, date = info$date, version = info$version, cached = !refresh)
    break
  }
  archive <- collection_indexes("enrichrdb_archive", data_dir, offline = !refresh)
  if (length(archive)) {
    bundled <- geneset::enrichr_metadata
    bundled <- bundled[bundled$organism == org, , drop = FALSE]
    paths <- vapply(bundled$library, function(library) enrichr_mirror_path(org, library),
                    character(1))
    available <- unique(unlist(lapply(archive, function(index) names(index$files))))
    table <- rbind(table, bundled[paths %in% available & !bundled$library %in% table$library,
                                  , drop = FALSE])
    if (is.null(info)) {
      info <- archive[[1L]][c("source", "date", "version")]
      info$cached <- !refresh
    }
  }
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  path <- file.path(data_dir, "upstream", source, "catalog.json")
  local <- tryCatch(if (file.exists(path)) jsonlite::fromJSON(path),
                    error = function(error) NULL)
  fields <- names(geneset::enrichr_metadata)
  if (is.data.frame(local) && all(fields %in% names(local))) {
    local <- local[local$organism %in% org, fields, drop = FALSE]
    if (nrow(local)) {
      table <- rbind(table, local[!local$library %in% table$library, , drop = FALSE])
      if (is.null(info)) info <- list(source = "local research cache", date = NA_character_, cached = TRUE)
    }
  }
  if (is.null(table)) {
    table <- geneset::enrichr_metadata
    table <- table[table$organism == org, , drop = FALSE]
    info <- list(source = "bundled enrichr_metadata", date = NA_character_, cached = TRUE)
  }
  if (!is.null(search)) {
    search <- custom_go_label(search, "search")
    table <- table[grepl(search, table$library, ignore.case = TRUE), , drop = FALSE]
  }
  attr(table, "catalog") <- info
  table
}
