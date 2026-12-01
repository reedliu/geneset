#' List available Enrichr gene-set libraries
#'
#' @param org Enrichr organism, as in [getEnrichrdb()].
#' @param data_dir Optional directory for the local catalog cache.
#' @param refresh Fetch the current catalog when TRUE. Use FALSE to read the
#'   saved catalog offline. The bundled catalog is used if a saved catalog is unavailable.
#' @return A data frame of library names and coverage statistics. The
#'   `catalog` attribute records its source, retrieval date and whether it
#'   was read from cache.
#' @md
#' @export
#' @examples
#' libraries <- enrichrLibraries("human", refresh = FALSE)
#' head(libraries)
enrichrLibraries <- function(org = "human", data_dir = NULL, refresh = TRUE) {
  org <- normalize_enrichr_org(org)
  if (!is.logical(refresh) || length(refresh) != 1L || is.na(refresh)) {
    stop("'refresh' must be TRUE or FALSE.", call. = FALSE)
  }
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  cache <- file.path(data_dir, "upstream", "enrichrdb", org, "catalog.rds")
  url <- paste0("https://maayanlab.cloud/", enrichr_sites[[org]], "/datasetStatistics")

  if (refresh) {
    table <- tryCatch({
      json <- RCurl::getURL(url, failonerror = TRUE, followlocation = TRUE,
                           connecttimeout = 5L, timeout = 20L)
      records <- jsonlite::fromJSON(json)$statistics
      fields <- c("libraryName", "numTerms", "geneCoverage", "genesPerTerm")
      if (!is.data.frame(records) || !nrow(records) || !all(fields %in% names(records)) ||
          !is.character(records$libraryName) || anyNA(records$libraryName) ||
          any(!nzchar(records$libraryName)) || anyDuplicated(records$libraryName) ||
          !all(vapply(records[fields[-1L]], function(x) {
            is.numeric(x) && all(is.finite(x) & x >= 0)
          }, logical(1)))) {
        stop("Invalid Enrichr catalog.")
      }
      result <- stats::setNames(records[fields],
        c("library", "term_number", "gene_coverage", "genes_per_term"))
      result$organism <- org
      attr(result, "catalog") <- list(source = url, date = as.character(Sys.Date()), cached = FALSE)
      result
    }, error = function(e) NULL)
    if (!is.null(table)) {
      tryCatch({
        make_dir(dirname(cache))
        staged <- tempfile(tmpdir = dirname(cache))
        on.exit(unlink(staged), add = TRUE)
        saveRDS(table, staged)
        invisible(file.rename(staged, cache))
      }, error = function(e) NULL)
      return(table)
    }
  }

  table <- tryCatch(if (file.exists(cache)) readRDS(cache), error = function(e) NULL)
  info <- attr(table, "catalog", exact = TRUE)
  if (is.data.frame(table) && is.list(info) && identical(info$source, url) &&
      nrow(table) > 0L && identical(unique(table$organism), org)) {
    info$cached <- TRUE
    attr(table, "catalog") <- info
    return(table)
  }
  table <- geneset::enrichr_metadata
  table <- table[table$organism == org, , drop = FALSE]
  attr(table, "catalog") <- list(source = "bundled enrichr_metadata", date = NA_character_, cached = TRUE)
  table
}
