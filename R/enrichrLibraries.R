#' List available Enrichr gene-set libraries
#'
#' @param org Enrichr organism, as in [getEnrichrdb()].
#' @param data_dir Optional directory for the local catalog cache.
#' @param refresh Fetch the published OSS catalog when TRUE. Use FALSE to
#'   read the catalog offline. The bundled inventory is used if a published
#'   catalog is unavailable.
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
  source <- "enrichrdb"
  paths <- c(catalog = paste0(org, "/catalog.fst"))
  for (base in annotation_base_urls(source)) {
    result <- read_published_gene_sets(source, paths, data_dir, NULL, NULL, base,
                                       offline = !refresh)
    if (is.null(result)) next
    table <- result$catalog
    table$organism <- org
    info <- attr(result, "annotation")
    attr(table, "catalog") <- list(source = base, date = info$date,
                                   version = info$version, cached = !refresh)
    return(table)
  }
  table <- geneset::enrichr_metadata
  table <- table[table$organism == org, , drop = FALSE]
  attr(table, "catalog") <- list(source = "bundled enrichr_metadata", date = NA_character_, cached = TRUE)
  table
}
