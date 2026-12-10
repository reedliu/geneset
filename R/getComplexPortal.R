#' Get curated protein complexes from Complex Portal
#'
#' @param org Common name, scientific name or NCBI taxonomy ID.
#' @param version Release ID from \code{findSets(source = "complexportal", show = "versions")}
#'   or \code{"latest"}.
#' @param data_dir Data cache location.
#' @param offline Read a verified local release without accessing the network.
#' @return A list of complex-member pairs (`geneset`), complex names
#'   (`geneset_name`) and evidence codes (`evidence`). Members use UniProt
#'   accessions. The `annotation` attribute records the release and taxon.
#' @md
#' @export
#' @examples
#' \dontrun{
#' sets <- getComplexPortal("human")
#' subset(sets$geneset, id == "CPX-4526")
#' }
getComplexPortal <- function(org = "human", version = NULL, data_dir = NULL,
                             offline = FALSE) {
  org <- custom_go_label(as.character(org), "org")
  species <- complex_portal_species()
  key <- species_name_key(org)
  taxon <- names(species)[match(key, species_words(species))]
  if (is.na(taxon) && identical(key, "saccharomyces cerevisiae")) taxon <- "559292"
  if (grepl("^[1-9][0-9]*$", org)) taxon <- org

  if (is.na(taxon) || !taxon %in% names(species)) {
    catalog <- tryCatch(read_species_catalog(data_dir, offline), error = function(e) NULL)
    published <- unlist(catalog$databases$complexportal$organisms)
    species <- c(species, published[!names(published) %in% names(species)])
    if (is.na(taxon)) {
      taxon <- names(species)[match(key, species_words(species))]
    }
  }
  if (is.na(taxon)) species_error(org, "getComplexPortal", species)

  parts <- c("geneset", "geneset_name", "evidence")
  paths <- stats::setNames(paste0(taxon, "_", parts, ".fst"), parts)
  result <- versioned_gene_sets("complexportal", paths, data_dir, NULL, version, offline)
  if (is.null(result)) {
    stop("No published or verified cached Complex Portal release for taxonomy ID ",
         taxon, ".", call. = FALSE)
  }

  organism <- unname(species[taxon])
  if (is.na(organism)) organism <- taxon
  info <- attr(result, "annotation")
  info$taxon <- taxon
  info$organism <- organism
  attr(result, "annotation") <- info
  result$organism <- organism
  result$type <- "complexportal"
  upstream_annotation_message(info)
  invisible(result)
}

complex_portal_species <- function() {
  file <- system.file("extdata", "complex-portal-species.tsv", package = "geneset")
  species <- utils::read.delim(file, colClasses = "character")
  stats::setNames(species$organism, species$taxon)
}
