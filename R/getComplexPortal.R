#' Get a versioned Complex Portal protein complex collection
#'
#' @param org A common species name, scientific name, or NCBI taxonomy ID.
#' @param version Snapshot ID from [annotationVersions()] or `"latest"`.
#' @param data_dir Data cache location.
#' @param download.method Download method passed to [utils::download.file()].
#' @return A gene-set object with UniProt accessions and an `evidence` table.
#' @export
getComplexPortal <- function(org = "human", version = NULL, data_dir = NULL,
                             download.method = NULL) {
  key <- catalog_species_key(custom_go_label(org, "org"))
  taxonomy <- complex_portal_taxonomy
  taxon <- taxonomy$taxon[match(key, catalog_species_key(taxonomy$organism))]
  aliases <- c(human = "9606", mouse = "10090", rat = "10116", yeast = "559292",
               zebrafish = "7955", fly = "7227", worm = "6239")
  if (key %in% names(aliases)) taxon <- aliases[[key]]
  if (grepl("^[1-9][0-9]*$", key)) taxon <- key
  if (is.na(taxon)) stop("Use a scientific name or NCBI taxonomy ID.", call. = FALSE)
  source <- "complexportal"
  parts <- c("geneset", "geneset_name", "evidence")
  paths <- stats::setNames(paste0(taxon, "_", parts, ".fst"), parts)
  result <- versioned_gene_sets(source, paths, data_dir, download.method, version)
  if (is.null(result)) {
    stop("No published or verified Complex Portal annotation for taxonomy ID ",
         taxon, ".", call. = FALSE)
  }
  info <- attr(result, "annotation")
  info$id_type <- "UNIPROT"
  info$taxon <- taxon
  attr(result, "annotation") <- info
  result$organism <- paste0(org, " (Complex Portal)")
  result$type <- source
  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    message("geneset Complex Portal annotation ", annotation_release_id(info))
  }
  invisible(result)
}

complex_portal_taxonomy <- data.frame(
  taxon = c("562", "3702", "6239", "7227", "7955", "9031", "9606", "9823",
            "9913", "10090", "10116", "559292"),
  organism = c("Escherichia coli", "Arabidopsis thaliana", "Caenorhabditis elegans",
               "Drosophila melanogaster", "Danio rerio", "Gallus gallus", "Homo sapiens",
               "Sus scrofa", "Bos taurus", "Mus musculus", "Rattus norvegicus",
               "Saccharomyces cerevisiae"),
  stringsAsFactors = FALSE
)
