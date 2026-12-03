#' Get a versioned reference gene-set collection
#'
#' @param source Database to use. Choose InterPro, Bgee, HPA, Rhea, or STRING.
#' @param org Human or mouse. HPA is available for human.
#' @param version Release ID from [annotationVersions()] or `"latest"`.
#' @param data_dir Data cache location.
#' @param offline Read the verified local copy without network access.
#' @return A list with `geneset`, `geneset_name`, `organism`, and `type`.
#'   The `annotation` attribute records the release and identifier type.
#' @details InterPro contains protein families and domains from reviewed
#'   UniProtKB proteins. Bgee groups gold-quality present calls by anatomy.
#'   HPA uses main subcellular protein locations. Rhea groups reviewed
#'   UniProtKB proteins by master reaction. Bgee and HPA use Ensembl gene IDs.
#'   InterPro and Rhea use UniProt accessions. STRING contains local network
#'   clusters and uses Ensembl protein IDs without the STRING taxonomy prefix.
#'   Use the same identifiers for
#'   enrichment input and background.
#' @md
#' @export
getReferenceSet <- function(source = c("interpro", "bgee", "hpa", "rhea", "string"),
                            org = "human", version = NULL, data_dir = NULL,
                            offline = FALSE) {
  source <- match.arg(source)
  org <- collection_organism(org, source)
  if (source == "hpa" && org != "human") {
    stop("HPA supports human.", call. = FALSE)
  }
  organism <- c(human = "Homo sapiens", mouse = "Mus musculus")[[org]]
  parts <- c("geneset", "geneset_name")
  paths <- stats::setNames(paste0(gsub(" ", "_", organism), "_", parts, ".fst"), parts)
  result <- versioned_gene_sets(source, paths, data_dir, NULL, version, offline = offline)
  if (is.null(result)) {
    stop("No published or verified cached ", source, " snapshot for ", organism, ".", call. = FALSE)
  }

  info <- attr(result, "annotation")
  info$id_type <- reference_id_type[[source]]
  attr(result, "annotation") <- info
  result$organism <- paste0(organism, " (", source, ")")
  result$type <- source
  upstream_annotation_message(info)
  invisible(result)
}

reference_id_type <- c(interpro = "UNIPROT", bgee = "ENSEMBL", hpa = "ENSEMBL",
                       rhea = "UNIPROT", string = "ENSEMBLPROT")
