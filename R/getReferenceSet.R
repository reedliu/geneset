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
#'   Direct database functions are `getInterPro()`, `getBgee()`, `getHPA()`,
#'   `getRhea()` and `getSTRING()`.
#' @md
#' @export
getReferenceSet <- function(source = c("interpro", "bgee", "hpa", "rhea", "string"),
                            org = "human", version = NULL, data_dir = NULL,
                            offline = FALSE) {
  read_reference_sets(match.arg(source), org, version, data_dir, offline)
}

read_reference_sets <- function(source, org, version, data_dir, offline) {
  key <- species_name_key(gsub("[ _]+", " ", custom_go_label(org, "org")))
  aliases <- c(human = "human", "homo sapiens" = "human", hsa = "human", "9606" = "human",
               mouse = "mouse", "mus musculus" = "mouse", mmu = "mouse", "10090" = "mouse")
  if (!key %in% names(aliases)) {
    getter <- c(interpro = "getInterPro", bgee = "getBgee", hpa = "getHPA",
                rhea = "getRhea", string = "getSTRING")[[source]]
    choices <- if (source == "hpa") names(aliases)[aliases == "human"] else names(aliases)
    species_error(org, getter, choices)
  }
  org <- aliases[[key]]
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

#' Get protein families and domains from InterPro
#'
#' @param org Human or mouse.
#' @param version Release ID from `annotationVersions()` or `"latest"`.
#' @param data_dir Data cache location.
#' @param offline Read the verified local copy without accessing the network.
#' @return A gene-set object with UniProt accessions from reviewed UniProtKB proteins.
#' @md
#' @export
getInterPro <- function(org = "human", version = NULL, data_dir = NULL, offline = FALSE) {
  read_reference_sets("interpro", org, version, data_dir, offline)
}

#' Get anatomical expression gene sets from Bgee
#'
#' @inheritParams getInterPro
#' @return A gene-set object with Ensembl gene IDs from gold-quality present calls.
#' @export
getBgee <- function(org = "human", version = NULL, data_dir = NULL, offline = FALSE) {
  read_reference_sets("bgee", org, version, data_dir, offline)
}

#' Get subcellular localization gene sets from the Human Protein Atlas
#'
#' @inheritParams getInterPro
#' @param org Human.
#' @return A gene-set object with human Ensembl gene IDs grouped by main location.
#' @export
getHPA <- function(org = "human", version = NULL, data_dir = NULL, offline = FALSE) {
  read_reference_sets("hpa", org, version, data_dir, offline)
}

#' Get biochemical reaction gene sets from Rhea
#'
#' @inheritParams getInterPro
#' @return A gene-set object with reviewed UniProtKB accessions grouped by master reaction.
#' @export
getRhea <- function(org = "human", version = NULL, data_dir = NULL, offline = FALSE) {
  read_reference_sets("rhea", org, version, data_dir, offline)
}

#' Get local network modules from STRING
#'
#' @inheritParams getInterPro
#' @return A gene-set object with Ensembl protein IDs.
#' @export
getSTRING <- function(org = "human", version = NULL, data_dir = NULL, offline = FALSE) {
  read_reference_sets("string", org, version, data_dir, offline)
}
