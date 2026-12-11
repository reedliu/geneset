#' Get HgDisease geneset and geneset_name
#' Human disease gene sets from Disease Ontology (DO),DisGeNET,
#' Network of Cancer Genes (NCG) versions 6 and 7, COVID-19, the Human Phenotype Ontology (HPO), and Orphadata.
#' Geneset is a data.frame of 2 columns with term id and gene id;
#' Geneset_name is a data.frame of 2 columns with term id and term description
#'
#' @param source Choose from 'do', 'ncg_v7', 'ncg_v6', 'disgenet', 'covid19',
#'   'covid19_clinical', 'hpo', or 'orphadata'. Both COVID-19 options select
#'   the versioned human clinical expression collection.
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param data_dir Directory for downloaded annotations. Defaults to \code{tools::R_user_dir("geneset", "data")}.
#' @param version An annotation release ID from \code{findSets(show = "versions")},
#'   or \code{"latest"}. A missing value uses the configured version, if
#'   set, or the latest release.
#' @details Use `getDO()`, `getDisGeNET()`, `getNCG()`, `getCOVID19()`,
#'   `getHPO()` or `getOrphadata()` to call a database directly.
#' @importFrom dplyr %>% filter pull
#'
#' @return A list.
#' @keywords internal
#' @export
#' @examples
#' \dontrun{
#' x = getHgDisease(source = "do", data_dir = tempdir())
#' }
getHgDisease <- function(source = c('do','disgenet','ncg_v7','ncg_v6','covid19','hpo','orphadata',
                                   'covid19_clinical'),
                         download.method = NULL,
                         data_dir = NULL, version = NULL) {

  read_disease_sets(match.arg(source), download.method, data_dir, version)
}

read_disease_sets <- function(source, download.method, data_dir, version) {
  family <- if (source == "covid19") "covid19_clinical" else source
  parts <- if (source %in% c("ncg_v6", "ncg_v7")) "geneset" else c("geneset", "geneset_name")
  res <- read_gene_sets(family, "human", data_dir, download.method, parts = parts,
                        version = version)
  res$organism <- "hsapiens"
  res$type <- source

  invisible(res)
}

#' Get Disease Ontology gene sets
#'
#' @inheritParams getHgDisease
#' @return A human gene-set object with Disease Ontology terms.
#' @export
getDO <- function(version = NULL, data_dir = NULL, download.method = NULL) {
  read_disease_sets("do", download.method, data_dir, version)
}

#' Get DisGeNET disease gene sets
#'
#' @inheritParams getHgDisease
#' @return A human gene-set object from the available DisGeNET archive.
#' @export
getDisGeNET <- function(version = NULL, data_dir = NULL, download.method = NULL) {
  read_disease_sets("disgenet", download.method, data_dir, version)
}

#' Get Network of Cancer Genes sets
#'
#' @inheritParams getHgDisease
#' @param edition NCG edition. Choose `"v7"` or `"v6"`.
#' @return A human gene-set object for the selected NCG edition.
#' @md
#' @export
getNCG <- function(edition = c("v7", "v6"), version = NULL, data_dir = NULL,
                   download.method = NULL) {
  read_disease_sets(paste0("ncg_", match.arg(edition)), download.method, data_dir, version)
}

#' Get human COVID-19 clinical expression gene sets
#'
#' @inheritParams getHgDisease
#' @return A human gene-set object with clinical expression signatures.
#' @export
getCOVID19 <- function(version = NULL, data_dir = NULL, download.method = NULL) {
  read_disease_sets("covid19", download.method, data_dir, version)
}

#' Get Human Phenotype Ontology gene sets
#'
#' @inheritParams getHgDisease
#' @return A human gene-set object with HPO terms and NCBI Gene IDs.
#' @export
getHPO <- function(version = NULL, data_dir = NULL, download.method = NULL) {
  read_disease_sets("hpo", download.method, data_dir, version)
}

#' Get rare disease gene sets from Orphadata
#'
#' @inheritParams getHgDisease
#' @return A human gene-set object with Orphanet disorders.
#' @export
getOrphadata <- function(version = NULL, data_dir = NULL, download.method = NULL) {
  read_disease_sets("orphadata", download.method, data_dir, version)
}

