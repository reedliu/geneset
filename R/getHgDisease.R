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
#' @param data_dir data saving location, default is the package data directory
#' @param version An annotation release ID from \code{annotationVersions()},
#'   or \code{"latest"}. A missing value uses the configured version, if
#'   set, or the latest release.
#' @importFrom dplyr %>% filter pull
#'
#' @return A list.
#' @export
#' @examples
#' \donttest{
#' x = getHgDisease(source = "do", data_dir = tempdir())
#' }
getHgDisease <- function(source = c('do','disgenet','ncg_v7','ncg_v6','covid19','hpo','orphadata',
                                   'covid19_clinical'),
                         download.method = NULL,
                         data_dir = NULL, version = NULL) {

  source <- match.arg(source)
  family <- if (source == "covid19") "covid19_clinical" else source
  parts <- if (source %in% c("ncg_v6", "ncg_v7")) "geneset" else c("geneset", "geneset_name")
  res <- read_gene_sets(family, "human", data_dir, download.method, parts = parts,
                        version = version)
  res$organism <- "hsapiens"
  res$type <- source

  invisible(res)
}

