#' Get HgDisease geneset and geneset_name
#' Human disease gene sets from Disease Ontology (DO),DisGeNET,
#' Network of Cancer Genes (NCG) versions 6 and 7, COVID-19, the Human Phenotype Ontology (HPO), and Orphadata.
#' Geneset is a data.frame of 2 columns with term id and gene id;
#' Geneset_name is a data.frame of 2 columns with term id and term description
#'
#' @param source Choose from 'do', 'ncg_v7', 'ncg_v6', 'disgenet', 'covid19',
#'   'covid19_clinical', 'hpo', or 'orphadata'. The clinical COVID-19 collection
#'   contains human patient expression signatures.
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

  #--- args ---#
  source <- match.arg(source)

  if (source == "do") {
    res <- versioned_gene_sets(
      source, c(geneset = "human_geneset.fst", geneset_name = "human_geneset_name.fst"),
      data_dir, download.method, version
    )
    if (!is.null(res)) {
      upstream_annotation_message(attr(res, "annotation"))
      res$organism <- "hsapiens"
      res$type <- source
      return(invisible(res))
    }
    version <- NULL
  }

  parts <- if (source %in% c("do", "disgenet", "hpo", "orphadata", "covid19_clinical")) {
    c("geneset", "geneset_name")
  } else {
    "geneset"
  }
  family <- if (source %in% c("hpo", "orphadata", "covid19_clinical")) source else "hgdisease"
  stem <- if (family != "hgdisease") "human" else file.path(source, "human")
  res <- read_gene_sets(family, stem, data_dir, download.method, parts = parts, version = version)

  #--- add org for other use ---#
  res$organism <- 'hsapiens'

  res$type <- source

  invisible(res)
}

