#' Get Reactome geneset and geneset_name
#' Geneset is a data.frame of 2 columns with term id and gene id;
#' Geneset_name is a data.frame of 2 columns with term id and term description
#'
#' @param org Organism name from `reactome_org`.
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param data_dir Directory for downloaded annotations. Defaults to \code{tools::R_user_dir("geneset", "data")}.
#' @param version An annotation release ID from \code{findSets(show = "versions")},
#'   or \code{"latest"}. A missing value uses the configured version, if
#'   set, or the latest release.
#' @importFrom dplyr %>% filter pull
#'
#' @return A list including geneset and geneset name.
#' @export
#' @examples
#' \dontrun{
#' x = getReactome(org = "human", data_dir = tempdir())
#' }
getReactome <- function(org = 'human',
                        download.method = NULL,
                        data_dir = NULL, version = NULL) {

  #--- args ---#
  org <- map_reactome_org(org)

  res <- read_gene_sets("reactome", org, data_dir, download.method,
                        legacy_stem = org, version = version)

  #--- add org for other use ---#
  org2 <- gsub('_',' ',org)
  add_org <- geneset::ensOrg_name %>%
    dplyr::filter(tolower(latin_full_name) %in% tolower(org2)) %>%
    dplyr::pull(latin_short_name)
  if(length(add_org)==0) add_org = NA

  res$organism <- add_org

  res$type <- 'reactome'

  invisible(res)
}

utils::globalVariables(c("reactome_org","latin_short_name"))
