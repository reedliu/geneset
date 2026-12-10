#' Get EnrichrDB geneset and geneset_name
#' Geneset is a data.frame of 2 columns with term id and gene id
#'
#' @param org Organism from 'human' (default), 'fly', 'yeast', 'worm', or 'zebrafish'.
#' @param library Library name. Use \code{annotationCatalog(show = "libraries")} to list the
#'   available libraries for the selected organism.
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param data_dir Data cache location.
#' @param version A published or locally cached Enrichr release ID, or "latest".
#' @importFrom dplyr %>% filter pull
#'
#' @return A list including geneset and geneset name.
#' @details New collections come from the versioned OSS mirror. The default
#'   also accepts existing archives or local caches. Archive files without
#'   release metadata are identified as legacy data.
#' @export
#' @examples
#' \dontrun{
#' x = getEnrichrdb(org = "human", library = "GO_Biological_Process_2026",
#' data_dir = tempdir())
#' }

getEnrichrdb <- function(org = "human",
                         library = NULL,
                         download.method = NULL,
                         data_dir = NULL, version = NULL) {

  org <- normalize_enrichr_org(org)
  res <- read_enrichr_mirror(org, library, version, data_dir, download.method)

  #--- add org for other use ---#
  add_org <- geneset::ensOrg_name %>%
    dplyr::filter(tolower(common_name) %in% org) %>%
    dplyr::pull(latin_short_name)
  if(length(add_org)==0) add_org = NA

  res$organism <- add_org

  res$type <- 'enrichrdb'

  invisible(res)
}

utils::globalVariables(c("enrichr_metadata","organism","latin_short_name","ensOrg_name"))
