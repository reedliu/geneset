#' Get KEGG geneset and geneset_name
#' Geneset is a data.frame of 2 columns with term id and gene id;
#' Geneset_name is a data.frame of 2 columns with term id and term description
#'
#' @param org Organism name from `kegg_org`.
#' @param category Choose one category from "pathway","module", "enzyme",
#' 'disease' (human only),'drug' (human only) or 'network' (human only)
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param data_dir data saving location, default is the package data directory
#' @param version A release ID or `"latest"`. The KEGG REST API serves the
#'   current release.
#' @param source Use `"oss"` for the published archive or `"rest"` to retrieve
#'   one organism and category from the KEGG REST API.
#' @param annotation_dir Directory containing a local KEGG snapshot and its
#'   `manifest.json`. Supply it to read a snapshot from disk.
#' @importFrom dplyr %>% filter pull
#'
#' @return A list including geneset and geneset name.
#' @export
#' @examples
#' \dontrun{
#' x = getKEGG(org = "hsa",category = "pathway", data_dir = tempdir())
#' current <- getKEGG("human", source = "rest")
#' }
getKEGG <- function(org = 'hsa',
                    category = c('pathway','module','enzyme','disease','drug','network'),
                    download.method = NULL,
                    data_dir = NULL, source = "oss",
                    version = NULL, annotation_dir = NULL) {

  #--- args ---#
  category <- match.arg(category)
  source <- match.arg(source, c("oss", "rest"))
  org <- map_kegg_org(org)

  if (category %in% c('disease', 'drug', 'network') && org != 'hsa') {
    stop('KEGG category "', category, '" supports human only.', call. = FALSE)
  }

  stem <- file.path(category, org)
  if (!is.null(annotation_dir)) {
    if (source == "rest") stop("Use source = 'oss' with annotation_dir.", call. = FALSE)
    res <- read_kegg_snapshot(annotation_dir, stem, version)
  } else if (source == "rest") {
    if (!is.null(version) && !identical(version, "latest")) {
      stop("KEGG REST only serves the current release.", call. = FALSE)
    }
    res <- read_kegg_rest(org, category)
  } else {
    res <- read_gene_sets("kegg", stem, data_dir, download.method,
                          version = version, versioned = TRUE,
                          allow_legacy = is.null(version) || identical(version, "latest"))
  }

  #--- add org for other use ---#
  org2 <- geneset::kegg_org %>%
    dplyr::filter(kegg_name %in% org) %>%
    dplyr::pull(latin_full_name)

  add_org <- geneset::ensOrg_name %>%
    dplyr::filter(latin_full_name %in% org2) %>%
    dplyr::pull(latin_short_name)
  if(length(add_org)==0) add_org = org

  res$organism <- add_org

  res$type <- 'kegg'

  invisible(res)
}

utils::globalVariables(c("kegg_name", "kegg_org","latin_short_name"))

