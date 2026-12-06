#' Get KEGG geneset and geneset_name
#' Geneset is a data.frame of 2 columns with term id and gene id;
#' Geneset_name is a data.frame of 2 columns with term id and term description
#'
#' @param org Organism name from `kegg_org`.
#' @param category Choose one category from "pathway","module", "enzyme",
#' 'disease' (human only),'drug' (human only) or 'network' (human only)
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param data_dir data saving location, default is the package data directory
#' @param version A published OSS release ID or "latest".
#' @param source Use the OSS archive or the official KEGG collection.
#'   `"kegg"` uses the local nightly checkpoint when available and requests
#'   the KEGG API for collections absent from that checkpoint. KEGG makes
#'   its API available for academic use by academic users.
#' @importFrom dplyr %>% filter pull
#'
#' @return A list including geneset and geneset name.
#' @export
#' @examples
#' \donttest{
#' x = getKEGG(org = "hsa",category = "pathway", data_dir = tempdir())
#' }
getKEGG <- function(org = 'hsa',
                    category = c('pathway','module','enzyme','disease','drug','network'),
                    download.method = NULL,
                    data_dir = NULL, source = c("oss", "kegg"),
                    version = NULL) {

  #--- args ---#
  category <- match.arg(category)
  source <- match.arg(source)
  org <- map_kegg_org(org)

  if (category %in% c('disease', 'drug', 'network') && org != 'hsa') {
    stop('KEGG category "', category, '" supports human only.', call. = FALSE)
  }

  res <- if (source == "kegg") {
    if (!is.null(version)) stop("Select source = 'oss' to pin a KEGG release.", call. = FALSE)
    read_kegg_upstream(org, category, data_dir)
  } else {
    read_gene_sets("kegg", file.path(category, org), data_dir, download.method,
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

