#' Get GO geneset and geneset_name
#' Geneset is a data.frame of 2 columns with term id and gene id;
#' Geneset_name is a data.frame of 2 columns with term id and term description
#'
#' @param org Organism name from `go_org`.
#' @param ont One of "bp","cc" or "mf" ontology.
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param data_dir data saving location, default is the package data directory
#' @param version An annotation release ID from \code{annotationCatalog(show = "versions")},
#'   or \code{"latest"}. A missing value uses the configured version, if
#'   set, or the latest release.
#' @param annotation_dir Optional directory containing a local
#'   prebuilt GO bundle. The bundle supplies the organism name when
#'   \code{org} is omitted.
#' @importFrom dplyr %>% filter pull
#'
#' @return A list including geneset and geneset name. The `annotation`
#'   attribute includes the gene ID type for a published collection.
#'   `"Mixed"` indicates a collection built with more than one kind of identifier.
#' @export
#' @examples
#' \dontrun{
#' x = getGO(org = "human",ont = "mf", data_dir = tempdir())
#' }
getGO <- function(org = "human",
                  ont = c("bp","cc","mf"),
                  download.method = NULL,
                  data_dir = NULL, version = NULL, annotation_dir = NULL) {

  #--- args ---#
  ont <- match.arg(ont)
  if (!is.null(annotation_dir)) {
    custom_org <- if (missing(org)) NULL else org
    return(invisible(read_custom_go_bundle(annotation_dir, ont, custom_org, version)))
  }
  # ont <- tolower(ont)
  # if(! ont%in% c('bp','cc','mf'))
  #   stop('Please choose "ont" from "bp", "cc" or "mf".')
  org <- map_go_org(org)

  core <- org %in% c("human", "mouse", "rat")
  res <- read_gene_sets("go", file.path(ont, paste0(org, "_", ont)), data_dir, download.method,
                        legacy_stem = paste0(org, "_", ont), version = version,
                        allow_legacy = !core && is.null(version))
  if (is.null(attr(res, "annotation")$id_type)) {
    attr(res, "annotation")$id_type <- "Unknown"
  }

  #--- add org for other use ---#
  org2 <- geneset::go_org %>%
    dplyr::filter(common_name %in% org) %>%
    dplyr::pull(latin_full_name)
  add_org <- geneset::ensOrg_name %>%
    dplyr::filter(latin_full_name %in% org2) %>%
    dplyr::pull(latin_short_name)
  if(length(add_org)==0){
    add_org = org
  }

  res$organism <- add_org

  res$type <- ont

  invisible(res)
}


utils::globalVariables(c("common_name", "go_org", "latin_full_name","latin_short_name"))

