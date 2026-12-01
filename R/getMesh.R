#' Get MeSH geneset and geneset_name
#' MeSH is the annotation used for MEDLINE/PubMed articles and is manually curated by NLM (U.S. National Library of Medicine).
#' Geneset is a data.frame of 2 columns with term id and gene id;
#' Geneset_name is a data.frame of 2 columns with term id and term description
#'
#' @param org Organism mesh_name from `mesh_org`.
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param method Method of mapping MeSH ID to gene ID. Choose one from "gendoo", "gene2pubmed" or "RBBH" (mainly for some minor species).
#' See also `mesh_metadata`.
#' @param category MeSH descriptor categories from `mesh_metadata` (refer to: https://wikipedia.org/wiki/List_of_MeSH_codes).
#' @param data_dir data saving location, default is the package data directory
#' @param version Published gene2pubmed release ID, or "latest", for eligible organisms.
#' @importFrom dplyr %>% filter pull
#'
#' @return A list including geneset and geneset name.
#' @export
#' @examples
#' \donttest{
#' x = getMesh(org = "human", method = "gendoo", category = "A", data_dir = tempdir())
#' }
getMesh <- function(org = 'human',
                    method = c('gendoo', 'gene2pubmed', 'RBBH'),
                    category = c("A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L","M", "N", "Z"),
                    download.method = NULL,
                    data_dir = NULL, version = NULL) {

  #--- args ---#
  method <-  match.arg(method); met <- method
  category <-  match.arg(category)

  org <- map_mesh_org(org)

  org_methods <- mesh_metadata %>% dplyr::filter(mesh_org %in% org) %>% dplyr::pull(method)
  if(!method %in% org_methods) stop(paste0('The organism "', org, '" only supports methods: ', paste(org_methods,collapse = ' | ')))

  org_cates <- mesh_metadata %>% dplyr::filter(mesh_org %in% org) %>%
    dplyr::filter(method %in% met) %>%
    dplyr::pull(category) %>%
    strsplit('\\|') %>% unlist()
  if(!category %in% org_cates) stop(paste0('You have chosen organism "',org,'" and method "',met,
                                           '"\nNow please choose category from:\n', paste(org_cates,collapse = ' | ')))

  stem <- paste(org, method, category, sep = "_")
  versioned_source <- "mesh_gene2pubmed"
  res <- NULL
  if (method == "gene2pubmed" && org %in% c("hsa", "mmu", "rno")) {
    cache <- data_dir
    if (is.null(cache)) cache <- tools::R_user_dir("geneset", which = "data")
    parts <- c("geneset", "geneset_name")
    paths <- stats::setNames(paste0(org, "/", category, "_", parts, ".fst"), parts)
    res <- versioned_gene_sets(versioned_source, paths, cache, download.method, version)
    if (!is.null(res) && isTRUE(getOption("geneset.annotation_message", TRUE))) {
      message("geneset MeSH gene2pubmed annotation ",
              annotation_release_id(attr(res, "annotation")))
    }
  }
  if (is.null(res)) {
    if (!is.null(version)) {
      stop("No published MeSH snapshot is available for this query.", call. = FALSE)
    }
    res <- read_gene_sets("mesh", file.path(org, stem), data_dir, download.method,
                          name_stem = file.path(org, org), legacy_stem = stem,
                          legacy_name_stem = org)
  }
  res[["geneset"]] <- dplyr::arrange(dplyr::select(res[["geneset"]], 1, 2), 1)

  #--- add org for other use ---#
  org2 <- geneset::mesh_org %>%
    dplyr::filter(mesh_org %in% org) %>%
    dplyr::pull(latin_full_name)
  add_org <- geneset::ensOrg_name %>%
    dplyr::filter(latin_full_name %in% org2) %>%
    dplyr::pull(latin_short_name)
  if(length(add_org)==0) add_org = NA

  res$organism <- add_org

  res$type <- 'mesh'

  invisible(res)
}

utils::globalVariables(c("mesh_org",'mesh_metadata',"latin_short_name"))
