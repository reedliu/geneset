#' Get MeSH geneset and geneset_name
#' MeSH is the annotation used for MEDLINE/PubMed articles and is manually curated by NLM (U.S. National Library of Medicine).
#' Geneset is a data.frame of 2 columns with term id and gene id;
#' Geneset_name is a data.frame of 2 columns with term id and term description
#'
#' @param org Organism mesh_name from `mesh_org`.
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param method Method of mapping MeSH ID to gene ID. Choose one from "gendoo", "gene2pubmed" or "RBBH" (mainly for some minor species).
#'   For human, mouse and rat, omitting `method` selects the updated
#'   `"gene2pubmed"` series. See also `mesh_metadata`.
#' @param category MeSH descriptor categories from `mesh_metadata` (refer to: https://wikipedia.org/wiki/List_of_MeSH_codes).
#' @param data_dir Directory for downloaded annotations. Defaults to \code{tools::R_user_dir("geneset", "data")}.
#' @param version An ID from `findSets(source = "mesh_gene2pubmed", show = "versions")` for the
#'   current gene2pubmed series, or from `findSets(source = "mesh", show = "versions")` for archived
#'   mappings. Use `"latest"` to follow the default release.
#' @importFrom dplyr %>% filter pull
#'
#' @return A list including geneset and geneset name.
#' @export
#' @examples
#' \dontrun{
#' x = getMesh(org = "human", method = "gendoo", category = "A", data_dir = tempdir())
#' }
getMesh <- function(org = 'human',
                    method = c('gendoo', 'gene2pubmed', 'RBBH'),
                    category = c("A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L","M", "N", "Z"),
                    download.method = NULL,
                    data_dir = NULL, version = NULL) {

  org <- map_mesh_org(org)
  current_species <- org %in% c("hsa", "mmu", "rno")
  if (missing(method) && current_species) method <- "gene2pubmed"
  method <- match.arg(method)
  met <- method
  category <- match.arg(category)

  org_methods <- geneset::mesh_metadata %>% dplyr::filter(mesh_org %in% org) %>% dplyr::pull(method)
  if(!method %in% org_methods) stop(paste0('The organism "', org, '" only supports methods: ', paste(org_methods,collapse = ' | ')))

  org_cates <- geneset::mesh_metadata %>% dplyr::filter(mesh_org %in% org) %>%
    dplyr::filter(method %in% met) %>%
    dplyr::pull(category) %>%
    strsplit('\\|') %>% unlist()
  if(!category %in% org_cates) stop(paste0('You have chosen organism "',org,'" and method "',met,
                                           '"\nNow please choose category from:\n', paste(org_cates,collapse = ' | ')))

  stem <- paste(org, method, category, sep = "_")
  versioned_source <- "mesh_gene2pubmed"
  res <- NULL
  if (method == "gene2pubmed" && current_species) {
    parts <- c("geneset", "geneset_name")
    paths <- stats::setNames(paste0(org, "/", category, "_", parts, ".fst"), parts)
    pin <- if (!identical(version, "latest")) version
    if (!is.null(pin) && (!is.character(pin) || length(pin) != 1L || is.na(pin) ||
        !grepl("^\\d{4}-\\d{2}-\\d{2}-[0-9a-f]{12}$", pin))) {
      stop("Invalid MeSH annotation version.", call. = FALSE)
    }
    if (is.null(pin)) {
      res <- versioned_gene_sets(versioned_source, paths, data_dir, download.method, version)
    } else {
      for (base in annotation_base_urls(versioned_source)) {
        res <- read_published_gene_sets(versioned_source, paths, data_dir, download.method,
                                        pin, base)
        if (!is.null(res)) break
      }
    }
    if (!is.null(res)) upstream_annotation_message(attr(res, "annotation"))
  }
  if (is.null(res)) {
    res <- read_gene_sets("mesh", file.path(org, stem), data_dir, download.method,
                          name_stem = file.path(org, org), legacy_stem = stem,
                          legacy_name_stem = org, version = version, versioned = TRUE,
                          allow_legacy = is.null(version) || identical(version, "latest"))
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

utils::globalVariables(c("mesh_org", "latin_short_name"))
