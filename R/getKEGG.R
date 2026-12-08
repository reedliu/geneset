#' Get KEGG gene sets
#'
#' @param org A KEGG organism code such as `"hsa"` or a name in `kegg_org`.
#' @param category One of `"pathway"`, `"module"`, `"brite"`, `"ko"`,
#'   `"enzyme"`, `"disease"`, `"drug"` or `"network"`. Disease, drug and
#'   network are available for human.
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param data_dir data saving location, default is the package data directory
#' @param version A release ID or `"latest"`. For the KEGG REST API,
#'   `"latest"` downloads the current data immediately.
#' @param source Use the default `"oss"` for published snapshots. Set
#'   `"rest"` to query the official KEGG API manually. Use snapshots for BRITE.
#' @param annotation_dir Directory containing a local KEGG snapshot and its
#'   `manifest.json`. Supply it to read a snapshot from disk.
#' @param refresh For `source = "rest"`, set `TRUE` to download immediately.
#'   By default, a download is reused for 24 hours. After that, a failed
#'   download returns the last cached data with a warning when available.
#' @importFrom dplyr %>% filter pull
#'
#' @details KO groups genes by KEGG Orthology ID. BRITE groups genes by
#'   category in the KEGG hierarchies with KO members.
#' @return A list with `geneset` (term and gene IDs) and `geneset_name`
#'   (term IDs and names). The `annotation` attribute records the release.
#' @export
#' @examples
#' \dontrun{
#' x = getKEGG(org = "hsa",category = "pathway", data_dir = tempdir())
#' ko <- getKEGG("mmu", category = "ko")
#' brite <- getKEGG("mmu", category = "brite")
#' current <- getKEGG("human", source = "rest")
#' }
getKEGG <- function(org = 'hsa',
                    category = c('pathway','module','enzyme','disease','drug','network','brite','ko'),
                    download.method = NULL,
                    data_dir = NULL, source = "oss",
                    version = NULL, annotation_dir = NULL, refresh = FALSE) {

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
    if (category == "brite") stop("Use source = 'oss' for KEGG BRITE.", call. = FALSE)
    if (!is.null(version) && !identical(version, "latest")) {
      stop("KEGG REST only serves the current release.", call. = FALSE)
    }
    if (!is.logical(refresh) || length(refresh) != 1L || is.na(refresh)) {
      stop("'refresh' must be TRUE or FALSE.", call. = FALSE)
    }
    res <- read_kegg_rest(org, category, data_dir, refresh || identical(version, "latest"))
  } else {
    res <- read_kegg_oss(stem, category, data_dir, download.method, version)
    if (is.null(res)) {
      name_stem <- if (category %in% c("brite", "ko")) file.path(category, "terms") else stem
      res <- read_gene_sets("kegg", stem, data_dir, download.method, name_stem = name_stem,
                            version = version, versioned = TRUE,
                            allow_legacy = !category %in% c("brite", "ko") &&
                              (is.null(version) || identical(version, "latest")))
    }
  }

  if (category %in% c("brite", "ko")) {
    res$geneset_name <- res$geneset_name[res$geneset_name$id %in% res$geneset$id, , drop = FALSE]
    rownames(res$geneset_name) <- NULL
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

  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    annotation <- attr(res, "annotation")
    official_date <- annotation_date(annotation, "official_date")
    release <- if (!is.na(annotation_date(annotation, "version"))) {
      paste0(" | Version ", annotation_release_id(annotation))
    }
    message("KEGG official data ", if (is.na(official_date)) "date unknown" else official_date,
            release)
  }

  invisible(res)
}

utils::globalVariables(c("kegg_name", "kegg_org","latin_short_name"))

