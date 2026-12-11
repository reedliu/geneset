#' Get KEGG gene sets
#'
#' @param org A KEGG organism code such as `"hsa"` or a name in `kegg_org`.
#' @param category One of `"pathway"`, `"module"`, `"brite"`, `"ko"`,
#'   `"enzyme"`, `"disease"`, `"drug"` or `"network"`. Disease, drug and
#'   network are available for human.
#' @param download.method "auto" (as default if NULL), "wininet" (for windows)
#' @param data_dir Directory for downloaded annotations. Defaults to \code{tools::R_user_dir("geneset", "data")}.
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
#'   Pass a published version back to `version` to select that release.
#'   Use \code{findSets(org, "kegg", show = "versions", category = category)}
#'   to find releases for the requested collection.
#'   Releases without term names use a separate fixed archive.
#'   Their `annotation$name_version` records that archive. A term ID is
#'   used as the label when the archive has no name for that term.
#'   For a direct API query, the version identifies the returned tables.
#'   Save the result with `saveRDS()` to reuse those tables later.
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
  org <- map_kegg_org(org, data_dir, check_catalog = source == "oss" &&
                       is.null(annotation_dir) && (is.null(version) || identical(version, "latest")))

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
    res <- tryCatch(read_kegg_oss(stem, category, data_dir, download.method, version),
                    error = function(e) kegg_version_error(e, org, category, data_dir))
    if (is.null(res)) {
      name_stem <- if (category %in% c("brite", "ko")) file.path(category, "terms") else stem
      res <- tryCatch(
        read_gene_sets("kegg", stem, data_dir, download.method, name_stem = name_stem,
                       version = version, versioned = TRUE,
                       allow_legacy = !category %in% c("brite", "ko") &&
                         (is.null(version) || identical(version, "latest"))),
        error = function(e) kegg_species_error(e, org, category, data_dir)
      )
    }
  }

  res$geneset_name <- res$geneset_name[res$geneset_name$id %in% res$geneset$id, , drop = FALSE]
  rownames(res$geneset_name) <- NULL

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

  annotation <- attr(res, "annotation")
  annotation$organism <- res$organism
  annotation$organism_code <- org
  annotation$id_type <- annotation_id_type("kegg", org)
  attr(res, "annotation") <- annotation
  if (is.na(annotation_date(annotation, "version"))) {
    content <- digest::digest(res[c("geneset", "geneset_name")], algo = "sha256",
                              serializeVersion = 2)
    release <- paste0("sha256-", substr(content, 1L, 12L))
    annotation$content_id <- release
    attr(res, "annotation") <- annotation
  } else {
    release <- annotation_release_id(annotation)
  }
  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    official_date <- annotation_date(annotation, "official_date")
    message("geneset KEGG ", category, " for ", org,
            " (", if (is.na(official_date)) "date unknown" else official_date, ")",
            " | Version ", release, annotation_cache_note(annotation))
  }

  invisible(res)
}

utils::globalVariables(c("kegg_name", "kegg_org","latin_short_name"))

