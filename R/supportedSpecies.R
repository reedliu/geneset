#' List species supported by a gene-set getter
#'
#' @param getter A getter such as \code{getKEGG}, or its name as a string.
#' @param category Optional catalog category, such as \code{"ko"} for KEGG.
#' @param data_dir Directory for the local catalog cache.
#' @param offline Use the locally cached catalog.
#' @return A data frame of species, organism codes, categories and published versions.
#' @export
#' @examples
#' \dontrun{
#' supportedSpecies(getKEGG, category = "ko")
#' supportedSpecies("getWiki")
#' }
supportedSpecies <- function(getter, category = NULL, data_dir = NULL, offline = FALSE) {
  sources <- list(
    getGO = "go", getKEGG = "kegg", getWiki = "wikipathway", getReactome = "reactome",
    getMesh = "mesh", getMsigdb = "msigdb", getEnrichrdb = "enrichrdb",
    getInterPro = "interpro", getBgee = "bgee", getHPA = "hpa", getRhea = "rhea",
    getSTRING = "string", getDO = "do", getDisGeNET = "disgenet", getNCG = "ncg",
    getCOVID19 = "covid19_clinical", getHPO = "hpo", getOrphadata = "orphadata",
    getReferenceSet = c("interpro", "bgee", "hpa", "rhea", "string"),
    getHgDisease = c("do", "disgenet", "ncg", "covid19_clinical", "hpo", "orphadata")
  )
  if (is.function(getter)) {
    matches <- vapply(names(sources), function(name) {
      identical(getter, get(name, envir = asNamespace("geneset"), inherits = FALSE))
    }, logical(1))
    getter <- names(sources)[matches]
  }
  if (!is.character(getter) || length(getter) != 1L || !getter %in% names(sources)) {
    stop("Choose a geneset getter, such as getKEGG or 'getWiki'.", call. = FALSE)
  }
  result <- annotationCatalog(source = sources[[getter]], data_dir = data_dir, offline = offline)
  if (!is.null(category)) {
    selected <- tolower(custom_go_label(category, "category"))
    result <- result[tolower(result$category) == selected, , drop = FALSE]
  }
  result <- result[order(result$organism, result$code, result$category), , drop = FALSE]
  rownames(result) <- NULL
  result
}

species_name_key <- function(org) {
  key <- tolower(trimws(org))
  aliases <- c(hsapiens = "homo sapiens", mmusculus = "mus musculus",
               rnorvegicus = "rattus norvegicus")
  hit <- key %in% names(aliases)
  key[hit] <- aliases[key[hit]]
  key
}

species_suggestions <- function(org, choices) {
  if (length(org) != 1L || is.na(org) || !nzchar(trimws(org))) return(character())
  key <- tolower(gsub("[_ ]+", " ", trimws(org)))
  choices <- choices[!is.na(choices) & nzchar(choices)]
  if (!length(choices)) return(character())
  candidates <- tolower(gsub("[_ ]+", " ", trimws(choices)))
  keep <- !duplicated(candidates)
  prefix <- keep & startsWith(candidates, paste0(key, " "))
  if (any(prefix)) return(utils::head(choices[prefix], 3L))

  distance <- as.vector(utils::adist(key, candidates[keep], costs = c(1, 1, 1)))
  limit <- max(1L, min(3L, ceiling(nchar(key) / 6L)))
  matches <- order(distance)
  matches <- matches[distance[matches] <= limit]
  utils::head(choices[keep][matches], 3L)
}

kegg_species_choices <- function(data_dir = NULL) {
  species <- geneset::kegg_org
  catalog <- tryCatch(read_species_catalog(data_dir), error = function(e) NULL)
  names <- unlist(catalog$databases$kegg$organisms, use.names = FALSE)
  c(species$common_name, species$latin_full_name, species$kegg_name, names,
    sub(" \\(.*\\)$", "", names))
}

kegg_species_error <- function(error, org, category, data_dir) {
  detail <- conditionMessage(error)
  if (grepl("^Annotation file is unavailable:|^No published or verified cached annotation", detail) &&
      !org %in% geneset::kegg_org$kegg_name && is.null(getOption("geneset.annotation_url"))) {
    catalog <- tryCatch(read_species_catalog(data_dir), error = function(e) NULL)
    if (!is.null(catalog) && !org %in% names(catalog$databases$kegg$organisms)) {
      choices <- kegg_species_choices(data_dir)
      if (length(species_suggestions(org, choices))) species_error(org, "getKEGG", choices)
    }
  }
  kegg_version_error(error, org, category, data_dir)
}

species_error <- function(org, getter, choices) {
  suggestions <- species_suggestions(org, choices)
  hint <- if (length(suggestions)) {
    labels <- sprintf("'%s'", suggestions)
    codes <- names(suggestions)
    has_code <- !is.na(codes) & nzchar(codes)
    labels[has_code] <- paste0(labels[has_code], " (", codes[has_code], ")")
    paste0(" Did you mean ", paste(labels, collapse = ", "), "?")
  } else {
    ""
  }
  stop(getter, "() could not find '", org, "'.", hint,
       "\nRun geneset::supportedSpecies(\"", getter, "\")", call. = FALSE)
}
