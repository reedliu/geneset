#' List species supported by a gene-set getter
#'
#' @param getter A getter such as \code{getKEGG}, or its name as a string.
#' @param category Optional catalog category, such as \code{"ko"} for KEGG.
#' @param data_dir Directory for the local catalog cache.
#' @param offline Use the locally cached catalog.
#' @param compact Return one row per organism code and combine its categories.
#' @return A data frame of species, organism codes, categories, published versions
#'   and gene ID types. The compact view lists the categories and ID types for
#'   each species. Use the detailed view to see each category's version and ID type.
#' @keywords internal
#' @export
#' @examples
#' \dontrun{
#' supportedSpecies(getKEGG, category = "ko")
#' supportedSpecies("getGO", compact = TRUE)
#' }
supportedSpecies <- function(getter, category = NULL, data_dir = NULL, offline = FALSE,
                             compact = FALSE) {
  sources <- species_getter_sources
  if (is.function(getter)) {
    matches <- vapply(names(sources), function(name) {
      identical(getter, get(name, envir = asNamespace("geneset"), inherits = FALSE))
    }, logical(1))
    getter <- names(sources)[matches]
  }
  if (!is.character(getter) || length(getter) != 1L || !getter %in% names(sources)) {
    stop("Choose a geneset getter, such as getKEGG or 'getWiki'.", call. = FALSE)
  }
  result <- findSets(source = sources[[getter]], data_dir = data_dir, offline = offline)
  catalog_species_view(result, category, compact, paste0(getter, "()"))
}

catalog_species_view <- function(result, category, compact, label) {
  if (!is.null(category)) {
    selected <- tolower(custom_go_label(category, "category"))
    choices <- sort(unique(result$category[nzchar(result$category)]))
    keep <- tolower(result$category) == selected
    if (!any(keep)) {
      suggestions <- species_suggestions(selected, choices)
      hint <- if (length(suggestions)) {
        paste0(" Did you mean ", paste(sQuote(suggestions, q = FALSE), collapse = ", "), "?")
      }
      available <- if (length(choices)) paste0(" Available categories: ", paste(choices, collapse = ", "), ".")
      stop(label, " has no catalog category '", category, "'.", hint, available, call. = FALSE)
    }
    result <- result[keep, , drop = FALSE]
  }
  result <- result[order(result$organism, result$code, result$category), , drop = FALSE]
  if (compact) {
    catalog_date <- attr(result, "catalog_date")
    collapse <- function(x) paste(unique(x[nzchar(x)]), collapse = ", ")
    first <- !duplicated(result[c("organism", "code")])
    group <- cumsum(first)
    categories <- vapply(split(result$category, group), collapse, character(1), USE.NAMES = FALSE)
    id_types <- vapply(split(result$id_type, group), collapse, character(1), USE.NAMES = FALSE)
    result <- result[first, c("organism", "code"), drop = FALSE]
    result$category <- categories
    result$id_type <- id_types
    result <- result[order(result$organism, result$code, method = "radix"), , drop = FALSE]
    attr(result, "catalog_date") <- catalog_date
  }
  rownames(result) <- NULL
  result
}

species_aliases <- local({
  aliases <- NULL
  function() {
    if (is.null(aliases)) {
      file <- system.file("extdata", "species-aliases.json", package = "geneset")
      aliases <<- unlist(jsonlite::fromJSON(file), use.names = TRUE)
    }
    aliases
  }
})

species_words <- function(org) {
  tolower(trimws(gsub("[_[:space:]]+", " ", org)))
}

species_name_key <- function(org) {
  key <- species_words(org)
  aliases <- species_aliases()
  hit <- key %in% names(aliases)
  key[hit] <- unname(aliases[key[hit]])
  key
}

species_suggestions <- function(org, choices) {
  if (length(org) != 1L || is.na(org) || !nzchar(trimws(org))) return(character())
  key <- species_words(org)
  choices <- choices[!is.na(choices) & nzchar(choices)]
  if (!length(choices)) return(character())
  candidates <- species_words(choices)
  keep <- !duplicated(candidates)
  prefix <- keep & startsWith(candidates, paste0(key, " "))
  if (any(prefix)) return(utils::head(choices[prefix], 3L))

  distance <- as.vector(utils::adist(key, candidates[keep], costs = c(1, 1, 1)))
  if (nchar(key) > 1L) {
    i <- seq_len(nchar(key) - 1L)
    swaps <- paste0(substring(key, 1L, i - 1L), substring(key, i + 1L, i + 1L),
                    substring(key, i, i), substring(key, i + 2L))
    distance[candidates[keep] %in% swaps] <- 1L
  }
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
      species_error(org, "getKEGG", kegg_species_choices(data_dir))
    }
  }
  kegg_version_error(error, org, category, data_dir)
}

species_error <- function(org, getter, choices) {
  source <- species_getter_sources[[getter]]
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
       "\nRun geneset::findSets(source = \"", source, "\")", call. = FALSE)
}

species_getter_sources <- list(
  getGO = "go", getKEGG = "kegg", getWiki = "wikipathway", getReactome = "reactome",
  getMesh = "mesh", getMsigdb = "msigdb", getEnrichrdb = "enrichrdb",
  getComplexPortal = "complexportal", getInterPro = "interpro", getBgee = "bgee", getHPA = "hpa", getRhea = "rhea",
  getSTRING = "string", getDO = "do", getDisGeNET = "disgenet", getNCG = "ncg",
  getCOVID19 = "covid19_clinical", getHPO = "hpo", getOrphadata = "orphadata",
  getReferenceSet = c("interpro", "bgee", "hpa", "rhea", "string"),
  getHgDisease = c("do", "disgenet", "ncg", "covid19_clinical", "hpo", "orphadata")
)
