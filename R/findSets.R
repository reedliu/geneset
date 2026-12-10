#' Find gene-set collections, versions and Enrichr libraries
#'
#' @param org Scientific name, common name or organism code. Omit for all
#'   species in the collection view. Enrichr and KEGG version queries default
#'   to human when an organism is needed.
#' @param source Database name. The collection view accepts a vector of names.
#'   Version queries use one source (GO by default). The library view uses
#'   Enrichr.
#' @param data_dir Directory for the local catalog cache.
#' @param offline Use locally available metadata.
#' @param show Choose \code{"collections"}, \code{"versions"} or \code{"libraries"}.
#' @param category Filter collections by category. For version queries, use
#'   this argument with KEGG.
#' @param compact In the collection view, combine categories and ID types
#'   into one row per organism and code.
#' @param library Library name for an Enrichr version query.
#' @param search Case-insensitive regular expression for filtering Enrichr
#'   library names when \code{show = "libraries"}.
#' @return A data frame. The collection view includes the database, organism,
#'   code, category, version and gene ID type. In the version view, pass an
#'   \code{id} to the getter's \code{version} argument. In the library view,
#'   pass a \code{library} name to \code{getEnrichrdb()}.
#' @export
#' @examples
#' \dontrun{
#' findSets("human", source = c("go", "kegg"))
#' findSets(source = "go", compact = TRUE)
#' findSets("human", source = "kegg", show = "versions", category = "ko")
#' findSets("human", show = "libraries", search = "ChEA")
#' }
findSets <- function(org = NULL, source = NULL, data_dir = NULL,
                     offline = FALSE,
                     show = c("collections", "versions", "libraries"),
                     category = NULL, compact = FALSE, library = NULL,
                     search = NULL) {
  show <- match.arg(show)
  if (show != "collections") {
    if (is.null(org)) org <- "human"
    if (show == "versions") {
      if (is.null(source)) source <- "go"
      source <- tolower(trimws(custom_go_label(source, "source")))
      return(annotationVersions(source, org = org, library = library, data_dir = data_dir,
                                offline = offline, category = category))
    }
    if (!is.null(source) &&
        !tolower(trimws(custom_go_label(source, "source"))) %in% c("enrichr", "enrichrdb")) {
      stop("Use source = 'enrichrdb' to search Enrichr libraries.", call. = FALSE)
    }
    return(enrichrLibraries(org, data_dir = data_dir, refresh = !offline, search = search))
  }
  catalog <- read_species_catalog(data_dir, offline)
  databases <- catalog$databases
  if (!is.null(source)) {
    source <- tolower(trimws(source))
    labels <- vapply(databases, function(db) tolower(db$label), "")
    by_label <- match(source, labels)
    source[!is.na(by_label)] <- names(databases)[by_label[!is.na(by_label)]]
    unavailable <- setdiff(source, names(databases))
    if (length(unavailable)) stop("Unknown database: ", paste(unavailable, collapse = ", "), call. = FALSE)
    databases <- databases[unique(source)]
  }

  keys <- if (is.null(org)) NULL else species_search_terms(custom_go_label(org, "org"))
  rows <- lapply(names(databases), function(source) {
    db <- databases[[source]]
    organisms <- unlist(db$organisms)
    codes <- names(organisms)
    if (length(keys)) {
      exact <- tolower(codes) == tolower(trimws(org))
      if (any(exact)) {
        codes <- codes[exact]
      } else {
        keep <- lapply(keys, function(key) {
          grepl(key, tolower(codes), fixed = TRUE) | grepl(key, tolower(organisms), fixed = TRUE)
        })
        codes <- codes[Reduce(`|`, keep)]
      }
    }
    lapply(db$collections, function(collection) {
      available <- intersect(codes, unlist(collection$codes, use.names = FALSE))
      if (!length(available)) return(NULL)
      version <- collection$version
      if (is.null(version)) version <- NA_character_
      id_type <- collection$id_type
      if (is.null(id_type)) id_type <- "Unknown"
      data.frame(source = source, organism = unname(organisms[available]), code = available,
                 category = collection$category, version = version, id_type = id_type)
    })
  })
  result <- do.call(rbind, unlist(rows, recursive = FALSE))
  if (is.null(result)) {
    result <- data.frame(source = character(), organism = character(), code = character(),
                         category = character(), version = character(), id_type = character())
  }
  attr(result, "catalog_date") <- catalog$date
  if (!is.null(category) || compact) {
    result <- catalog_species_view(result, category, compact, "findSets()")
  }
  result
}

#' @rdname findSets
#' @export
annotationCatalog <- findSets

species_search_terms <- function(org) {
  key <- species_name_key(org)
  if (key != species_words(org)) return(key)
  unique(c(key, tolower(trimws(org))))
}

read_species_catalog <- function(data_dir = NULL, offline = FALSE) {
  if (is.null(data_dir)) data_dir <- tools::R_user_dir("geneset", which = "data")
  cache <- file.path(data_dir, "catalog", "species.json")
  read_catalog <- function(input) {
    catalog <- tryCatch(jsonlite::fromJSON(input, simplifyVector = FALSE), error = function(e) NULL)
    if (!is.null(catalog$date) && length(catalog$databases)) catalog
  }
  if (!offline && (!file.exists(cache) ||
      as.numeric(difftime(Sys.time(), file.mtime(cache), units = "secs")) > 300)) {
    url <- "https://reedliu.github.io/geneset/species.json"
    json <- tryCatch(RCurl::getURL(url, followlocation = TRUE, failonerror = TRUE,
                                  encoding = "", connecttimeout = 5L, timeout = 15L),
                     error = function(e) NULL)
    if (!is.null(json) && !is.null(catalog <- read_catalog(json))) {
      make_dir(dirname(cache))
      staged <- tempfile(tmpdir = dirname(cache))
      on.exit(unlink(staged), add = TRUE)
      writeLines(json, staged, useBytes = TRUE)
      suppressWarnings(file.rename(staged, cache))
      return(catalog)
    }
  }
  if (file.exists(cache)) {
    catalog <- read_catalog(cache)
    if (!is.null(catalog)) return(catalog)
  }
  stop("The species catalog is unavailable. Open the online species page or try again.",
       call. = FALSE)
}

published_kegg_codes <- function(org, data_dir = NULL) {
  if (!is.null(getOption("geneset.annotation_url"))) return(character())
  catalog <- tryCatch(read_species_catalog(data_dir), error = function(e) NULL)
  organisms <- unlist(catalog$databases$kegg$organisms)
  key <- species_search_terms(org)
  scientific <- tolower(organisms)
  exact <- scientific %in% key
  if (any(exact)) return(names(organisms)[exact])
  if (!grepl(" ", key[1L], fixed = TRUE)) return(character())
  names(organisms)[startsWith(scientific, paste0(key[1L], " "))]
}
