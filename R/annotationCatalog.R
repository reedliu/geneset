#' Find gene-set collections by organism
#'
#' @param org Optional scientific name, common name or organism code.
#'   Matching ignores case and accepts part of a name.
#' @param source Optional database name or vector of names.
#' @param data_dir Directory for the local catalog cache.
#' @param offline Use the locally cached catalog.
#' @return A data frame with the database, organism, code, category, version and
#'   gene ID type. Older catalogs may display `"Unknown"`.
#'   The `catalog_date` attribute records the catalog date.
#' @export
#' @examples
#' \dontrun{
#' annotationCatalog("human", source = c("go", "kegg"))
#' annotationCatalog("Arboribacterium acericorticis", source = "kegg")
#' }
annotationCatalog <- function(org = NULL, source = NULL, data_dir = NULL,
                              offline = FALSE) {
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
      keep <- lapply(keys, function(key) {
        grepl(key, tolower(codes), fixed = TRUE) | grepl(key, tolower(organisms), fixed = TRUE)
      })
      codes <- codes[Reduce(`|`, keep)]
    }
    lapply(db$collections, function(collection) {
      available <- intersect(codes, unlist(collection$codes, use.names = FALSE))
      if (!length(available)) return(NULL)
      id_type <- collection$id_type
      if (is.null(id_type)) id_type <- "Unknown"
      data.frame(source = source, organism = unname(organisms[available]), code = available,
                 category = collection$category, version = collection$version, id_type = id_type)
    })
  })
  result <- do.call(rbind, unlist(rows, recursive = FALSE))
  if (is.null(result)) {
    result <- data.frame(source = character(), organism = character(), code = character(),
                         category = character(), version = character(), id_type = character())
  }
  attr(result, "catalog_date") <- catalog$date
  result
}

species_search_terms <- function(org) {
  key <- species_name_key(org)
  words <- gsub("[_ ]+", " ", key)
  unique(c(key, words))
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

published_kegg_codes <- function(org) {
  if (!is.null(getOption("geneset.annotation_url"))) return(character())
  catalog <- tryCatch(read_species_catalog(), error = function(e) NULL)
  organisms <- unlist(catalog$databases$kegg$organisms)
  key <- species_search_terms(org)
  scientific <- tolower(organisms)
  exact <- scientific %in% key
  if (any(exact)) return(names(organisms)[exact])
  if (!grepl(" ", key[1L], fixed = TRUE)) return(character())
  names(organisms)[startsWith(scientific, paste0(key[1L], " "))]
}
