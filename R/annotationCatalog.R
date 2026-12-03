#' Discover annotation coverage by organism
#'
#' @param org Optional organism name, code or scientific name.
#' @param source Optional vector of database names.
#' @param data_dir Cache location.
#' @param offline Use cached published inventories and the bundled metadata.
#' @return A data frame with the source, organism, subset, identifier type,
#'   access route, release ID and last successful check. Bundled rows describe
#'   catalogued coverage. The `snapshot` route lists verified manifest entries.
#' @export
annotationCatalog <- function(org = NULL, source = NULL, data_dir = NULL, offline = FALSE) {
  published <- c(managed_annotations, "mesh_gene2pubmed", "msigdb_hallmark", "progeny")
  available <- unique(c(published, "kegg", "mesh", "msigdb", "enrichrdb", "disease_legacy",
                          "collectri", "brain_markers"))
  if (is.null(source)) source <- available
  source[source %in% "panglaodb"] <- "brain_markers"
  if (!length(source) || !all(source %in% available)) {
    stop("Unknown annotation source. Choose from: ", paste(available, collapse = ", "), call. = FALSE)
  }
  if (!is.null(org) && (!is.character(org) || length(org) != 1L || is.na(org) || !nzchar(trimws(org)))) {
    stop("'org' must be one non-empty organism name.", call. = FALSE)
  }

  rows <- lapply(unique(source), function(database) {
    if (database %in% published) {
      manifest_rows <- lapply(annotation_base_urls(database), function(base) {
        index <- if (!offline) fetch_annotation_index(paste0(base, "/latest.json"), database)
        if (is.null(index)) {
          root <- annotation_cache_dir(data_dir, base)
          cached <- cached_annotation_indexes(file.path(root, "indexes"), database, recursive = TRUE)
          if (length(cached)) index <- cached[[1L]]
        }
        if (!is.null(index)) catalog_snapshot(index)
      })
      result <- do.call(rbind, manifest_rows)
      if (!is.null(result)) return(result)
      return(switch(database,
        go = catalog_rows(database, go_org$latin_full_name, NA_character_,
                          "gene symbol / locus / UniProt", "bundled inventory"),
        reactome = catalog_rows(database, reactome_org$latin_full_name, NA_character_,
                                "NCBI Gene", "bundled inventory"),
        wikipathway = catalog_rows(database, wiki_org$latin_full_name, NA_character_,
                                   "NCBI Gene", "bundled inventory"),
        progeny = catalog_rows(database, c("Homo sapiens", "Mus musculus"), NA_character_,
                               "gene symbol", "PROGENy model"),
        NULL
      ))
    }
    switch(database,
      kegg = catalog_rows(database, kegg_org$latin_full_name, kegg_org$kegg_name,
                          "KEGG gene ID", "legacy OSS / KEGG API"),
      mesh = catalog_rows(database, mesh_org$latin_full_name[match(mesh_metadata$mesh_org,
                          mesh_org$mesh_org)], mesh_metadata$method, "NCBI Gene", "legacy OSS"),
      msigdb = catalog_rows(database, msigdb_org$latin_full_name, NA_character_,
                            "NCBI Gene", "OSS / ortholog mapping"),
      enrichrdb = catalog_rows(database, c("Homo sapiens", "Drosophila melanogaster",
                              "Saccharomyces cerevisiae", "Caenorhabditis elegans", "Danio rerio"),
                              NA_character_, "library-specific", "OSS"),
      collectri = catalog_rows(database, "Homo sapiens", NA_character_, "gene symbol", "OmniPath"),
      brain_markers = catalog_rows(database, c("Homo sapiens", "Mus musculus"), NA_character_,
                                   "gene symbol", "PanglaoDB"),
      disease_legacy = catalog_rows(database, "Homo sapiens",
                                    c("do", "disgenet", "ncg_v6", "ncg_v7", "covid19"),
                                    "source-specific", "legacy OSS")
    )
  })
  result <- do.call(rbind, rows)
  if (is.null(result)) return(catalog_rows(character(), character(), character(), character(), character()))
  result <- result[!duplicated(result[c("source", "organism", "subset")]), , drop = FALSE]
  if (!is.null(org)) {
    aliases <- rbind(go_org[, c("common_name", "latin_full_name")],
                     ensOrg_name[, c("common_name", "latin_full_name")],
                     data.frame(common_name = c("hsa", "mmu", "rno", "9606", "10090", "10116"),
                                latin_full_name = rep(c("Homo sapiens", "Mus musculus", "Rattus norvegicus"), 2)))
    key <- catalog_species_key(org)
    alias_match <- which(catalog_species_key(aliases$common_name) == key)
    keys <- c(key, catalog_species_key(aliases$latin_full_name[alias_match]))
    keep <- catalog_species_key(result$organism) %in% keys
    keep <- keep | (result$source %in% c("kegg", "complexportal") &
                    catalog_species_key(result$subset) %in% key)
    result <- result[keep, , drop = FALSE]
  }
  rownames(result) <- NULL
  result
}

catalog_species_key <- function(x) tolower(gsub("[ _]+", " ", trimws(x)))

catalog_rows <- function(source, organism, subset, id_type, access,
                         version = NA_character_, checked = NA_character_) {
  if (!length(source)) {
    return(data.frame(source = character(), organism = character(), subset = character(),
                      id_type = character(), access = character(), version = character(),
                      checked_date = character()))
  }
  data.frame(source = source, organism = organism, subset = subset, id_type = id_type,
             access = access, version = version, checked_date = checked)
}

catalog_snapshot <- function(index) {
  source <- index$source
  paths <- grep("_geneset[.]fst$", names(index$files), value = TRUE)
  stem <- sub("_geneset[.]fst$", "", basename(paths))
  if (source == "progeny") {
    paths <- grep("^(human|mouse)_network[.]fst$", names(index$files), value = TRUE)
    stem <- sub("_network[.]fst$", "", paths)
  }
  subset <- NA_character_
  id_type <- "NCBI Gene"
  if (source %in% names(reference_id_type)) id_type <- reference_id_type[[source]]
  organism <- switch(source,
    go = {
      subset <- dirname(paths)
      common <- sub("_(bp|cc|mf)$", "", stem)
      id_type <- "gene symbol / locus / UniProt"
      label <- go_org$latin_full_name[match(tolower(common), tolower(go_org$common_name))]
      ifelse(is.na(label), common, label)
    },
    mesh_gene2pubmed = {
      subset <- stem
      mesh_org$latin_full_name[match(dirname(paths), mesh_org$mesh_org)]
    },
    complexportal = {
      id_type <- "UniProt"
      subset <- stem
      label <- complex_portal_taxonomy$organism[match(stem, complex_portal_taxonomy$taxon)]
      ifelse(is.na(label), stem, label)
    },
    hpo = "Homo sapiens",
    orphadata = "Homo sapiens",
    do = "Homo sapiens",
    ncg_v6 = "Homo sapiens",
    ncg_v7 = "Homo sapiens",
    disgenet = "Homo sapiens",
    perturbseqr = {
      id_type <- "gene symbol"
      subset <- "Ginkgo reFRAME"
      "Homo sapiens"
    },
    covid19_clinical = {
      id_type <- "gene symbol"
      "Homo sapiens"
    },
    progeny = {
      id_type <- "gene symbol"
      c(human = "Homo sapiens", mouse = "Mus musculus")[stem]
    },
    gsub("_", " ", stem, fixed = TRUE)
  )
  if (!length(organism)) return(NULL)
  if (source == "msigdb_hallmark") subset <- ifelse(stem == "Homo_sapiens", "H", "MH")
  checked <- index$checked_date
  if (is.null(checked)) checked <- NA_character_
  catalog_rows(source, organism, subset, id_type, "snapshot", annotation_release_id(index), checked)
}
