test_that("Enrichr gets a named library and its versions from the OSS mirror", {
  cache <- withr::local_tempdir()
  file <- tempfile(fileext = ".fst")
  fst::write.fst(data.frame(id = "term", gene = "TP53"), file)
  path <- enrichr_mirror_path("human", "New Library")
  index <- list(schema_version = 1L, source = "enrichrdb",
                date = "2026-12-03", version = "0123456789ab",
                files = setNames(list(annotation_sha256(file)), path))
  online <- TRUE
  local_mocked_bindings(
    fetch_annotation_index = function(url, source) if (online) index,
    geneset_download = function(url, destfile, ...) {
      expect_true(online)
      expect_true(endsWith(url, path))
      file.copy(file, destfile)
    }
  )
  latest <- suppressMessages(getEnrichrdb(library = "New Library", data_dir = cache))
  expect_identical(latest$geneset$gene, "TP53")
  online <- FALSE
  versions <- annotationVersions("enrichrdb", library = "New Library", data_dir = cache,
                                 offline = TRUE)
  expect_identical(versions$id, "2026-12-03-0123456789ab")
  expect_message(pinned <- getEnrichrdb(library = "New Library", version = versions$id,
                                         data_dir = cache), "Using local cache")
  expect_identical(pinned$geneset, latest$geneset)
  expect_true(attr(pinned, "annotation")$cache_fallback)
})

test_that("MSigDB keeps official release pins when files come from OSS", {
  cache <- withr::local_tempdir()
  file <- tempfile(fileext = ".fst")
  fst::write.fst(data.frame(id = "HALLMARK_EXAMPLE", gene = "123"), file)
  path <- "2026_2_Mm/mh-all_geneset.fst"
  index <- list(schema_version = 1L, source = "msigdb",
                date = "2026-12-03", version = "0123456789ab",
                upstream = list(mouse_version = "2026.2.Mm", mouse_date = "2026-10"),
                files = setNames(list(annotation_sha256(file)), path))
  local_mocked_bindings(
    fetch_annotation_index = function(url, source) if (source == "msigdb") index,
    geneset_download = function(url, destfile, ...) {
      expect_true(endsWith(url, path))
      file.copy(file, destfile)
    }
  )
  result <- suppressMessages(getMsigdb("mouse", "MH", data_dir = cache))
  expect_identical(result$geneset$entrez_gene, "123")
  expect_identical(attr(result, "annotation")$version, "2026.2.Mm")
  expect_identical(annotationVersions("msigdb", data_dir = cache)$id, "2026.2.Mm")
  expect_identical(findSets(source = "msigdb", data_dir = cache, show = "versions")$id,
                   "2026.2.Mm")
  pinned <- suppressMessages(getMsigdb("mouse", "MH", version = "2026.2.Mm", data_dir = cache))
  expect_identical(pinned, result)
  expect_error(getMsigdb("mouse", "MH", version = "2026.2.Hs", data_dir = cache),
               "Select an MSigDB Mm release")
})

test_that("MSigDB keeps versioned files cached by earlier clients", {
  cache <- withr::local_tempdir()
  cached_version <- "2025.1.Hs"
  cached_dir <- file.path(msigdb_cache_dir(cache), cached_version)
  dir.create(cached_dir, recursive = TRUE)
  writeLines("HALLMARK_EXAMPLE\tdescription\t123",
             file.path(cached_dir, "h.all.v2025.1.Hs.entrez.gmt"))
  local_mocked_bindings(
    fetch_annotation_index = function(...) NULL,
    geneset_download = function(...) stop("Expected a cached collection")
  )
  pinned <- suppressMessages(getMsigdb("human", "H", data_dir = cache, version = cached_version))
  expect_identical(attr(pinned, "annotation")$version, cached_version)
  expect_message(latest <- getMsigdb("human", "H", data_dir = cache), "2025.1.Hs")
  expect_identical(latest$geneset, pinned$geneset)
  expect_error(getMsigdb("human", "H", data_dir = cache, version = "2026.2.Hs"),
               "no published OSS snapshot")
})

test_that("the packaged species baseline retains the advertised coverage", {
  counts <- c(
    go = nrow(geneset::go_org), kegg = nrow(geneset::kegg_org),
    mesh = nrow(geneset::mesh_org), msigdb = nrow(geneset::msigdb_org),
    wiki = nrow(geneset::wiki_org), reactome = nrow(geneset::reactome_org),
    enrichr = length(unique(geneset::enrichr_metadata$organism))
  )
  expect_true(all(counts >= c(143L, 8213L, 71L, 20L, 16L, 11L, 5L)))
})

test_that("Enrichr loads and lists private monthly GMT snapshots without upstream access", {
  cache <- withr::local_tempdir()
  library <- "Example library"
  folder <- enrichr_cache_dir("human", library, cache)
  dir.create(folder, recursive = TRUE)
  original <- file.path(folder, "input")
  writeLines("term\t\tTP53,0.2\tBRCA1", original)
  release <- paste0("2026-12-03-", substr(annotation_sha256(original), 1L, 12L))
  file.rename(original, file.path(folder, paste0(release, ".gmt")))
  catalog <- data.frame(library = library, term_number = 1L, gene_coverage = 2L,
                        genes_per_term = 2L, organism = "human")
  jsonlite::write_json(catalog, file.path(cache, "upstream", "enrichrdb", "catalog.json"))
  local_mocked_bindings(fetch_annotation_index = function(...) NULL,
                        geneset_download = function(...) stop("Expected a cached collection"))
  result <- suppressMessages(getEnrichrdb(library = library, version = release, data_dir = cache))
  expect_identical(result$geneset$gene, c("TP53", "BRCA1"))
  expect_identical(enrichrLibraries(data_dir = cache, refresh = FALSE)$library, library)
  expect_identical(findSets(source = "Enrichr", data_dir = cache, offline = TRUE,
                                     show = "libraries", search = library)$library, library)
  expect_identical(annotationVersions("enrichrdb", library = library, data_dir = cache,
                                      offline = TRUE)$id, release)
})

test_that("Hallmark respects monthly mirrors, upstream pins and verified offline caches", {
  cache <- withr::local_tempdir()
  file <- tempfile(fileext = ".fst")
  fst::write.fst(data.frame(id = "HALLMARK_TEST", gene = "7157"), file)
  index <- list(schema_version = 1L, source = "msigdb_hallmark",
                date = "2026-11-01", version = "0123456789ab",
                checked_date = "2026-11-12",
                upstream = list(human_version = "2026.2.Hs", human_date = "2026-10"),
                files = list(Homo_sapiens_geneset.fst = annotation_sha256(file)))
  current <- index
  local_mocked_bindings(
    fetch_annotation_index = function(...) current,
    geneset_download = function(url, destfile, ...) file.copy(file, destfile)
  )
  result <- read_msigdb_hallmark("H", "Homo_sapiens", NULL, cache, NULL)
  expect_identical(attr(result, "annotation")$version, "2026.2.Hs")
  expect_identical(attr(result, "annotation")$snapshot, "2026-11-01-0123456789ab")
  expect_identical(result$geneset$entrez_gene, "7157")
  expect_null(read_msigdb_hallmark("H", "Homo_sapiens", "2025.1.Hs", cache, NULL))
  current <- NULL
  cached <- read_msigdb_hallmark("H", "Homo_sapiens", "2026.2.Hs", cache, NULL)
  expect_identical(cached$geneset, result$geneset)
  expect_true(attr(cached, "annotation")$cache_fallback)
})

test_that("pathway getters accept new species from the published inventory", {
  local_mocked_bindings(
    fetch_annotation_index = function(url, source) {
      filename <- if (source == "wikipathway") "Zea_mays" else "Canis_familiaris"
      list(files = stats::setNames(list("fixture"), paste0(filename, "_geneset.fst")))
    },
    read_gene_sets = function(source, stem, ...) list(geneset = data.frame(id = stem))
  )
  expect_identical(getWiki("Zea mays")$geneset$id, "Zea_mays")
  expect_identical(getReactome("Canis familiaris")$geneset$id, "Canis_familiaris")
})

test_that("updated MeSH results use the published gene2pubmed files", {
  withr::local_options(geneset.annotation_message = FALSE)
  local_mocked_bindings(
    versioned_gene_sets = function(source, paths, data_dir, method, version) {
      expect_identical(source, "mesh_gene2pubmed")
      expect_identical(paths, c(geneset = "hsa/A_geneset.fst",
                               geneset_name = "hsa/A_geneset_name.fst"))
      structure(list(geneset = data.frame(id = "D007368", gene = "1"),
                     geneset_name = data.frame(id = "D007368", name = "Example")),
                annotation = list(date = "2026-12-01", version = "abcdef123456"))
    }
  )
  x <- geneset::getMesh("human", category = "A", data_dir = tempdir())
  expect_identical(x$geneset$gene, "1")
  expect_identical(x, geneset::getMesh("human", method = "gene2pubmed", category = "A",
                                       data_dir = tempdir()))
})
