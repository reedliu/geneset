test_that("Enrichr versions pin locally captured content", {
  cache <- withr::local_tempdir()
  downloads <- 0L
  local_mocked_bindings(geneset_download = function(url, destfile, ...) {
    downloads <<- downloads + 1L
    expect_match(url, "libraryName=New%20Library", fixed = TRUE)
    writeLines("term\t\tTP53,0.2\tBRCA1", destfile)
    TRUE
  })
  latest <- suppressMessages(getEnrichrdb(library = "New Library", data_dir = cache))
  versions <- annotationVersions("enrichrdb", library = "New Library", data_dir = cache)
  expect_identical(latest$geneset$gene, c("TP53", "BRCA1"))
  expect_identical(latest, suppressMessages(
    getEnrichrdb(library = "New Library", version = versions$id[[1L]], data_dir = cache)
  ))
  expect_identical(downloads, 1L)
})

test_that("native MSigDB uses the appropriate official versioned GMT", {
  cache <- withr::local_tempdir()
  local_mocked_bindings(
    read_msigdb_hallmark = function(...) NULL,
    msigdb_versions = function(...) data.frame(
      version = c("2026.2.Hs", "2026.2.Mm"), latest = TRUE,
      species = c("Human", "Mouse"), date = "2026-10"
    ),
    geneset_download = function(url, destfile, ...) {
      expect_match(url, "2026.2.Mm/mh.all.v2026.2.Mm.entrez.gmt", fixed = TRUE)
      writeLines("HALLMARK_EXAMPLE\tdescription\t123", destfile)
      TRUE
    }
  )
  result <- suppressMessages(getMsigdb("mouse", "MH", data_dir = cache))
  expect_identical(result$geneset$entrez_gene, "123")
  expect_identical(attr(result, "annotation")$version, "2026.2.Mm")
  expect_error(getMsigdb("mouse", "MH", version = "2026.2.Hs", data_dir = cache),
               "Select a Mouse MSigDB release")
})

test_that("MSigDB uses older cached data if newer files cannot be downloaded", {
  cache <- withr::local_tempdir()
  cached_version <- "2025.1.Hs"
  cached_dir <- file.path(msigdb_cache_dir(cache), cached_version)
  dir.create(cached_dir, recursive = TRUE)
  writeLines("HALLMARK_EXAMPLE\tdescription\t123",
             file.path(cached_dir, "h.all.v2025.1.Hs.entrez.gmt"))

  attempts <- 0L
  local_mocked_bindings(
    read_msigdb_hallmark = function(...) NULL,
    msigdb_versions = function(data_dir, refresh = TRUE) {
      if (refresh) {
        data.frame(version = c("2026.2.Hs", cached_version), latest = c(TRUE, FALSE),
                   species = "Human", date = c("2026-10", "2025-06"))
      }
    },
    geneset_download = function(...) {
      attempts <<- attempts + 1L
      FALSE
    }
  )

  pinned <- getMsigdb("human", "H", data_dir = cache, version = cached_version)
  expect_identical(attempts, 0L)
  expect_identical(attr(pinned, "annotation")$version, cached_version)
  expect_message(latest <- getMsigdb("human", "H", data_dir = cache), "2025.1.Hs")
  expect_identical(latest$geneset, pinned$geneset)
  expect_identical(attempts, 1L)
  expect_error(getMsigdb("human", "H", data_dir = cache, version = "2026.2.Hs"),
               "unavailable in release 2026.2.Hs")
})

test_that("the packaged species baseline retains the advertised coverage", {
  counts <- c(
    go = nrow(geneset::go_org), kegg = nrow(geneset::kegg_org),
    mesh = nrow(geneset::mesh_org), msigdb = nrow(geneset::msigdb_org),
    wiki = nrow(geneset::wiki_org), reactome = nrow(geneset::reactome_org),
    enrichr = length(unique(geneset::enrichr_metadata$organism))
  )
  expect_true(all(counts >= c(143L, 8213L, 71L, 20L, 16L, 11L, 5L)))
  ortholog_species <- setdiff(geneset::msigdb_org$latin_full_name, "Homo sapiens")
  expect_true(all(ortholog_species %in% babelgene::species()$scientific_name))
})

test_that("Hallmark uses a recently verified mirror and reports the upstream version", {
  index <- list(source = "msigdb_hallmark", date = "2026-11-01", version = "0123456789ab",
                checked_date = as.character(Sys.Date()),
                upstream = list(human_version = "2026.2.Hs", human_date = "2026-10"))
  local_mocked_bindings(
    fetch_annotation_index = function(...) index,
    read_published_gene_sets = function(...) {
      structure(list(geneset = data.frame(id = "HALLMARK_TEST", gene = "7157")),
                annotation = index)
    }
  )
  result <- read_msigdb_hallmark("H", "Homo_sapiens", NULL, tempdir(), NULL)
  expect_identical(attr(result, "annotation")$version, "2026.2.Hs")
  expect_identical(attr(result, "annotation")$snapshot, "2026-11-01-0123456789ab")
  expect_identical(result$geneset$entrez_gene, "7157")
  index$checked_date <- as.character(Sys.Date() - 31)
  expect_identical(attr(read_msigdb_hallmark("H", "Homo_sapiens", NULL, tempdir(), NULL),
                        "annotation")$version, "2026.2.Hs")
  index$checked_date <- as.character(Sys.Date() - 36)
  expect_null(read_msigdb_hallmark("H", "Homo_sapiens", NULL, tempdir(), NULL))
  expect_null(read_msigdb_hallmark("H", "Homo_sapiens", "2025.1.Hs", tempdir(), NULL))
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
  x <- getMesh("human", method = "gene2pubmed", category = "A", data_dir = tempdir())
  expect_identical(x$geneset$gene, "1")
})
