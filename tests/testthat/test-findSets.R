test_that("species searches use scientific names, codes and common names", {
  cache <- withr::local_tempdir()
  dir.create(file.path(cache, "catalog"))
  kegg <- list(
    label = "KEGG",
    organisms = list(hsa = "Homo sapiens", phu = "Pediculus humanus", hsaa = "Haloarcula salina", aacr = "Arboribacterium acericorticis"),
    collections = list(list(category = "ko", version = "2026-12-09-e1a6a810df70",
                            codes = c("hsa", "phu", "hsaa", "aacr")))
  )
  index <- list(date = "2026-12-10", aliases = list(human = "homo sapiens"), databases = list(kegg = kegg))
  jsonlite::write_json(index, file.path(cache, "catalog", "species.json"), auto_unbox = TRUE)
  query <- function(...) findSets(..., data_dir = cache, offline = TRUE)

  expect_identical(query("human", "KEGG")$code, "hsa")
  expect_identical(annotationCatalog("human", "KEGG", cache, offline = TRUE),
                   query("human", "KEGG"))
  expect_identical(query("hsapiens", "KEGG"), query("human", "KEGG"))
  expect_identical(query("aacr")$code, query("Arboribacterium acericorticis")$code)
  expect_identical(attr(query("aacr"), "catalog_date"), "2026-12-10")
  expect_equal(nrow(query("absent organism")), 0)
  expect_identical(query("HSA")$code, "hsa")
  expect_identical(query("hsa")$id_type, "Unknown")
  supported <- supportedSpecies(getKEGG, category = "ko", data_dir = cache, offline = TRUE)
  expect_setequal(supported$code, c("hsa", "phu", "hsaa", "aacr"))
  expect_identical(supported, supportedSpecies("getKEGG", "KO", cache, offline = TRUE))
  local_mocked_bindings(read_species_catalog = function(...) index)
  expect_identical(map_kegg_org("Arboribacterium acericorticis"), "aacr")
  expect_identical(map_go_org("HSapiens"), "human")
  expect_identical(map_go_org("anolis carolinensis"), "lizard")
  expect_error(getGO("anolis"), "Did you mean 'Anolis carolinensis' \\(lizard\\)")
  expect_error(getGO("anolis"), 'Run geneset::findSets(source = "go")', fixed = TRUE)
  expect_error(getGO("home sapiens"), "Did you mean 'Homo sapiens' \\(human\\)")
  expect_error(getGO("humn"), "Did you mean 'human'")
  expect_error(getKEGG("Arboribacterium acericortics", "ko"), "Arboribacterium acericorticis")
  expect_error(getEnrichrdb("zebrafsh"), "Did you mean 'zebrafish'")
  expect_length(species_suggestions("completely unrelated", "human"), 0L)
})


test_that("supportedSpecies combines categories and reports misspellings", {
  index <- list(
    date = "2026-12-10",
    databases = list(go = list(
      label = "GO", organisms = list(human = "Homo sapiens", lizard = "Anolis carolinensis"),
      collections = list(
        list(category = "bp", version = "one", codes = "human", id_type = "SYMBOL"),
        list(category = "bp", version = "one", codes = "lizard", id_type = "Mixed"),
        list(category = "mf", version = "two", codes = "human", id_type = "SYMBOL")
      )
    ))
  )
  local_mocked_bindings(read_species_catalog = function(...) index)

  expect_identical(findSets("HSapiens")$id_type, c("SYMBOL", "SYMBOL"))
  expect_identical(supportedSpecies("getGO")$version, c("one", "one", "two"))
  compact <- supportedSpecies("getGO", compact = TRUE)
  expect_identical(findSets(source = "go", compact = TRUE), compact)
  expect_identical(findSets(source = "go", category = "BP", compact = TRUE),
                   supportedSpecies("getGO", "bp", compact = TRUE))
  expect_error(findSets(source = "go", category = "bpp"), "Did you mean 'bp'?", fixed = TRUE)
  expect_identical(compact$code, c("lizard", "human"))
  expect_identical(compact$category, c("bp", "bp, mf"))
  expect_identical(compact$id_type, c("Mixed", "SYMBOL"))
  expect_identical(attr(compact, "catalog_date"), index$date)
  expect_identical(supportedSpecies("getGO", "BP", compact = TRUE)$category, rep("bp", 2))
  expect_error(supportedSpecies("getGO", "bpp"), "Did you mean 'bp'?", fixed = TRUE)
})

test_that("GO ID types follow the data release", {
  version <- "2026-12-01-020e672d9b2c"
  expect_identical(annotation_id_type("go", "human", version), "SYMBOL")
  expect_identical(annotation_id_type("go", "lizard", version), "Mixed")
  expect_identical(annotation_id_type("go", "lizard", "older"), "Unknown")
  expect_identical(annotation_id_type("go", "lizard", upstream = list(
    gene_id_types = list(lizard = "Mixed")
  )), "Mixed")
  expect_identical(annotation_id_type("kegg", "hsa"), "NCBI Gene")
  expect_identical(annotation_id_type("kegg", "eco"), "KEGG Gene")
})

test_that("species aliases and underscore names resolve across getters", {
  for (org in c("Mus_musculus", "Mus musculus", "house mouse", "mmusculus", "mmu")) {
    expect_identical(map_go_org(org), "mouse")
    expect_identical(map_kegg_org(org), "mmu")
    expect_identical(map_wiki_org(org), "Mus_musculus")
    expect_identical(map_reactome_org(org), "Mus_musculus")
    expect_identical(map_msigdb_org(org), "Mus_musculus")
    expect_identical(map_mesh_org(org), "mmu")
  }
  expect_identical(map_go_org("Homo_sapiens"), "human")
  expect_identical(map_kegg_org("Homo_sapiens"), "hsa")
  expect_identical(map_go_org("fruit_fly"), "fruit_fly")
  expect_identical(map_go_org("e_coli"), "e_coli")
  expect_identical(map_enrichrdb_org("Drosophila_melanogaster"), "fly")
  expect_identical(map_enrichrdb_org("ce"), "worm")
})

test_that("KEGG checks a plausible misspelling while accepting known and custom codes", {
  organisms <- list(hsa = "Homo sapiens", aacr = "Arboribacterium acericorticis")
  local_mocked_bindings(
    read_species_catalog = function(...) list(databases = list(kegg = list(organisms = organisms))),
    read_kegg_oss = function(...) stop("Download should not run for a misspelling")
  )

  expect_error(getKEGG("humna"), "Did you mean 'human' (hsa)?", fixed = TRUE)
  expect_identical(map_kegg_org("aacr"), "aacr")
  expect_identical(map_kegg_org("humna", check_catalog = FALSE), "humna")
  withr::local_options(geneset.annotation_url = "https://example.invalid")
  expect_identical(map_kegg_org("humna"), "humna")
})
