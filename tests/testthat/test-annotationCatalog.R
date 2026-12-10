test_that("species searches use scientific names, codes and common names", {
  cache <- withr::local_tempdir()
  dir.create(file.path(cache, "catalog"))
  kegg <- list(
    label = "KEGG",
    organisms = list(hsa = "Homo sapiens", phu = "Pediculus humanus", aacr = "Arboribacterium acericorticis"),
    collections = list(list(category = "ko", version = "2026-12-09-e1a6a810df70",
                            codes = c("hsa", "phu", "aacr")))
  )
  index <- list(date = "2026-12-10", aliases = list(human = "homo sapiens"), databases = list(kegg = kegg))
  jsonlite::write_json(index, file.path(cache, "catalog", "species.json"), auto_unbox = TRUE)
  query <- function(...) annotationCatalog(..., data_dir = cache, offline = TRUE)

  expect_identical(query("human", "KEGG")$code, "hsa")
  expect_identical(query("hsapiens", "KEGG"), query("human", "KEGG"))
  expect_identical(query("aacr")$code, query("Arboribacterium acericorticis")$code)
  expect_identical(attr(query("aacr"), "catalog_date"), "2026-12-10")
  expect_equal(nrow(query("absent organism")), 0)
  supported <- supportedSpecies(getKEGG, category = "ko", data_dir = cache, offline = TRUE)
  expect_setequal(supported$code, c("hsa", "phu", "aacr"))
  expect_identical(supported, supportedSpecies("getKEGG", "KO", cache, offline = TRUE))
  local_mocked_bindings(read_species_catalog = function(...) index)
  expect_identical(map_kegg_org("Arboribacterium acericorticis"), "aacr")
  expect_identical(map_go_org("HSapiens"), "human")
  expect_identical(map_go_org("anolis carolinensis"), "lizard")
  expect_error(getGO("anolis"), "Did you mean 'Anolis carolinensis' \\(lizard\\)")
  expect_error(getGO("anolis"), 'Run geneset::supportedSpecies("getGO")', fixed = TRUE)
  expect_error(getGO("home sapiens"), "Did you mean 'Homo sapiens' \\(human\\)")
  expect_error(getGO("humn"), "Did you mean 'human'")
  expect_error(getKEGG("Arboribacterium acericortics", "ko"), "Arboribacterium acericorticis")
  expect_error(getEnrichrdb("zebrafsh"), "Did you mean 'zebrafish'")
  expect_length(species_suggestions("completely unrelated", "human"), 0L)
})
