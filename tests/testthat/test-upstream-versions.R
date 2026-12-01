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
    msigdb_versions = function() data.frame(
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
