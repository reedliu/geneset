test_that("KEGG keeps a separate offline cache for each category", {
  cache <- withr::local_tempdir()
  download <- TRUE
  local_mocked_bindings(
    check_web_size = function(...) NA_real_,
    geneset_download = function(url, destfile, ...) {
      if (!download) return(file.exists(destfile))
      category <- sub("^.*/anno/kegg/([^/]+)/.*$", "\\1", url)
      dir.create(dirname(destfile), recursive = TRUE, showWarnings = FALSE)
      fst::write.fst(data.frame(id = category), destfile)
      TRUE
    }
  )
  expect_identical(suppressMessages(getKEGG("human", "pathway", data_dir = cache))$geneset$id,
                   "pathway")
  expect_identical(suppressMessages(getKEGG("human", "module", data_dir = cache))$geneset$id,
                   "module")
  download <- FALSE
  expect_identical(suppressMessages(getKEGG("human", "pathway", data_dir = cache))$geneset$id,
                   "pathway")
  expect_identical(suppressMessages(getKEGG("human", "module", data_dir = cache))$geneset$id,
                   "module")
  expect_no_warning(expect_error(getKEGG("human", "enzyme", data_dir = cache),
                                 "Annotation file is unavailable"))
})

test_that("the KEGG source reads dated official data from the nightly checkpoint", {
  skip_if_not_installed("RSQLite")
  cache <- withr::local_tempdir()
  directory <- file.path(cache, "upstream", "kegg")
  dir.create(directory, recursive = TRUE)
  db <- RSQLite::dbConnect(RSQLite::SQLite(), file.path(directory, "kegg.sqlite"))
  RSQLite::dbExecute(db, paste("CREATE TABLE responses",
                             "(route TEXT PRIMARY KEY, version TEXT, checked TEXT, content BLOB)"))
  for (i in seq_len(2L)) {
    routes <- c("link/hsa/pathway", "list/pathway")
    versions <- c("2026-12-01/2026-12-02", "2026-12-01")
    data <- c("path:hsa00010\thsa:10327\n", "map00010\tGlycolysis\n")
    RSQLite::dbExecute(db, "INSERT INTO responses VALUES (?, ?, ?, ?)",
                      params = list(routes[[i]], versions[[i]], "2026-12-02T16:01:07+00:00",
                                    list(memCompress(data[[i]], type = "gzip"))))
  }
  RSQLite::dbDisconnect(db)
  result <- suppressMessages(getKEGG("hsa", "pathway", data_dir = cache, source = "kegg"))
  expect_identical(result$geneset$id, "hsa00010")
  expect_identical(result$geneset_name$name, "Glycolysis")
  expect_identical(attr(result, "annotation")$official_date, "2026-12-01")
  expect_identical(attr(result, "annotation")$downloaded_date, "2026-12-03")
})

test_that("Enrichr uses human when the organism is omitted", {
  visible_org <- NULL
  local_mocked_bindings(
    read_enrichr_mirror = function(org, ...) {
      visible_org <<- org
      list(geneset = data.frame(id = "example", gene = "TP53"))
    }
  )
  library <- geneset::enrichr_metadata$library[geneset::enrichr_metadata$organism == "human"][1L]
  expect_identical(getEnrichrdb(library = library)$geneset$gene, "TP53")
  expect_identical(visible_org, "human")
})
