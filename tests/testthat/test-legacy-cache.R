test_that("KEGG keeps a separate offline cache for each category", {
  cache <- withr::local_tempdir()
  download <- TRUE
  local_mocked_bindings(
    fetch_annotation_index = function(...) NULL,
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

test_that("legacy pathway caches retain title-cased filenames", {
  cache <- withr::local_tempdir()
  directory <- file.path(cache, "anno", "wikipathway")
  dir.create(directory, recursive = TRUE)
  members <- data.frame(id = "WP466", gene = "10327")
  terms <- data.frame(id = "WP466", name = "DNA replication")
  fst::write_fst(members, file.path(directory, "Homo_sapiens_geneset.fst"))
  fst::write_fst(terms, file.path(directory, "Homo_sapiens_geneset_name.fst"))

  withr::local_options(geneset.annotation_message = FALSE)
  local_mocked_bindings(check_web_size = function(...) NA_real_)
  result <- read_gene_sets("wikipathway", "Homo_Sapiens", cache, method = NULL,
                           versioned = FALSE)
  expect_identical(result$geneset, members)
  expect_identical(result$geneset_name, terms)
})
