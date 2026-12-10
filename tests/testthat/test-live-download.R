test_that("public catalog entries can be downloaded and pinned", {
  skip_if(Sys.getenv("GENESET_TEST_LIVE") != "true", "Live OSS test")
  withr::local_options(list(geneset.annotation_message = FALSE,
                            geneset.annotation_url = NULL,
                            geneset.annotation_versions = NULL))
  cache <- withr::local_tempdir()
  pinned_cache <- withr::local_tempdir()

  go <- findSets("human", "go", category = "mf", data_dir = cache)
  current <- getGO("human", "mf", data_dir = cache)
  fixed <- getGO("human", "mf", version = go$version[[1L]], data_dir = pinned_cache)
  expect_gt(nrow(current$geneset), 0L)
  expect_identical(fixed$geneset, current$geneset)
  expect_identical(annotation_release_id(attr(fixed, "annotation")), go$version[[1L]])

  kegg <- findSets("hsa", "kegg", category = "ko", data_dir = cache)
  expect_identical(unique(kegg$code), "hsa")
  ko <- getKEGG("hsa", "ko", version = kegg$version[[1L]], data_dir = pinned_cache)
  expect_gt(nrow(ko$geneset), 0L)
  expect_identical(annotation_release_id(attr(ko, "annotation")), kegg$version[[1L]])

  human <- findSets("human", "msigdb", category = "H", data_dir = cache)
  mouse <- findSets("mouse", "msigdb", category = "MH", data_dir = cache)
  for (collection in list(human, mouse)) {
    edition <- collection[grepl("^[0-9]{4}[.]", collection$version), ]
    current <- getMsigdb(edition$code[[1L]], edition$category[[1L]], data_dir = cache)
    version <- attr(current, "annotation")$version
    expect_true(version %in% edition$version)
    fixed <- getMsigdb(edition$code[[1L]], edition$category[[1L]], version = version,
                       data_dir = pinned_cache)
    expect_gt(nrow(fixed$geneset), 0L)
    expect_identical(fixed$geneset, current$geneset)
  }

  archive <- human[grepl("^[0-9]{4}-", human$version), ]
  fixed <- getMsigdb(archive$code[[1L]], archive$category[[1L]],
                     version = archive$version[[1L]], data_dir = pinned_cache)
  expect_gt(nrow(fixed$geneset), 0L)
  expect_identical(annotation_release_id(attr(fixed, "annotation")), archive$version[[1L]])
})
