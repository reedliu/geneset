test_that("buildGO separates GO aspects, normalizes aliases and deduplicates assignments", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("AnnotationDbi")
  annotation <- data.frame(
    locus = c("0001", "0001", "g2", "g3", "g4", "g5"),
    terms = c("GO:0004672,GO:0006468", "GO:0004672", "GO:0005575",
              "GO:0036422", "GO:9999999", "-")
  )
  expect_warning(sets <- buildGO(annotation, "Test species", gene_col = "locus",
                                 go_col = "terms", propagate = FALSE), "GO:9999999")
  expect_identical(names(sets), c("bp", "cc", "mf"))
  expect_identical(sets$mf$geneset,
                   data.frame(id = c("GO:0000010", "GO:0004672"), gene = c("g3", "0001")))
  expect_identical(sets$bp$geneset, data.frame(id = "GO:0006468", gene = "0001"))
  expect_identical(attr(sets, "unmapped_go"), "GO:9999999")
  expect_error(buildGO(annotation, "Test species", gene_col = "missing"), "gene_col")
})

test_that("eggNOG files can be used as versioned local GO bundles", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("AnnotationDbi")
  root <- withr::local_tempdir()
  annotation <- file.path(root, "test.emapper.annotations.gz")
  handle <- gzfile(annotation, "wt")
  writeLines(c("## eggNOG-mapper", "#query\tGOs", "001\tGO:0004672",
               "002\t-", "## end"), handle)
  close(handle)
  bundle <- file.path(root, "go")
  sets <- buildGO(annotation, "Test species", bundle, id_type = "locus_tag")
  expect_true("GO:0003824" %in% sets$mf$geneset$id)
  expect_false("all" %in% sets$mf$geneset$id)
  expect_identical(unique(sets$mf$geneset$gene), "001")
  meta <- attr(sets$mf, "annotation")
  parsed <- getGO(ont = "mf", annotation_dir = bundle, version = annotation_release_id(meta))
  expect_identical(parsed$geneset, sets$mf$geneset)
  expect_identical(parsed$geneset_name, sets$mf$geneset_name)
  expect_identical(attr(parsed, "annotation")$id_type, "locus_tag")
  expect_error(getGO("Other species", ont = "mf", annotation_dir = bundle), "Test species")
  expect_error(getGO(ont = "cc", annotation_dir = bundle), "No CC annotations")
  expect_error(buildGO(annotation, "Test species", bundle), "new path")
  fst_files <- list.files(bundle, "geneset\\.fst$", recursive = TRUE, full.names = TRUE)
  writeLines("corrupt", fst_files)
  expect_error(getGO(ont = "mf", annotation_dir = bundle), "Verified annotation file is unavailable")
})
