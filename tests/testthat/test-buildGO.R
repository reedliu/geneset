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
  counts <- attr(sets, "coverage")
  expect_identical(unname(unlist(counts[c("input", "annotated", "no_go", "unrecognized_only")])),
                   c(5L, 3L, 1L, 1L))
  coverage <- annotationCoverage(sets$mf, c("0001", "missing"),
                                 background = c("g3", "g2"), details = TRUE)
  expect_identical(coverage$matched, c(1L, 1L))
  expect_identical(coverage$unmatched[[1L]], "missing")
  expect_error(buildGO(annotation, "Test species", gene_col = "missing"), "gene_col")
})

test_that("coverage checks unique exact matches against annotation and background", {
  sets <- list(
    geneset = data.frame(term = c("a", "b", "b"), gene = c("10", "20", "001")),
    type = "example"
  )
  attr(sets, "annotation") <- list(id_type = "NCBI Gene")
  compact <- annotationCoverage(sets, c(10, 20, 20, 40), c(10L, 30L))
  expect_identical(names(compact),
                   c("input", "id_type", "total", "matched", "fraction", "n_outside_background"))
  coverage <- annotationCoverage(sets, c(10, 20, 20, 40), c(10L, 30L), details = TRUE)
  expect_identical(coverage$total, c(3L, 2L))
  expect_identical(coverage$matched, c(2L, 1L))
  expect_identical(coverage$unmatched[[1L]], "40")
  expect_identical(coverage$id_type, rep("NCBI Gene", 2))
  expect_identical(coverage$n_outside_background, c(2L, NA_integer_))
  expect_identical(coverage$matched_in_background, c(1L, NA_integer_))
  expect_identical(coverage$outside_background[[1L]], c("20", "40"))
  expect_null(coverage$outside_background[[2L]])
  expect_identical(annotationCoverage(sets, c("1", "001"))$matched, 1L)
  expect_identical(annotationCoverage(sets, "10", character(), details = TRUE)$matched_in_background,
                   c(0L, NA_integer_))
  expect_identical(names(annotationCoverage(sets, "10")), c("id_type", "total", "matched", "fraction"))
})

test_that("eggNOG files can be used as versioned local GO bundles", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("AnnotationDbi")
  root <- withr::local_tempdir()
  annotation <- file.path(root, "test.emapper.annotations.gz")
  handle <- gzfile(annotation, "wt")
  writeLines(c("## eggNOG-mapper", "#query\tGOs", "001\tGO:0004672,GO:9999999",
               "002\t-", "## end"), handle)
  close(handle)
  bundle <- file.path(root, "go")
  expect_warning(sets <- buildGO(annotation, "Test species", bundle, id_type = "locus_tag"),
                 "GO:9999999")
  expect_true("GO:0003824" %in% sets$mf$geneset$id)
  expect_false("all" %in% sets$mf$geneset$id)
  expect_identical(unique(sets$mf$geneset$gene), "001")
  meta <- attr(sets$mf, "annotation")
  parsed <- getGO(ont = "mf", annotation_dir = bundle, version = annotation_release_id(meta))
  expect_identical(parsed$geneset, sets$mf$geneset)
  expect_identical(parsed$geneset_name, sets$mf$geneset_name)
  expect_identical(attr(parsed, "annotation")$id_type, "locus_tag")
  expect_identical(attr(parsed, "unmapped_go"), attr(sets$mf, "unmapped_go"))
  expect_identical(attr(parsed, "coverage"), attr(sets$mf, "coverage"))
  expect_identical(attr(parsed, "unmapped_go"), "GO:9999999")
  expect_error(getGO("Other species", ont = "mf", annotation_dir = bundle), "Test species")
  expect_error(getGO(ont = "cc", annotation_dir = bundle), "No CC annotations")
  expect_error(buildGO(annotation, "Test species", bundle), "new path")
  fst_files <- list.files(bundle, "geneset\\.fst$", recursive = TRUE, full.names = TRUE)
  writeLines("corrupt", fst_files)
  expect_error(getGO(ont = "mf", annotation_dir = bundle), "Verified annotation file is unavailable")
})

test_that("buildGO reads InterProScan TSV matches with and without GO terms", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("AnnotationDbi")
  protein <- "0007"
  match_fields <- c(protein, paste(rep("a", 32L), collapse = ""), "100", "Pfam",
                    "PF00001", "-", "1", "90", "1e-8", "T", "2026-11-01", "-", "-")
  with_go <- paste(c(match_fields, "GO:0004672(InterPro,PANTHER)|GO:0006468(PANTHER)",
                     "REACT_71"), collapse = "\t")
  without_go <- paste(match_fields, collapse = "\t")
  path <- tempfile(fileext = ".tsv")
  writeLines(c(without_go, with_go, with_go), path)
  sets <- buildGO(path, "Example species", propagate = FALSE)
  expect_identical(sets$mf$geneset, data.frame(id = "GO:0004672", gene = protein))
  expect_identical(sets$bp$geneset, data.frame(id = "GO:0006468", gene = protein))
  expect_identical(attr(sets, "annotation")$annotation_source, "InterProScan")
  writeLines(paste(c(match_fields, "REACT_71"), collapse = "\t"), path)
  expect_error(buildGO(path, "Example species"), "Enable GO terms")

  match_fields[12L] <- "IPR000001"
  writeLines(paste(c(match_fields, "-", "REACT_71"), collapse = "\t"), path)
  mapping <- tempfile()
  writeLines(c("!version date: 2026/07/06 18:13:03",
               "InterPro:IPR000001 Domain > GO:protein kinase activity ; GO:0004672"),
             mapping)
  bundle <- tempfile()
  mapped <- buildGO(path, "Example species", bundle, propagate = FALSE, interpro2go = mapping)
  expect_identical(mapped$mf$geneset, sets$mf$geneset)
  provenance <- attr(getGO(ont = "mf", annotation_dir = bundle), "annotation")
  expect_identical(provenance$annotation_source, "InterProScan + InterPro2GO")
  expect_identical(provenance$interpro2go$version, "2026/07/06 18:13:03")
  expect_identical(provenance$interpro2go$sha256, annotation_sha256(mapping))
})
