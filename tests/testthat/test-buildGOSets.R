test_that("buildGOSets keeps user IDs and saves the selected ontology", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("AnnotationDbi")
  directory <- withr::local_tempdir()
  input <- file.path(directory, "input.tsv.gz")
  con <- gzfile(input, "wt")
  writeLines(c("gene_id\tgo_id", "001\tGO:0000001,GO:0003677", "001\tGO:0000001",
               "002\tGO:9999999", "003\tNA"), con)
  close(con)
  output <- file.path(directory, "go-bp.rds")
  go <- buildGOSets(input, output = output)
  expect_identical(go, readRDS(output))
  expect_equal(go$geneset, data.frame(id = "GO:0000001", gene = "001"))
  expect_identical(attr(go, "annotation")$unmapped_go, "GO:9999999")
  expect_error(buildGOSets(input, output = input), "different path")
})

test_that("eggNOG and InterProScan files import their native GO fields", {
  directory <- withr::local_tempdir()
  eggnog <- file.path(directory, "example.emapper.annotations")
  writeLines(c("## notes", "#query\tGOs", "p1\tGO:0000001", "## footer"), eggnog)
  interpro <- file.path(directory, "example.tsv")
  fields <- c("p1", strrep("a", 32), "99", "Pfam", "PF12345", "domain", "1", "90",
              "1e-9", "T", "01-01-2026", "IPR123", "entry", "GO:0000001(InterPro)")
  writeLines(paste(fields, collapse = "\t"), interpro)
  expect_equal(read_go_assignments(eggnog), data.frame(gene = "p1", go = "GO:0000001"))
  expect_equal(read_go_assignments(interpro),
               data.frame(gene = "p1", go = "GO:0000001(InterPro)"))
})
