test_that("Complex Portal accepts species names and taxonomy IDs", {
  withr::local_options(geneset.annotation_message = FALSE)
  local_mocked_bindings(
    versioned_gene_sets = function(source, paths, data_dir, method, version, offline) {
      expect_identical(source, "complexportal")
      expect_identical(version, "2026-12-05-9a9e8410379f")
      expect_true(offline)
      expect_identical(unname(paths), c("9606_geneset.fst", "9606_geneset_name.fst",
                                        "9606_evidence.fst"))
      structure(list(
        geneset = data.frame(id = "CPX-4526", gene = "P25205"),
        geneset_name = data.frame(id = "CPX-4526", name = "CMG helicase complex"),
        evidence = data.frame(id = "CPX-4526", code = "ECO:0000353")
      ), annotation = list(source = source, date = "2026-12-05",
                           version = "9a9e8410379f", id_type = "UNIPROT"))
    }
  )
  by_name <- getComplexPortal("Homo_sapiens", version = "2026-12-05-9a9e8410379f", offline = TRUE)
  by_taxon <- getComplexPortal(9606, version = "2026-12-05-9a9e8410379f", offline = TRUE)
  expect_identical(by_name, by_taxon)
  expect_identical(attr(by_name, "annotation")$taxon, "9606")
  expect_identical(by_name$evidence$id, by_name$geneset$id)
  expect_error(getComplexPortal("humna", offline = TRUE), "findSets", fixed = TRUE)
})
