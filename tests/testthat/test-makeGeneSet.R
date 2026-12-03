test_that("custom sets combine GMT files without merging shared IDs", {
  folder <- withr::local_tempdir()
  a <- file.path(folder, "lab.gmt")
  b <- file.path(folder, "panel.GMT")
  writeLines(c("IFN\tInterferon\t001\tMX1", "lab::IFN\tna\tISG15"), a)
  writeLines("IFN\tImmune panel\tSTAT1", b)
  writeLines("unrelated file", file.path(folder, "notes.md"))

  selected <- makeGeneSet(c(a, b, a))
  expect_identical(makeGeneSet(folder), selected)
  expect_identical(makeGeneSet(a)$geneset$id, c("IFN", "IFN", "lab::IFN"))
  expect_identical(selected$geneset$gene, c("001", "MX1", "ISG15", "STAT1"))
  expect_identical(selected$geneset_name$id, c("lab::IFN.1", "lab::IFN", "panel::IFN"))
  expect_identical(selected$geneset_name$name, c("Interferon", "lab::IFN", "Immune panel"))
  expect_identical(selected$organism, "custom")
})

test_that("compressed GMT works as a file or folder input", {
  folder <- withr::local_tempdir()
  path <- file.path(folder, "drug.GMT.GZ")
  connection <- gzfile(path, "wt")
  writeLines("Drug up\t\tSTAT1\tMX1", connection)
  close(connection)

  result <- makeGeneSet(path)
  expect_identical(result$geneset$gene, c("STAT1", "MX1"))
  expect_identical(result$geneset_name$name, "Drug up")
  expect_identical(makeGeneSet(folder), result)
})
