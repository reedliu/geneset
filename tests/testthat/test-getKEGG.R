test_that("KEGG REST preserves membership IDs, names, and the upstream date", {
  local_mocked_bindings(kegg_rest_text = function(path) switch(path,
    "link/hsa/module" = "md:hsa_M00001\thsa:3098\nmd:hsa_M99999\thsa:3099\n",
    "list/module" = "M00001\tGlycolysis: first step\n",
    "info/kegg" = "module\t583  2026/11/09\n",
    stop("Unexpected KEGG request ", path)
  ))
  result <- suppressMessages(getKEGG("human", "module", source = "rest"))
  expect_equal(result$geneset, data.frame(id = c("M00001", "M99999"), gene = c("3098", "3099")))
  expect_equal(result$geneset_name$name, c("Glycolysis: first step", "M99999"))
  expect_identical(attr(result, "annotation")$official_date, "2026-11-09")
  expect_error(getKEGG(source = "rest", version = "2026-07-27-000000000000"), "current release")
})

test_that("local KEGG snapshots check the requested version and file checksums", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "pathway"))
  files <- paste0("pathway/hsa_", c("geneset", "geneset_name"), ".fst")
  paths <- file.path(dir, files)
  fst::write_fst(data.frame(id = "hsa00010", gene = "10327"), paths[1])
  fst::write_fst(data.frame(id = "hsa00010", name = "Glycolysis"), paths[2])
  index <- list(schema_version = 1L, source = "kegg", date = "2026-12-08",
                version = "0123456789ab",
                files = as.list(setNames(vapply(paths, annotation_sha256, ""), files)))
  jsonlite::write_json(index, file.path(dir, "manifest.json"), auto_unbox = TRUE)
  result <- suppressMessages(getKEGG(annotation_dir = dir, version = annotation_release_id(index)))
  expect_equal(result$geneset$gene, "10327")
  expect_error(getKEGG(annotation_dir = dir, version = "2026-07-27-000000000000"),
               "This KEGG snapshot contains version")
  fst::write_fst(data.frame(id = "hsa00010", gene = "2"), paths[1])
  expect_error(getKEGG(annotation_dir = dir), "Verified annotation file is unavailable")
})
