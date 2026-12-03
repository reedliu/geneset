test_that("local search requires evidence in both directions and adjusts across pairs", {
  sets <- makeGeneSet(data.frame(
    id = c("same up", "same down", "opposite up", "opposite down",
           "one sided up", "one sided down", "unpaired up"),
    gene = c("G1", "G2", "G2", "G1", "G1", "G3", "G1")
  ))
  background <- paste0("G", 1:100)
  local_mocked_bindings(getPerturbSeqr = function(...) stop("Unexpected data request"))

  same <- searchPerturbSeqr("g1", "G2", sets = sets, universe = background)
  opposite <- searchPerturbSeqr("G1", "G2", "reverse", sets = sets, universe = background)
  expect_identical(same$signature, "same")
  expect_identical(opposite$signature, "opposite")
  expect_equal(same$overlap, 2)
  expect_equal(same$padj, 0.03)
  expect_equal(opposite$padj, 0.03)
  expect_equal(nrow(searchPerturbSeqr("G1", "G2", sets = sets)), 0)
})
