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

test_that("ranked search balances the two arms and ignores ambiguous genes", {
  sets <- makeGeneSet(data.frame(
    id = c(rep("drug up", 3), rep("drug down", 3), "one side up", "one side down"),
    gene = c("G8", "G7", "G4", "G1", "G2", "G4", "G8", "G6")
  ))
  ranks <- setNames(seq_len(8), paste0("G", 1:8))
  same <- searchPerturbSeqr(ranks = ranks, sets = sets, min_size = 1)
  opposite <- searchPerturbSeqr(ranks = -ranks, direction = "reverse", sets = sets, min_size = 1)
  expect_identical(same$signature, "drug")
  expect_equal(same$score, 6 / 7)
  expect_equal(same$up_score, same$down_score)
  expect_equal(opposite$score, -same$score)
  expect_error(searchPerturbSeqr(ranks = ranks, sets = sets, min_size = 3),
               "No pairs")
})

test_that("standardized scores use matched arm sizes and can show one-sided matches", {
  sets <- makeGeneSet(data.frame(
    id = c("both up", "both up", "both down", "one side up", "one side down"),
    gene = c("G7", "G8", "G1", "G8", "G5")
  ))
  ranks <- setNames(seq_len(8), paste0("G", 1:8))
  scores <- stats::qnorm((seq_len(8) - 0.5) / 8)
  same <- searchPerturbSeqr(ranks = ranks, sets = sets, min_size = 1,
                            method = "standardized")
  expect_identical(same$signature, "both")
  expect_equal(same$score, (mean(scores[7:8]) - scores[1]) /
                 sqrt(stats::var(scores) * (1 / 2 + 1)))

  reversed <- searchPerturbSeqr(ranks = -ranks, sets = sets, min_size = 1,
                                method = "standardized", direction = "reverse",
                                require_both = FALSE)
  expect_identical(reversed$signature, c("both", "one side"))
  expect_equal(reversed$score[1], -same$score)
  expect_gt(reversed$down_score[2], 0)
})

test_that("a full DE table and a single gene list use the signed reference", {
  sets <- makeGeneSet(data.frame(
    id = rep(c("A up", "A down"), each = 2),
    gene = c("G9", "G10", "G1", "G2")
  ))
  de <- data.frame(symbol = paste0("G", 1:10), logFC = seq_len(10))
  ranked <- searchPerturbSeqr(ranks = setNames(de$logFC, de$symbol), sets = sets,
                              min_size = 1, method = "standardized", require_both = FALSE)
  expect_identical(searchPerturbSeqr(de = de, sets = sets, min_size = 1), ranked)
  de$t <- -de$logFC
  expect_identical(perturbDE(de, direction = "reverse", stat_col = "t", sets = sets,
                             min_size = 1),
                   perturbContrast(de = de, direction = "reverse", stat_col = "t",
                                   sets = sets, min_size = 1))

  genes <- c("G9", "G10")
  query <- searchPerturbSeqr(genes = genes, sets = sets, universe = de$symbol, min_size = 1)
  expect_identical(query$signature, "A")
  expect_gt(query$score, 0)
  expect_equal(query$score, 1 / stats::sd(as.numeric(de$symbol %in% genes)))
  expect_identical(perturbSet(genes, sets = sets, universe = de$symbol, min_size = 1),
                   query)
  down <- searchPerturbSeqr(genes = c("G1", "G2"), direction = "down",
                             sets = sets, universe = de$symbol, min_size = 1)
  expect_equal(down$score, -query$score)
  expect_identical(perturbSet(c("G1", "G2"), direction = "down", sets = sets,
                              universe = de$symbol, min_size = 1), down)
})

test_that("normalized reference symbols are counted once per set", {
  members <- data.frame(id = c("A up", "A up", "A down", "A down"),
                        gene = c("G9", "G10", "G1", "G2"))
  sets <- makeGeneSet(members)
  repeated <- sets
  repeated$geneset <- rbind(members, data.frame(id = "A up", gene = " g9 "))
  de <- data.frame(symbol = paste0("G", 1:10), logFC = seq_len(10))

  expect_identical(perturbContrast(de = de, sets = repeated, min_size = 1),
                   searchPerturbSeqr(de = de, sets = sets, min_size = 1))
})
