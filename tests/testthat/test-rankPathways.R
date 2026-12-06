test_that("ranking uses all measured member effects and collapses overlapping terms", {
  sets <- makeGeneSet(data.frame(
    id = rep(c("broad", "duplicate", "mixed", "outlier", "sparse"), each = 4),
    gene = c(letters[1:4], letters[1:4], letters[5:8], letters[9:12], letters[13:16])
  ))
  effects <- stats::setNames(c(2, 1, 1, 0, 2, -2, -2, 2, 100, 0, 0, 0, 5), letters[1:13])
  ranked <- rankPathways(effects, sets, min_genes = 2)
  expect_identical(ranked$id, c("mixed", "broad", "duplicate", "outlier", "sparse"))
  expect_equal(ranked$typical_change, c(2, 1, 1, 0, 5))
  expect_identical(ranked$direction, c("Undetermined", "Up", "Up", "Undetermined", "Up"))
  expect_identical(ranked$rank, c(1:4, NA_integer_))
  expect_identical(ranked$represented_by, c(NA, NA, "broad", NA, NA))
  expect_equal(attr(ranked, "background_change"), 2)

  table <- data.frame(gene = names(effects), effect = unname(effects))
  expect_identical(rankPathways(table, sets, min_genes = 2), ranked)
  expect_identical(rankPathways(table, sets, "duplicate", min_genes = 2)$id, "duplicate")
  expect_error(rankPathways(rbind(table, table[1, ]), sets), "one effect")
})

test_that("the chart uses positive, eligible representatives in rank order", {
  skip_if_not_installed("ggplot2", minimum_version = "3.4.0")
  sets <- data.frame(id = rep(c("A", "B", "C"), each = 3),
                     gene = c(letters[1:3], letters[1:3], letters[4:6]))
  ranking <- rankPathways(stats::setNames(c(2, 1, 1, 0, 0, 0), letters[1:6]),
                          sets, min_genes = 2)
  plot <- plotPathwayRank(ranking)
  expect_s3_class(plot, "ggplot")
  expect_identical(plot$data$id, "A")
  expect_equal(nrow(ggplot2::ggplot_build(plot)$data[[2L]]), 1L)
})
