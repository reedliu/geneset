test_that("pathway lookup retains exact labels, metadata and unique members", {
  sets <- makeGeneSet(data.frame(
    id = c("P1", "P1", "P1", "P2", "P2"),
    name = c("Immune response", "Immune response", "Immune response", "Stress", "Stress"),
    gene = c("A", "A", "B", "B", "C")
  ), org = "human", id_type = "SYMBOL")
  traced <- traceGeneSet(sets, "Immune response")
  expect_identical(traced$genes$gene, c("A", "B"))
  expect_identical(traced$summary$members, 2L)
  expect_identical(attr(traced, "pathways"),
                   data.frame(id = "P1", name = "Immune response"))
  expect_identical(attr(traced, "annotation"), attr(sets, "annotation"))
  expect_error(traceGeneSet(sets, "absent"), "Pathway not found")
  expect_error(traceGeneSet(sets, c("P1", "Immune response")), "two different")

  sets$geneset_name$name <- "same"
  expect_error(traceGeneSet(sets, "same"), "Multiple pathways")
})

test_that("lists use a supplied background and preserve unmeasured members", {
  sets <- data.frame(term = c("P1", "P1", "P2", "P2"), entrez = c(1, 2, 2, 3))
  traced <- traceGeneSet(sets, c("P2", "P1"), c(1, 2, 2), background = c(2, 3, 4))
  expect_identical(traced$summary$pathway, c("P2", "P2 + P1", "P1"))
  expect_identical(traced$summary$members, rep(1L, 3))
  expect_identical(traced$summary$measured, c(1L, 1L, 0L))
  expect_identical(traced$summary$hits, c(0L, 1L, 0L))
  expect_identical(traced$genes$in_list, c(FALSE, TRUE, NA))

  unknown <- traceGeneSet(sets, "P1", c(1, 2))
  expect_identical(unknown$summary$measured, NA_integer_)
  expect_identical(unknown$summary$hits, 2L)
})

test_that("effects match independently by condition and preserve empty groups", {
  sets <- data.frame(id = c("P1", "P1", "P2"), gene = c("A", "B", "B"))
  effects <- data.frame(
    gene = c("B", "A", "A", "B", "other"), effect = c(2, 0, -3, Inf, 99),
    condition = c("first", "first", "second", "second", "second")
  )
  traced <- traceGeneSet(sets, c("P1", "P2"), effects)
  expect_identical(traced$summary$condition, rep(c("first", "second"), each = 3L))
  expect_identical(traced$summary$members, rep(c(1L, 1L, 0L), 2L))
  expect_identical(traced$summary$measured, c(1L, 1L, 0L, 1L, 0L, 0L))
  expect_equal(traced$summary$median_effect, c(0, 2, NA, -3, NA, NA))
  expect_equal(traced$genes$effect, c(0, 2, -3, NA))
  expect_error(traceGeneSet(sets, "P1", rbind(effects, effects[1, ])), "one effect per gene")
  expect_equal(traceGeneSet(sets, "P1", c(B = 2, A = -1))$summary$median_effect, 0.5)
})
