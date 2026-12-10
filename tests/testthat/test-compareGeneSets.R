test_that("comparison includes changes within sets and complete additions or removals", {
  old <- list(geneset = data.frame(id = c("A", "A", "A", "B"), gene = c(1, 2, 2, 4)))
  new <- data.frame(id = c("A", "A", "C"), gene = c("1", "3", "5"))
  attr(old, "annotation") <- list(version = "2023")

  result <- compareGeneSets(old, new, genes = c("2", "3", "5", "5"),
                            background = 1:4)
  expect_equal(result$summary, data.frame(
    id = c("A", "B", "C"), shared = c(1L, 0L, 0L), added = c(1L, 0L, 0L),
    removed = c(1L, 1L, 0L), added_hits = c(1L, 0L, 0L), removed_hits = c(1L, 0L, 0L)
  ))
  expect_equal(result$members, data.frame(id = c("A", "A", "B"), gene = c("3", "2", "4"),
                                           change = c("added", "removed", "removed"),
                                           hit = c(TRUE, TRUE, FALSE)))
  expect_equal(attr(result, "annotation")$old$version, "2023")
  expect_equal(nrow(compareGeneSets(old, old)$members), 0L)

  empty <- list(geneset = old$geneset[FALSE, ])
  expect_equal(compareGeneSets(empty, new)$summary$added, c(2L, 1L))
  expect_equal(names(compareGeneSets(empty, empty)$members), c("id", "gene", "change"))
})

test_that("comparison rejects conflicting metadata and accepts known aliases", {
  old <- list(geneset = data.frame(id = "P1", gene = "1017"), organism = "hsapiens")
  attr(old, "annotation") <- list(id_type = "NCBI Gene")
  new <- old
  attr(new, "annotation") <- list(id_type = "ENTREZID", organism = "hsa")
  expect_equal(compareGeneSets(old, new)$summary$shared, 1L)
  attr(new, "annotation")$organism <- "mmu"
  expect_error(compareGeneSets(old, new), "same organism")
  attr(new, "annotation") <- list(id_type = "ENSEMBL", organism = "Homo sapiens")
  expect_error(compareGeneSets(old, new), "same gene ID type")
})
