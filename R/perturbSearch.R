#' Find perturbations that shift one gene set
#'
#' @inheritParams perturbContrast
#' @param direction Search for gene-set members preferentially found among
#'   reference upregulated (`"up"`) or downregulated (`"down"`) genes.
#' @return A data frame with one row per reference signature, its library,
#'   signed score, and each side's contribution.
#' @details The score compares the proportions of gene-set members in the
#'   reference up and down groups. It is standardized using the query
#'   prevalence in the background and the number of matched genes on each
#'   side. Positive scores indicate up, and negative scores indicate down.
#'   Use `universe` to supply the gene symbols eligible for selection in
#'   your experiment. A cached `sets` object supports offline analysis.
#' @seealso [perturbDE()] for a full differential expression table.
#' @md
#' @export
perturbSet <- function(genes, direction = c("up", "down"), sets = NULL,
                       universe = NULL, n = 10L, min_size = 10L) {
  perturbContrast(genes = genes, direction = match.arg(direction), sets = sets,
                  universe = universe, n = n, min_size = min_size)
}

#' Match a full differential expression table to perturbations
#'
#' @inheritParams perturbContrast
#' @param direction Search for a similar (`"mimic"`) or an opposite
#'   (`"reverse"`) expression response.
#' @param require_both Require both reference sides to support the selected
#'   direction. Defaults to `FALSE`, which ranks by the overall contrast.
#' @return A data frame with one row per reference signature, its library,
#'   signed score, and each side's contribution.
#' @details All valid signed statistics in the query contribute to the score.
#'   The method compares the average normal-rank scores of the reference up and
#'   down groups, standardized by the number of matched genes on each side.
#'   Use `stat_col = "t"` for the signed t statistic in a limma table.
#'   Scores describe the direction and strength of the match.
#'   A cached `sets` object supports offline analysis.
#' @seealso [perturbSet()] for a single gene set.
#' @md
#' @export
perturbDE <- function(de, direction = c("mimic", "reverse"), sets = NULL,
                      n = 10L, stat_col = "logFC", gene_col = NULL,
                      require_both = FALSE, min_size = 10L) {
  perturbContrast(de = de, direction = match.arg(direction), sets = sets, n = n,
                  stat_col = stat_col, gene_col = gene_col,
                  require_both = require_both, min_size = min_size)
}
