#' Find similar or opposite perturbation responses locally
#'
#' @param up,down Character vectors of up- and down-regulated human gene symbols.
#' @param direction Rank by `"mimic"` (same direction) or `"reverse"` (opposite direction).
#' @param n Maximum number of results to return, from 1 to 1000.
#' @param sets A gene-set object from [getPerturbSeqr()]. A signed GMT imported
#'   with [makeGeneSet()] also works when paired IDs differ only by their
#'   trailing `" up"` and `" down"`. By default, load the Ginkgo reFRAME snapshot
#'   with [getPerturbSeqr()].
#' @param universe Character vector of human gene symbols eligible for selection
#'   in the experiment. Defaults to the union of genes in `sets`.
#' @return A data frame with the signature, library, total overlap in the
#'   selected direction, and adjusted p-value. The annotation attribute
#'   records the snapshot used when available.
#' @details Gene symbols are matched locally. Both directions of a reference
#'   signature must have genes in the background. For each pair, two
#'   one-sided hypergeometric tests measure overlap. The larger p-value tests
#'   for enrichment in both comparisons. Benjamini–Hochberg correction is
#'   applied across all tested pairs before returning hits at adjusted
#'   p-value 0.05 or lower.
#'
#'   Pass a loaded `sets` object to run without a network connection.
#' @md
#' @export
searchPerturbSeqr <- function(up, down, direction = c("mimic", "reverse"), n = 10L,
                              sets = NULL, universe = NULL) {
  direction <- match.arg(direction)
  clean <- function(genes) {
    if (!is.character(genes)) stop("Supply gene symbols as character vectors.", call. = FALSE)
    genes <- toupper(trimws(genes))
    unique(genes[!is.na(genes) & nzchar(genes)])
  }
  up <- clean(up)
  down <- clean(down)
  if (!length(up) || !length(down) || length(intersect(up, down))) {
    stop("Supply non-empty up and down lists with no shared gene symbols.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n > 1000 || n != trunc(n)) {
    stop("'n' must be a whole number from 1 to 1000.", call. = FALSE)
  }

  if (is.null(sets)) sets <- getPerturbSeqr()
  members <- sets$geneset
  ids <- unique(members$id)
  if (is.null(ids) || is.null(members$gene)) {
    stop("Use a gene-set object from getPerturbSeqr() or makeGeneSet().", call. = FALSE)
  }
  genes <- toupper(trimws(members$gene))
  background <- if (is.null(universe)) clean(genes) else clean(universe)
  up <- intersect(up, background)
  down <- intersect(down, background)
  if (!length(up) || !length(down)) {
    stop("Both lists must contain gene symbols found in the background.", call. = FALSE)
  }

  membership <- unique(data.frame(set = match(members$id, ids), gene = match(genes, background)))
  membership <- membership[!is.na(membership$gene), , drop = FALSE]
  size <- tabulate(membership$set, nbins = length(ids))
  overlap_up <- tabulate(membership$set[membership$gene %in% match(up, background)], length(ids))
  overlap_down <- tabulate(membership$set[membership$gene %in% match(down, background)], length(ids))

  ref_up <- which(endsWith(ids, " up") & size > 0L)
  ref_down <- match(sub(" up$", " down", ids[ref_up]), ids)
  complete <- !is.na(ref_down) & size[ref_down] > 0L
  if (!any(complete)) stop("No complete up and down signature pairs in the background.", call. = FALSE)
  signatures <- sub(" up$", "", ids[ref_up[complete]])
  ref_up <- ref_up[complete]
  ref_down <- ref_down[complete]
  if (direction == "reverse") {
    reference <- ref_down
    ref_down <- ref_up
    ref_up <- reference
  }

  first <- overlap_up[ref_up]
  second <- overlap_down[ref_down]
  total <- length(background)
  p_up <- stats::phyper(first - 1L, size[ref_up], total - size[ref_up], length(up), lower.tail = FALSE)
  p_down <- stats::phyper(second - 1L, size[ref_down], total - size[ref_down], length(down), lower.tail = FALSE)
  info <- attr(sets, "annotation")
  library <- info$upstream$name
  if (is.null(library)) library <- "Custom"
  result <- data.frame(signature = signatures, library = library, overlap = first + second,
                       padj = stats::p.adjust(pmax(p_up, p_down), method = "BH"))
  result <- result[order(result$padj, -result$overlap, result$signature), , drop = FALSE]
  result <- utils::head(result[result$padj <= 0.05, , drop = FALSE], n)
  rownames(result) <- NULL
  attr(result, "annotation") <- info
  result
}
