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
#'   in the experiment. Defaults to the union of genes in `sets` for list input
#'   and to all genes in `ranks` for ranked input.
#' @param ranks A numeric vector of signed differential expression statistics
#'   named with unique human gene symbols. Supply `ranks` or the two gene lists.
#'   The vector can be in any order. Missing and non-finite statistics are omitted.
#' @param min_size Minimum number of ranked genes required in each direction of
#'   a reference signature. Used with `ranks` only. Defaults to 10.
#' @param method Ranked scoring method. `"mean_rank"` uses centered
#'   percentiles. `"standardized"` uses normal quantiles of the ranks and
#'   scales the contrast by its random gene-label standard deviation.
#' @param require_both Require both sides to support the selected direction
#'   for ranked input. Set to `FALSE` to select by the sign of the total score.
#' @return A data frame with the signature and library, plus the total overlap
#'   and adjusted p-value for list input or signed rank scores for ranked input.
#'   The annotation attribute records the snapshot used when available.
#' @details Gene symbols are matched locally. For list input, both directions
#'   of a reference signature must have genes in the background. Two
#'   one-sided hypergeometric tests measure overlap. The larger p-value tests
#'   for enrichment in both comparisons. Benjamini–Hochberg correction is
#'   applied across all tested pairs before returning hits at adjusted
#'   p-value 0.05 or lower.
#'
#'   For ranked input, convert all statistics to centered percentile ranks
#'   between -1 and 1 with average ranks for ties. `up_score` is the mean
#'   percentile rank of the reference up genes. `down_score` is the negative
#'   mean percentile rank of the reference down genes. The overall `score`
#'   is their average with `method = "mean_rank"`. With `"standardized"`,
#'   the side scores are means of centered normal quantiles and the total
#'   is their sum divided by `sqrt(var(scores) * (1/n_up + 1/n_down))`,
#'   where each count is the number of matched genes on that side.
#'   With `require_both = TRUE`, both scores must be positive for a mimic
#'   or negative for a reverser. Genes present in both reference directions
#'   are excluded. Ranked scores describe the match and have no P values.
#'
#'   Pass a loaded `sets` object to run without a network connection.
#' @md
#' @export
searchPerturbSeqr <- function(up = NULL, down = NULL, direction = c("mimic", "reverse"),
                              n = 10L, sets = NULL, universe = NULL, ranks = NULL,
                              min_size = 10L, method = c("mean_rank", "standardized"),
                              require_both = TRUE) {
  direction <- match.arg(direction)
  method <- match.arg(method)
  if (!identical(require_both, TRUE) && !identical(require_both, FALSE)) {
    stop("'require_both' must be TRUE or FALSE.", call. = FALSE)
  }
  clean <- function(genes) {
    if (!is.character(genes)) stop("Supply gene symbols as character vectors.", call. = FALSE)
    genes <- toupper(trimws(genes))
    unique(genes[!is.na(genes) & nzchar(genes)])
  }
  if (is.null(ranks)) {
    if (method != "mean_rank" || !require_both) {
      stop("'method' and 'require_both' options apply to ranked input.", call. = FALSE)
    }
    up <- clean(up)
    down <- clean(down)
    if (!length(up) || !length(down) || length(intersect(up, down))) {
      stop("Supply non-empty up and down lists with no shared gene symbols.", call. = FALSE)
    }
  } else {
    if (!is.null(up) || !is.null(down)) {
      stop("Supply 'ranks' or the two gene lists.", call. = FALSE)
    }
    if (!is.numeric(ranks) || is.null(names(ranks)) || !is.null(dim(ranks))) {
      stop("'ranks' must be a numeric vector named with gene symbols.", call. = FALSE)
    }
    names(ranks) <- toupper(trimws(names(ranks)))
    ranks <- ranks[is.finite(ranks) & !is.na(names(ranks)) & nzchar(names(ranks))]
    if (!is.null(universe)) ranks <- ranks[names(ranks) %in% clean(universe)]
    if (anyDuplicated(names(ranks)) || length(unique(ranks)) < 2L) {
      stop("Use unique gene symbols and at least two distinct finite statistics.", call. = FALSE)
    }
    if (!is.numeric(min_size) || length(min_size) != 1L || !is.finite(min_size) ||
        min_size < 1 || min_size != trunc(min_size)) {
      stop("'min_size' must be a positive whole number.", call. = FALSE)
    }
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
  background <- if (!is.null(ranks)) names(ranks) else if (is.null(universe)) clean(genes) else clean(universe)

  membership <- unique(data.frame(set = match(members$id, ids), gene = match(genes, background)))
  membership <- membership[!is.na(membership$gene), , drop = FALSE]
  size <- tabulate(membership$set, nbins = length(ids))
  ref_up <- which(endsWith(ids, " up") & size > 0L)
  ref_down <- match(sub(" up$", " down", ids[ref_up]), ids)
  complete <- !is.na(ref_down) & size[ref_down] > 0L
  if (!any(complete)) stop("No complete up and down signature pairs in the background.", call. = FALSE)
  signatures <- sub(" up$", "", ids[ref_up[complete]])
  ref_up <- ref_up[complete]
  ref_down <- ref_down[complete]
  info <- attr(sets, "annotation")
  library <- info$upstream$name
  if (is.null(library)) library <- "Custom"

  if (!is.null(ranks)) {
    result <- rank_perturbation_signatures(ranks, membership, ref_up, ref_down,
                                           signatures, library, direction, min_size,
                                           method, require_both)
  } else {
    result <- overlap_perturbation_signatures(up, down, background, membership, size,
                                              ref_up, ref_down, signatures, library, direction)
  }
  result <- utils::head(result, n)
  rownames(result) <- NULL
  attr(result, "annotation") <- info
  result
}

overlap_perturbation_signatures <- function(up, down, background, membership, size,
                                           ref_up, ref_down, signatures, library, direction) {
  up <- intersect(up, background)
  down <- intersect(down, background)
  if (!length(up) || !length(down)) {
    stop("Both lists must contain gene symbols found in the background.", call. = FALSE)
  }
  overlap_up <- tabulate(membership$set[membership$gene %in% match(up, background)], length(size))
  overlap_down <- tabulate(membership$set[membership$gene %in% match(down, background)], length(size))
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
  result <- data.frame(signature = signatures, library = library, overlap = first + second,
                       padj = stats::p.adjust(pmax(p_up, p_down), method = "BH"))
  result <- result[result$padj <= 0.05, , drop = FALSE]
  result[order(result$padj, -result$overlap, result$signature), , drop = FALSE]
}

rank_perturbation_signatures <- function(ranks, membership, ref_up, ref_down,
                                         signatures, library, direction, min_size,
                                         method, require_both) {
  ref_sets <- c(ref_up, ref_down)
  arm <- match(membership$set, ref_sets)
  keep <- !is.na(arm)
  arm <- arm[keep]
  gene <- membership$gene[keep]

  # A gene with both directions in one experiment has an ambiguous sign.
  pair_count <- length(signatures)
  pair <- (arm - 1L) %% pair_count
  gene_pair <- gene + length(ranks) * as.double(pair)
  unambiguous <- !(duplicated(gene_pair) | duplicated(gene_pair, fromLast = TRUE))
  arm <- arm[unambiguous]
  gene <- gene[unambiguous]

  size <- tabulate(arm, length(ref_sets))
  up_index <- seq_len(pair_count)
  down_index <- pair_count + up_index
  eligible <- size[up_index] >= min_size & size[down_index] >= min_size
  if (!any(eligible)) {
    stop("No pairs have 'min_size' ranked genes in both directions.", call. = FALSE)
  }

  gene_ranks <- rank(ranks, ties.method = "average")
  if (method == "standardized") {
    scores <- stats::qnorm((gene_ranks - 0.5) / length(ranks))
    scores <- scores - mean(scores)
  } else {
    scores <- 2 * (gene_ranks - 1) / (length(ranks) - 1) - 1
  }
  totals <- rowsum(matrix(scores[gene], ncol = 1L), arm, reorder = FALSE)
  arm_mean <- numeric(length(ref_sets))
  observed <- as.integer(rownames(totals))
  arm_mean[observed] <- totals[, 1L] / size[observed]
  up_index <- up_index[eligible]
  down_index <- down_index[eligible]
  up_score <- arm_mean[up_index]
  down_score <- -arm_mean[down_index]
  score <- (up_score + down_score) / 2
  if (method == "standardized") {
    contrast_sd <- sqrt(stats::var(scores) * (1 / size[up_index] + 1 / size[down_index]))
    score <- (up_score + down_score) / contrast_sd
  }
  sign <- if (direction == "mimic") 1 else -1
  keep <- if (require_both) sign * up_score > 0 & sign * down_score > 0 else sign * score > 0
  result <- data.frame(signature = signatures[eligible], library = library,
                       score = score, up_score = up_score, down_score = down_score)
  result <- result[keep, , drop = FALSE]
  result[order(-sign * result$score, result$signature), , drop = FALSE]
}
