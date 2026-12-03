#' PerturbContrast: find similar or opposite perturbation responses locally
#'
#' @param up,down Character vectors of up- and down-regulated human gene symbols.
#' @param direction Rank by `"mimic"` (same direction) or `"reverse"` (opposite
#'   direction). For a single gene set use `"up"` or `"down"`.
#' @param n Maximum number of results to return, from 1 to 1000.
#' @param sets A gene-set object from [getPerturbSeqr()]. A signed GMT imported
#'   with [makeGeneSet()] also works when paired IDs differ only by their
#'   trailing `" up"` and `" down"`. By default, load the Ginkgo reFRAME snapshot
#'   with [getPerturbSeqr()].
#' @param universe Character vector of human gene symbols eligible for selection
#'   in the experiment. Defaults to the union of genes in `sets` for list input
#'   and to all scored genes for ranked input.
#' @param ranks A numeric vector of signed differential expression statistics
#'   named with unique human gene symbols. Supply `ranks` or the two gene lists.
#'   The vector can be in any order. Missing and non-finite statistics are omitted.
#' @param min_size Minimum number of ranked genes required in each direction of
#'   a reference signature for single-list and ranked input. Defaults to 10.
#' @param method Ranked scoring method. `"mean_rank"` uses centered
#'   percentiles. `"standardized"` uses normal quantiles of the ranks and
#'   scales the contrast by its random gene-label standard deviation.
#'   The default is `"standardized"` for `de` and `"mean_rank"` for `ranks`.
#' @param require_both Require both sides to support the selected direction
#'   for ranked input. Set to `FALSE` to select by the sign of the total score.
#'   Defaults to `FALSE` for `de` and `TRUE` for `ranks`.
#'   Single-list searches require enrichment on the requested side.
#' @param genes Character vector of human gene symbols from one gene set.
#' @param de Data frame of complete differential expression results.
#' @param gene_col Gene-symbol column for `de`. By default use `symbol` when
#'   present, otherwise use `gene`.
#' @param stat_col Name of the signed statistic column in `de`.
#'   Defaults to `"logFC"`.
#' @return A data frame with the signature and library, plus the total overlap
#'   and adjusted p-value for paired lists or signed scores for the other inputs.
#'   The annotation attribute records the snapshot used when available.
#' @details Gene symbols are matched locally. For paired lists, both directions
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
#'   For `genes`, the standardized contrast uses membership in the supplied
#'   gene set as a binary score across the background. A positive score
#'   corresponds to the `"up"` direction and a negative score to `"down"`.
#'   With `require_both = TRUE`, both scores must be positive for a mimic
#'   or negative for a reverser. Genes present in both reference directions
#'   are excluded. Ranked scores describe the match and have no P values.
#'
#'   Pass a loaded `sets` object to run without a network connection.
#'   `searchPerturbSeqr()` is an alias for `perturbContrast()`.
#' @seealso [perturbSet()] and [perturbDE()] for input-specific interfaces.
#' @md
#' @export
perturbContrast <- function(up = NULL, down = NULL, direction = c("mimic", "reverse"),
                              n = 10L, sets = NULL, universe = NULL, ranks = NULL,
                              min_size = 10L,
                              method = c("mean_rank", "standardized"),
                              require_both = TRUE, genes = NULL, de = NULL,
                              gene_col = NULL, stat_col = "logFC") {
  if (!is.null(genes)) {
    direction <- match.arg(direction[1L], c("up", "down", "mimic", "reverse"))
    direction <- if (direction %in% c("up", "mimic")) "mimic" else "reverse"
  } else {
    direction <- match.arg(direction)
  }
  if (missing(method) && !is.null(de)) method <- "standardized"
  if (missing(require_both) && !is.null(de)) require_both <- FALSE
  method <- match.arg(method)
  if (!identical(require_both, TRUE) && !identical(require_both, FALSE)) {
    stop("'require_both' must be TRUE or FALSE.", call. = FALSE)
  }
  clean <- function(genes) {
    if (!is.character(genes)) stop("Supply gene symbols as character vectors.", call. = FALSE)
    genes <- toupper(trimws(genes))
    unique(genes[!is.na(genes) & nzchar(genes)])
  }
  if (sum(c(!is.null(genes), !is.null(de), !is.null(ranks),
            !is.null(up) || !is.null(down))) != 1L) {
    stop("Supply 'genes', 'de', 'ranks', or the 'up' and 'down' lists.", call. = FALSE)
  }
  if (!is.null(de)) {
    if (is.null(gene_col)) gene_col <- if ("symbol" %in% names(de)) "symbol" else "gene"
    if (!is.data.frame(de) || length(gene_col) != 1L || length(stat_col) != 1L ||
        !all(c(gene_col, stat_col) %in% names(de)) || !is.numeric(de[[stat_col]])) {
      stop("Supply a table with gene symbols and a numeric statistic column.", call. = FALSE)
    }
    ranks <- stats::setNames(de[[stat_col]], as.character(de[[gene_col]]))
  }
  if (!is.null(genes)) {
    genes <- clean(genes)
    method <- "binary"
  } else if (is.null(ranks)) {
    if (method != "mean_rank" || !require_both) {
      stop("'method' and 'require_both' options apply to ranked input.", call. = FALSE)
    }
    up <- clean(up)
    down <- clean(down)
    if (!length(up) || !length(down) || length(intersect(up, down))) {
      stop("Supply non-empty up and down lists with no shared gene symbols.", call. = FALSE)
    }
  } else {
    if (!is.numeric(ranks) || is.null(names(ranks)) || !is.null(dim(ranks))) {
      stop("'ranks' must be a numeric vector named with gene symbols.", call. = FALSE)
    }
    names(ranks) <- toupper(trimws(names(ranks)))
    ranks <- ranks[is.finite(ranks) & !is.na(names(ranks)) & nzchar(names(ranks))]
    if (!is.null(universe)) ranks <- ranks[names(ranks) %in% clean(universe)]
    if (anyDuplicated(names(ranks)) || length(unique(ranks)) < 2L) {
      stop("Use unique gene symbols and at least two distinct finite statistics.", call. = FALSE)
    }
  }
  if ((!is.null(ranks) || !is.null(genes)) &&
      (!is.numeric(min_size) || length(min_size) != 1L || !is.finite(min_size) ||
       min_size < 1 || min_size != trunc(min_size))) {
    stop("'min_size' must be a positive whole number.", call. = FALSE)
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
  raw_symbols <- unique(members$gene)
  reference_symbols <- toupper(trimws(raw_symbols))
  background <- if (!is.null(ranks)) names(ranks) else if (is.null(universe)) {
    clean(reference_symbols)
  } else {
    clean(universe)
  }
  if (!is.null(genes)) {
    ranks <- as.numeric(background %in% genes)
    if (length(unique(ranks)) < 2L) {
      stop("The supplied genes must cover part of the background.", call. = FALSE)
    }
  }

  gene_positions <- match(reference_symbols, background)[match(members$gene, raw_symbols)]
  covered <- !is.na(gene_positions)
  gene_positions <- gene_positions[covered]
  set_positions <- match(members$id[covered], ids)
  # Encode each integer (set, gene) pair without copying the membership table.
  pair_key <- set_positions + as.double(length(ids)) * (gene_positions - 1L)
  first <- !duplicated(pair_key)
  membership <- data.frame(set = set_positions[first], gene = gene_positions[first])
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

#' @rdname perturbContrast
#' @export
searchPerturbSeqr <- perturbContrast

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

  if (method == "binary") {
    scores <- ranks
  } else {
    gene_ranks <- rank(ranks, ties.method = "average")
    scores <- if (method == "standardized") {
      stats::qnorm((gene_ranks - 0.5) / length(ranks))
    } else {
      2 * (gene_ranks - 1) / (length(ranks) - 1) - 1
    }
  }
  if (method != "mean_rank") scores <- scores - mean(scores)
  totals <- rowsum(matrix(scores[gene], ncol = 1L), arm, reorder = FALSE)
  arm_mean <- numeric(length(ref_sets))
  observed <- as.integer(rownames(totals))
  arm_mean[observed] <- totals[, 1L] / size[observed]
  up_index <- up_index[eligible]
  down_index <- down_index[eligible]
  up_score <- arm_mean[up_index]
  down_score <- -arm_mean[down_index]
  score <- (up_score + down_score) / 2
  if (method != "mean_rank") {
    contrast_sd <- sqrt(stats::var(scores) * (1 / size[up_index] + 1 / size[down_index]))
    score <- (up_score + down_score) / contrast_sd
  }
  sign <- if (direction == "mimic") 1 else -1
  keep <- sign * score > 0
  if (method == "binary") {
    keep <- keep & if (direction == "mimic") up_score > 0 else down_score < 0
  } else if (require_both) {
    keep <- sign * up_score > 0 & sign * down_score > 0
  }
  result <- data.frame(signature = signatures[eligible], library = library,
                       score = score, up_score = up_score, down_score = down_score)
  result <- result[keep, , drop = FALSE]
  result[order(-sign * result$score, result$signature), , drop = FALSE]
}
