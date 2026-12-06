#' Rank pathways by the size of their measured changes
#'
#' Compare typical member effects, report coverage, and select representatives
#' from overlapping pathways for interpretation and plotting.
#'
#' @param data A full differential expression table with `gene` and numeric
#'   `effect` columns, or a named numeric vector of gene effects. Use one
#'   signed effect per gene on a common scale, such as log2 fold change.
#' @param sets A collection from a getter such as [getGO()] or [getKEGG()],
#'   from [makeGeneSet()], or a table with pathway and gene IDs in its first
#'   two columns. Match the gene ID system to `data`.
#' @param pathways Optional pathway IDs to rank, such as the `ID` column of
#'   an enrichment result. By default, rank all pathways in the collection.
#' @param min_genes Minimum number of measured members, by default 10.
#' @param min_coverage Minimum measured fraction of annotated members,
#'   by default 0.5.
#' @param overlap Measured-member Jaccard similarity at which to group
#'   pathways in the same direction, by default 0.5.
#'
#' @details `typical_change` is the median of the absolute effects among
#'   all measured members, including weak and unchanged genes. Pathways
#'   meeting the coverage requirements are ranked by this value. Ties favor
#'   higher coverage, more measured genes, and then the pathway ID.
#'
#'   If at least two thirds of measured effects have the same nonzero sign,
#'   that sign determines the direction. Direction is undetermined otherwise.
#'   In rank order, a pathway with a positive typical change can represent
#'   lower-ranked pathways with the same direction and sufficient overlap.
#'   Jaccard similarity is the size of the measured-member intersection
#'   divided by the size of their union.
#'
#'   Supply all tested genes, including those with small effects. The ranking
#'   describes member-level changes. Use the original enrichment results for
#'   statistical significance and [traceGeneSet()] for individual effects.
#'
#' @return A data frame of pathways with effect size, direction, measured
#'   and total member counts. A missing `rank` indicates insufficient
#'   coverage. `represented_by` gives the pathway ID that represents a
#'   lower-ranked pathway. The `background_change` attribute records the
#'   median absolute effect across all finite input effects.
#' @examples
#' sets <- makeGeneSet(data.frame(
#'   id = rep(c("IFN", "stress"), each = 2),
#'   gene = c("MX1", "ISG15", "ISG15", "HSPB1")
#' ))
#' effects <- c(MX1 = 1.4, ISG15 = 0.8, HSPB1 = -0.3)
#' rankPathways(effects, sets, min_genes = 2)
#' @md
#' @export
rankPathways <- function(data, sets, pathways = NULL, min_genes = 10L,
                         min_coverage = 0.5, overlap = 0.5) {
  if (is.data.frame(data) && all(c("gene", "effect") %in% names(data))) {
    data <- stats::setNames(data$effect, as.character(data$gene))
  }
  if (!is.numeric(data) || is.complex(data) || !is.null(dim(data)) ||
      is.null(names(data))) {
    stop("Supply named numeric effects or a table with 'gene' and 'effect' columns.",
         call. = FALSE)
  }
  ids <- comparison_gene_ids(names(data), "data gene IDs")
  if (anyDuplicated(ids)) stop("Supply one effect per gene.", call. = FALSE)
  data <- data[is.finite(data)]
  if (!length(data)) stop("Supply at least one finite effect.", call. = FALSE)
  if (!is.numeric(min_genes) || length(min_genes) != 1L || !is.finite(min_genes) ||
      min_genes < 1 || min_genes != floor(min_genes)) {
    stop("'min_genes' must be a positive whole number.", call. = FALSE)
  }
  if (!is.numeric(min_coverage) || length(min_coverage) != 1L ||
      !is.finite(min_coverage) || min_coverage < 0 || min_coverage > 1) {
    stop("'min_coverage' must be between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(overlap) || length(overlap) != 1L || !is.finite(overlap) ||
      overlap <= 0 || overlap > 1) {
    stop("'overlap' must be greater than 0 and at most 1.", call. = FALSE)
  }

  groups <- comparison_membership(sets, "sets", NULL)
  if (!is.null(pathways)) {
    pathways <- unique(comparison_gene_ids(pathways, "pathways"))
    missing <- setdiff(pathways, names(groups))
    if (length(missing)) stop("Pathway not found: ", missing[1L], call. = FALSE)
    groups <- groups[pathways]
  }
  if (!length(groups)) stop("Supply at least one pathway to rank.", call. = FALSE)

  index <- match(unlist(groups, use.names = FALSE), names(data))
  observed <- lapply(utils::relist(index, groups), function(indices) indices[!is.na(indices)])
  values <- lapply(observed, function(indices) unname(data[indices]))
  measured <- lengths(values)
  members <- lengths(groups)
  coverage <- measured / members
  magnitude <- vapply(values, function(effects) stats::median(abs(effects)), numeric(1))
  direction <- vapply(values, function(effects) {
    if (!length(effects)) return(NA_character_)
    if (mean(effects > 0) >= 2 / 3) return("Up")
    if (mean(effects < 0) >= 2 / 3) return("Down")
    "Undetermined"
  }, character(1))
  eligible <- measured >= min_genes & coverage >= min_coverage
  priority <- order(!eligible, -magnitude, -coverage, -measured, names(groups), method = "radix")
  pathway_ids <- names(groups)
  representatives <- pathway_representatives(observed, direction, measured,
                                               priority[eligible[priority] & magnitude[priority] > 0],
                                               overlap)
  ranks <- rep(NA_integer_, length(groups))
  ranks[priority[eligible[priority]]] <- seq_len(sum(eligible))
  out <- data.frame(rank = ranks, id = pathway_ids,
                    name = comparison_pathway_names(sets, pathway_ids),
                    typical_change = unname(magnitude), direction = unname(direction),
                    measured = unname(measured), members = unname(members),
                    represented_by = representatives, row.names = NULL)
  out <- out[priority, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "background_change") <- stats::median(abs(data))
  attr(out, "annotation") <- attr(sets, "annotation", exact = TRUE)
  out
}

pathway_representatives <- function(observed, direction, measured, priority, overlap) {
  represented_by <- rep(NA_character_, length(observed))
  if (!length(priority)) return(represented_by)
  matching <- split(rep.int(priority, measured[priority]),
                    unlist(observed[priority], use.names = FALSE))
  position <- match(seq_along(observed), priority)
  for (i in priority) {
    if (!is.na(represented_by[i])) next
    shared <- tabulate(unlist(matching[as.character(observed[[i]])], use.names = FALSE),
                       nbins = length(observed))
    candidates <- which(shared > 0L & position > position[i] &
                          direction == direction[i] & is.na(represented_by))
    similarity <- shared[candidates] / (measured[i] + measured[candidates] - shared[candidates])
    represented_by[candidates[similarity >= overlap]] <- names(observed)[i]
  }
  represented_by
}
