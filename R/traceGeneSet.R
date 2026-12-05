#' Trace pathway genes across conditions
#'
#' Find the members of one pathway or compare two pathways. Supply your own
#' gene list or effects to see which members you measured and how they changed.
#'
#' @param sets A collection from a getter like \code{getGO()}, from
#'   \code{makeGeneSet()}, or a table with pathway and gene IDs in the first
#'   two columns.
#' @param pathways One or two pathway IDs or exact names. Use IDs when a
#'   name is shared by multiple pathways.
#' @param data Optional gene IDs, a named numeric vector of gene effects,
#'   or a data frame with \code{gene} and numeric \code{effect} columns
#'   and an optional \code{condition} column. Use one row per gene per
#'   condition. Supply effects on the same scale when comparing conditions.
#' @param background Optional IDs of measurable genes for a gene list.
#'   Use the same gene ID system as the collection and your input data.
#'
#' @details For two pathways, the output shows the members unique to each
#'   pathway and the members they share. Membership is determined before
#'   matching the input data. For gene lists, \code{hits} counts the genes
#'   in the list. When a background is supplied, hits are counted within
#'   that background and \code{in_list} is missing for genes outside it.
#'   With effects, coverage counts finite measurements and the median uses
#'   those measurements. Unmeasured members remain in the gene table.
#'
#' @return A list with \code{summary} (member counts and a readout per
#'   pathway group and condition) and \code{genes} (one row per gene per
#'   condition). The \code{pathways} attribute links IDs to names.
#'   The \code{annotation} attribute retains available collection metadata.
#'
#' @examples
#' members <- data.frame(id = c("IFN", "IFN", "stress", "stress"),
#'                       gene = c("MX1", "ISG15", "ISG15", "HSPB1"))
#' sets <- makeGeneSet(members)
#' effects <- c(MX1 = 1.4, ISG15 = 0.8, HSPB1 = -0.3)
#' traced <- traceGeneSet(sets, c("IFN", "stress"), effects)
#' traced$summary
#' traced$genes
#' @export
traceGeneSet <- function(sets, pathways, data = NULL, background = NULL) {
  pathways <- comparison_gene_ids(pathways, "pathways")
  if (!length(pathways) || length(pathways) > 2L) {
    stop("Supply one or two pathways.", call. = FALSE)
  }
  pairs <- if (is.data.frame(sets)) sets else if (is.list(sets)) sets[["geneset"]]
  if (!is.data.frame(pairs) || ncol(pairs) < 2L) {
    stop("Supply a gene set collection for 'sets'.", call. = FALSE)
  }
  labels <- if (is.list(sets)) sets[["geneset_name"]]
  ids <- unique(as.character(pairs[[1L]]))
  selected <- vapply(pathways, function(pathway) {
    if (pathway %in% ids) return(pathway)
    if (is.data.frame(labels) && ncol(labels) >= 2L) {
      matches <- unique(as.character(labels[[1L]][which(labels[[2L]] == pathway)]))
      matches <- intersect(matches, ids)
      if (length(matches) == 1L) return(matches)
      if (length(matches) > 1L) {
        stop("Multiple pathways named '", pathway, "'. Use a pathway ID.", call. = FALSE)
      }
    }
    stop("Pathway not found: ", pathway, call. = FALSE)
  }, character(1), USE.NAMES = FALSE)
  if (anyDuplicated(selected)) stop("Choose two different pathways.", call. = FALSE)

  membership <- comparison_membership(
    pairs[as.character(pairs[[1L]]) %in% selected, , drop = FALSE], "sets", NULL
  )
  groups <- membership[selected]
  if (length(groups) == 2L) {
    shared <- intersect(groups[[1L]], groups[[2L]])
    groups <- stats::setNames(list(setdiff(groups[[1L]], shared), shared,
                                   setdiff(groups[[2L]], shared)),
                              c(selected[1L], paste(selected, collapse = " + "), selected[2L]))
  }

  genes <- data.frame(pathway = rep(names(groups), lengths(groups)),
                      gene = as.character(unlist(groups, use.names = FALSE)))
  counts <- data.frame(pathway = names(groups), members = lengths(groups),
                       row.names = NULL)
  if (is.numeric(data) && is.null(dim(data)) && !is.null(names(data))) {
    data <- data.frame(gene = names(data), effect = unname(data))
  }
  if (is.data.frame(data)) {
    traced <- trace_gene_effects(data, genes, counts)
  } else {
    traced <- list(summary = counts, genes = genes)
    if (!is.null(data)) {
      input <- comparison_gene_ids(data, "data")
      hit <- genes$gene %in% input
      traced$summary$measured <- NA_integer_
      if (!is.null(background)) {
        measurable <- genes$gene %in% comparison_gene_ids(background, "background")
        hit[!measurable] <- NA
        traced$summary$measured <- vapply(groups, function(group) {
          sum(group %in% background)
        }, integer(1), USE.NAMES = FALSE)
      }
      traced$genes$in_list <- hit
      traced$summary$hits <- vapply(names(groups), function(pathway) {
        sum(hit[genes$pathway == pathway], na.rm = TRUE)
      }, integer(1), USE.NAMES = FALSE)
    }
  }

  pathway_names <- if (is.data.frame(labels) && ncol(labels) >= 2L)
    as.character(labels[[2L]][match(selected, as.character(labels[[1L]]))]) else selected
  pathway_names[is.na(pathway_names) | !nzchar(pathway_names)] <-
    selected[is.na(pathway_names) | !nzchar(pathway_names)]
  attr(traced, "pathways") <- data.frame(id = selected, name = pathway_names)
  attr(traced, "annotation") <- attr(sets, "annotation", exact = TRUE)
  traced
}

trace_gene_effects <- function(data, genes, counts) {
  if (!all(c("gene", "effect") %in% names(data)) || !is.numeric(data$effect) ||
      is.complex(data$effect) || !is.null(dim(data$effect))) {
    stop("Use a table with 'gene' and numeric 'effect' columns.", call. = FALSE)
  }
  data$gene <- comparison_gene_ids(data$gene, "data gene IDs")
  grouped <- "condition" %in% names(data)
  if (grouped && !nrow(data)) stop("Supply at least one condition.", call. = FALSE)
  conditions <- if (grouped) comparison_gene_ids(data$condition, "condition") else
    rep("", nrow(data))
  if (anyDuplicated(data.frame(condition = conditions, gene = data$gene))) {
    stop("Use one effect per gene per condition.", call. = FALSE)
  }
  data$effect[!is.finite(data$effect)] <- NA_real_

  contexts <- if (grouped) unique(conditions) else ""
  result <- lapply(contexts, function(context) {
    rows <- data[conditions == context, , drop = FALSE]
    effects <- rows$effect[match(genes$gene, rows$gene)]
    measured <- split(effects, factor(genes$pathway, levels = counts$pathway))
    summary <- counts
    summary$measured <- vapply(measured, function(values) sum(!is.na(values)),
                               integer(1), USE.NAMES = FALSE)
    summary$median_effect <- vapply(measured, stats::median, numeric(1), na.rm = TRUE,
                                    USE.NAMES = FALSE)
    detail <- transform(genes, effect = effects)
    if (grouped) {
      summary <- cbind(condition = context, summary)
      detail <- cbind(condition = context, detail)
    }
    list(summary = summary, genes = detail)
  })
  list(summary = do.call(rbind, lapply(result, `[[`, "summary")),
       genes = do.call(rbind, lapply(result, `[[`, "genes")))
}
