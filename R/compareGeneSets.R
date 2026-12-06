#' Compare membership in two gene set collections
#'
#' @param old,new Results from a geneset getter or \code{makeGeneSet()}.
#'   You can also supply tables with the set ID and gene ID as the first two
#'   columns. Use the same organism and gene ID type for both versions.
#' @param genes Optional vector of gene IDs to flag among the changes.
#' @param background Optional vector of measurable gene IDs. When supplied,
#'   membership counts and changes only include genes in this background.
#'
#' @details Sets match by exact set ID. Genes match by exact ID after conversion
#'   to text. Each set–gene pair counts once. Renamed set IDs appear as a
#'   removal and an addition. Only membership is compared.
#'
#' @return A list containing \code{summary}, with shared, added and removed
#'   member counts per set, and \code{members}, with one row per added or
#'   removed member. Supplying \code{genes} adds \code{added_hits} and
#'   \code{removed_hits} counts to the summary and a \code{hit} flag to the
#'   members table. The \code{annotation} attribute retains the metadata
#'   of both inputs when available.
#'
#' @examples
#' old <- data.frame(id = "ifn", gene = c("ISG15", "OAS1"))
#' new <- data.frame(id = "ifn", gene = c("ISG15", "MX1"))
#' changes <- compareGeneSets(old, new, genes = "MX1")
#' changes$summary
#' changes$members
#' @export
compareGeneSets <- function(old, new, genes = NULL, background = NULL) {
  if (!is.null(genes)) genes <- comparison_gene_ids(genes, "genes")
  if (!is.null(background)) background <- comparison_gene_ids(background, "background")

  old_sets <- comparison_membership(old, "old", background)
  new_sets <- comparison_membership(new, "new", background)
  ids <- sort(as.character(union(names(old_sets), names(new_sets))), method = "radix")
  old_sets <- old_sets[ids]
  new_sets <- new_sets[ids]

  added <- Map(setdiff, new_sets, old_sets)
  removed <- Map(setdiff, old_sets, new_sets)
  summary <- data.frame(id = ids, shared = lengths(old_sets) - lengths(removed),
                        added = lengths(added), removed = lengths(removed),
                        row.names = NULL)
  members <- rbind(
    data.frame(id = rep(ids, lengths(added)),
               gene = as.character(unlist(added, use.names = FALSE)),
               change = rep("added", sum(lengths(added)))),
    data.frame(id = rep(ids, lengths(removed)),
               gene = as.character(unlist(removed, use.names = FALSE)),
               change = rep("removed", sum(lengths(removed))))
  )
  if (!is.null(genes)) {
    summary$added_hits <- lengths(lapply(added, intersect, y = genes))
    summary$removed_hits <- lengths(lapply(removed, intersect, y = genes))
    members$hit <- members$gene %in% genes
  }

  result <- list(summary = summary, members = members)
  attr(result, "annotation") <- list(old = attr(old, "annotation", exact = TRUE),
                                     new = attr(new, "annotation", exact = TRUE))
  result
}

comparison_membership <- function(collection, label, background) {
  pairs <- if (is.data.frame(collection)) collection else if (is.list(collection)) {
    collection[["geneset"]]
  }
  if (!is.data.frame(pairs) || ncol(pairs) < 2L) {
    stop("Supply a gene set collection for '", label, "'.", call. = FALSE)
  }
  ids <- comparison_gene_ids(pairs[[1L]], paste(label, "set IDs"))
  genes <- comparison_gene_ids(pairs[[2L]], paste(label, "gene IDs"))
  sets <- split(genes, ids)
  if (is.null(background)) lapply(sets, unique) else lapply(sets, intersect, y = background)
}

comparison_gene_ids <- function(ids, label) {
  valid <- is.character(ids) || is.factor(ids) ||
    (is.numeric(ids) && !is.complex(ids) && all(is.finite(ids)))
  if (!valid || !is.null(dim(ids)) || anyNA(ids) || any(!nzchar(trimws(ids)))) {
    stop("Use non-blank text or finite numeric IDs for ", label, ".", call. = FALSE)
  }
  as.character(ids)
}

comparison_pathway_names <- function(sets, ids) {
  labels <- if (is.list(sets)) sets[["geneset_name"]]
  if (!is.data.frame(labels) || ncol(labels) < 2L) return(ids)
  display <- as.character(labels[[2L]][match(ids, as.character(labels[[1L]]))])
  missing <- is.na(display) | !nzchar(display)
  display[missing] <- ids[missing]
  display
}
