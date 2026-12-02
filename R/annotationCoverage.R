#' Check identifier coverage before enrichment
#'
#' @param sets A geneset result or the list returned by [buildGO()].
#' @param genes Identifiers submitted for enrichment.
#' @param background Optional identifiers tested in the experiment.
#' @return One row per annotation and input group with counts of unique input
#'   and matching IDs, their fraction, and a list column of unmatched IDs.
#' @export
annotationCoverage <- function(sets, genes, background = NULL) {
  if (is.list(sets) && is.data.frame(sets$geneset)) {
    sets <- stats::setNames(list(sets), if (is.null(sets$type)) "geneset" else sets$type)
  }
  if (!is.list(sets) || !length(sets) || is.null(names(sets)) ||
      !all(vapply(sets, function(x) is.list(x) && is.data.frame(x$geneset) &&
                  ncol(x$geneset) >= 2L, logical(1)))) {
    stop("Supply a geneset result or the list returned by buildGO().", call. = FALSE)
  }
  inputs <- list(genes = genes)
  if (!is.null(background)) inputs$background <- background
  rows <- lapply(names(sets), function(ontology) {
    available <- unique(as.character(sets[[ontology]]$geneset[[2L]]))
    do.call(rbind, lapply(names(inputs), function(group) {
      ids <- inputs[[group]]
      if (!is.character(ids) || anyNA(ids) || any(!nzchar(ids))) {
        stop("Use non-missing character identifiers for ", group, ".", call. = FALSE)
      }
      ids <- unique(ids)
      unmatched <- setdiff(ids, available)
      matched <- length(ids) - length(unmatched)
      data.frame(annotation = ontology, input = group, total = length(ids), matched = matched,
                 fraction = if (length(ids)) matched / length(ids) else NA_real_,
                 unmatched = I(list(unmatched)))
    }))
  })
  do.call(rbind, rows)
}
