#' Check identifier coverage before enrichment
#'
#' @param sets A geneset result or the list returned by \code{buildGO()}.
#' @param genes Character or finite numeric identifiers submitted for enrichment.
#' @param background Optional identifiers eligible for selection in the experiment.
#'   Use the same identifier type as \code{genes} and the annotation.
#' @param details Set to \code{TRUE} to return individual IDs and all counts.
#' @return One row per annotation and input group with the number of unique IDs,
#'   the number matched, and their fraction. The table includes the expected
#'   \code{id_type} when known and \code{n_outside_background} when a
#'   background is supplied. With \code{details = TRUE}, it also includes
#'   \code{unmatched} and \code{outside_background} ID lists and the number
#'   of foreground IDs in both the annotation and background
#'   (\code{matched_in_background}).
#' @details Matching uses unique, case-sensitive strings. Numeric inputs are
#'   converted to character. Keep identifiers with leading zeros as character.
#'   Valid identifiers can be absent from a particular annotation collection.
#' @export
annotationCoverage <- function(sets, genes, background = NULL, details = FALSE) {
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
  inputs[] <- lapply(names(inputs), function(group) {
    ids <- inputs[[group]]
    if (is.numeric(ids) && !is.complex(ids) && is.null(dim(ids)) && all(is.finite(ids))) {
      ids <- as.character(ids)
    }
    if (!is.character(ids) || !is.null(dim(ids)) || anyNA(ids) || any(!nzchar(trimws(ids)))) {
      stop("Use non-blank character or finite numeric identifiers for ", group, ".", call. = FALSE)
    }
    unique(ids)
  })
  outside <- if (!is.null(inputs$background)) setdiff(inputs$genes, inputs$background)

  rows <- lapply(seq_along(sets), function(i) {
    collection <- sets[[i]]
    available <- unique(as.character(collection$geneset[[2L]]))
    id_type <- attr(collection, "annotation", exact = TRUE)$id_type
    if (is.null(id_type)) id_type <- NA_character_
    do.call(rbind, lapply(names(inputs), function(group) {
      ids <- inputs[[group]]
      unmatched <- setdiff(ids, available)
      matched <- length(ids) - length(unmatched)
      check_background <- group == "genes" && !is.null(outside)
      data.frame(annotation = names(sets)[i], input = group, total = length(ids), matched = matched,
                 fraction = if (length(ids)) matched / length(ids) else NA_real_,
                 unmatched = I(list(unmatched)), id_type = id_type,
                 n_outside_background = if (check_background) length(outside) else NA_integer_,
                 matched_in_background = if (check_background) {
                   sum(ids %in% available & ids %in% inputs$background)
                 } else NA_integer_,
                 outside_background = I(list(if (check_background) outside)))
    }))
  })
  result <- do.call(rbind, rows)
  if (isTRUE(details)) return(result)

  columns <- c(if (length(sets) > 1L) "annotation",
               if (length(inputs) > 1L) "input",
               if (any(!is.na(result$id_type))) "id_type",
               "total", "matched", "fraction",
               if (!is.null(background)) "n_outside_background")
  result[columns]
}
