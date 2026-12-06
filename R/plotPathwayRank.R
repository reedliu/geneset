#' Plot representative pathways by effect size
#'
#' @param ranking A result from [rankPathways()].
#' @param top Maximum number of representative pathways to show.
#' @param effect_label Axis label for the effect scale, such as
#'   `"Median absolute log2 fold change"`.
#'
#' @details Points show the median absolute member effect in rank order.
#'   Color and shape indicate direction. Fractions beside pathway names
#'   show the measured and total members. The dashed line shows the median
#'   absolute effect across all tested genes supplied to [rankPathways()].
#'
#' @return An editable ggplot object.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   sets <- data.frame(id = rep(c("IFN", "stress"), each = 2),
#'                      gene = c("MX1", "ISG15", "ISG15", "HSPB1"))
#'   effects <- c(MX1 = 1.4, ISG15 = 0.8, HSPB1 = -0.3)
#'   plotPathwayRank(rankPathways(effects, sets, min_genes = 2))
#' }
#' @md
#' @export
plotPathwayRank <- function(ranking, top = 10L,
                            effect_label = "Median absolute gene effect") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install 'ggplot2' to plot pathway ranks.", call. = FALSE)
  }
  columns <- c("rank", "name", "typical_change", "direction", "measured",
               "members", "represented_by")
  if (!is.data.frame(ranking) || !all(columns %in% names(ranking))) {
    stop("Supply the result of rankPathways().", call. = FALSE)
  }
  if (!is.numeric(top) || length(top) != 1L || !is.finite(top) ||
      top < 1 || top != floor(top)) {
    stop("'top' must be a positive whole number.", call. = FALSE)
  }

  keep <- !is.na(ranking$rank) & ranking$typical_change > 0 & is.na(ranking$represented_by)
  points <- ranking[keep, , drop = FALSE]
  points <- utils::head(points[order(points$rank), , drop = FALSE], top)
  if (!nrow(points)) stop("No representative pathways with nonzero change to plot.", call. = FALSE)
  points$label <- factor(points$rank, levels = rev(points$rank))
  wrapped <- vapply(strwrap(points$name, width = 39L, simplify = FALSE),
                    paste, character(1), collapse = "\n")
  labels <- stats::setNames(paste0(wrapped, "  (", points$measured, "/", points$members, ")"),
                            points$rank)
  label <- typical_change <- direction <- NULL
  chart <- ggplot2::ggplot(points, ggplot2::aes(x = typical_change, y = label))
  background <- attr(ranking, "background_change", exact = TRUE)
  if (length(background) == 1L && is.finite(background)) {
    chart <- chart + ggplot2::geom_vline(xintercept = background, linetype = "dashed",
                                        color = "grey50", linewidth = 0.4)
  }

  chart +
    ggplot2::geom_point(ggplot2::aes(color = direction, shape = direction), size = 3) +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::expand_limits(x = 0) +
    ggplot2::scale_color_manual(values = c(Down = "#0072B2", Up = "#D55E00",
                                           Undetermined = "#666666")) +
    ggplot2::scale_shape_manual(values = c(Down = 25, Up = 24, Undetermined = 16)) +
    ggplot2::labs(x = effect_label, y = NULL, color = "Direction", shape = "Direction",
                  caption = "Measured / annotated members in parentheses.\nDashed line shows the median across tested genes.") +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "top", panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank())
}
