# Initial design by Claude Painter. Run with the six-row source CSV.
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
terms <- read.csv(args[1])
terms <- terms[order(terms$p.adjust), ]
terms$score <- -log10(terms$p.adjust)
terms$term <- factor(terms$GO, levels = rev(terms$GO))
labels <- vapply(terms$Description, function(label) {
  paste(strwrap(label, width = 32), collapse = "\n")
}, character(1))
names(labels) <- terms$GO

family <- "Helvetica"
plot <- ggplot(terms, aes(FoldEnrich, term)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.38, colour = "#969FA7") +
  geom_point(aes(size = Count, fill = score), shape = 21, colour = "white", stroke = 0.4) +
  scale_y_discrete(labels = labels) +
  scale_x_continuous(breaks = 1:6, limits = c(0.65, 6.2), expand = expansion(mult = 0)) +
  scale_size_area(max_size = 6.3, limits = c(0, max(terms$Count)),
                  breaks = c(25, 50, 100), name = "Selected genes") +
  scale_fill_gradientn(colours = c("#8EBDB8", "#3D8C88", "#27627A", "#173954"),
                       breaks = c(9, 11, 13), name = "-log10 adjusted P") +
  guides(size = guide_legend(order = 1, override.aes = list(fill = "#53747D")),
         fill = guide_colourbar(order = 2, barwidth = grid::unit(26, "mm"),
                                barheight = grid::unit(3, "mm"))) +
  labs(x = "Fold enrichment", y = NULL) +
  theme_minimal(base_size = 10, base_family = family) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "#EDF1F3", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    axis.line.x = element_line(colour = "#7A8994", linewidth = 0.35),
    axis.text = element_text(colour = "#273746"),
    axis.text.y = element_text(lineheight = 0.94, margin = margin(r = 9)),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.spacing.x = grid::unit(6, "mm"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 9),
    plot.margin = margin(4, 5, 3, 4, "mm")
  )

dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
output <- file.path(args[2], "lingula-ora")
ggsave(paste0(output, ".svg"), plot, width = 183, height = 100, units = "mm",
       device = svglite::svglite, bg = "white")
ggsave(paste0(output, ".pdf"), plot, width = 183, height = 100, units = "mm",
       device = grDevices::pdf, family = family, useDingbats = FALSE, bg = "white")
if (identical(Sys.getenv("GENESET_FIGURE_PREVIEW"), "1")) {
  ggsave(paste0(output, "-preview.png"), plot, width = 183, height = 100, units = "mm",
         device = ragg::agg_png, dpi = 102, bg = "white")
}
