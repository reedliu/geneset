library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
analysis <- readRDS(args[[1L]])
output <- args[[2L]]
dir.create(output, recursive = TRUE, showWarnings = FALSE)

ink <- "#243245"
muted <- "#607287"
accent <- "#007E83"
warm <- "#B74F28"
grDevices::pdfFonts(Arial = grDevices::pdfFonts("Helvetica")[[1L]])

theme_set(
  theme_classic(base_size = 9, base_family = "Arial") +
    theme(
      text = element_text(colour = ink),
      axis.text = element_text(colour = ink, size = 8.5),
      axis.line = element_line(colour = muted, linewidth = 0.32),
      axis.ticks = element_line(colour = muted, linewidth = 0.32),
      plot.margin = margin(t = 12, r = 14, b = 9, l = 9)
    )
)

focus <- "WP466"
ora <- head(analysis$ora[order(analysis$ora$p.adjust), ], 8L)
ora$selected <- ora$ID == focus
ora$label <- vapply(ora$Description, function(label) {
  paste(strwrap(label, width = 39), collapse = "\n")
}, character(1))
ora$label <- factor(ora$label, levels = rev(ora$label))

ora_plot <- ggplot(ora, aes(y = label, colour = selected)) +
  geom_vline(xintercept = 1, colour = "#A9B4BE", linewidth = 0.35, linetype = "dashed") +
  geom_segment(aes(x = 1, xend = FoldEnrich, yend = label), linewidth = 0.55) +
  geom_point(aes(x = FoldEnrich, shape = selected), size = 2.5) +
  geom_text(aes(x = 19.35, label = Count), family = "Arial", size = 8, size.unit = "pt") +
  annotate("text", x = 19.35, y = 8.74, label = "Hits", colour = ink, family = "Arial",
           size = 8, size.unit = "pt", fontface = "bold") +
  scale_x_continuous(breaks = c(1, 5, 10, 15), limits = c(0.6, 20.5), expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(0.53, 0.96))) +
  scale_colour_manual(values = c("FALSE" = muted, "TRUE" = accent), guide = "none") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 18), guide = "none") +
  labs(x = "Fold enrichment", y = NULL) +
  theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#E5EBEE", linewidth = 0.26))

gsea <- analysis$gsea
members <- unique(as.character(subset(analysis$pathways$geneset, id == focus)$gene))
ranking <- sort(stats::setNames(gsea$genelist$logfc, gsea$genelist$ID), decreasing = TRUE)
score <- fgsea::plotEnrichmentData(members, ranking, gseaParam = gsea$exponent$exponent)
cdk2 <- match("1017", names(ranking))
minimum <- score$curve[which.min(score$curve$ES), ]
result <- subset(gsea$gsea_df, ID == focus)

gsea_plot <- ggplot(score$curve, aes(rank, ES)) +
  geom_hline(yintercept = 0, colour = "#A9B4BE", linewidth = 0.35, linetype = "dashed") +
  geom_line(colour = accent, linewidth = 0.85) +
  geom_point(data = minimum, colour = accent, size = 2.1) +
  geom_segment(data = score$ticks, aes(x = rank, xend = rank),
               y = -0.94, yend = -0.985, inherit.aes = FALSE,
               colour = "#486176", linewidth = 0.36) +
  annotate("point", x = cdk2, y = -1.022, colour = warm, size = 2.35, shape = 17) +
  annotate("text", x = cdk2 - 360, y = -1.023, label = "CDK2", hjust = 1,
           colour = warm, family = "Arial", size = 8, size.unit = "pt") +
  annotate("text", x = 480, y = -0.966, label = "Pathway members", hjust = 0,
           colour = muted, family = "Arial", size = 8, size.unit = "pt") +
  annotate("text", x = length(ranking) * 0.97, y = -0.11,
           label = sprintf("NES %.2f", result$NES), hjust = 1, colour = accent,
           family = "Arial", fontface = "bold", size = 10, size.unit = "pt") +
  scale_x_continuous(breaks = c(0, 5000, 10000, 15000, length(ranking)),
                     labels = scales::label_comma(), expand = expansion(mult = c(0, 0.025))) +
  scale_y_continuous(breaks = c(0, -0.2, -0.4, -0.6, -0.8), limits = c(-1.065, 0.065),
                     expand = c(0, 0)) +
  labs(x = "Gene rank (highest to lowest t statistic)", y = "Running enrichment score") +
  theme(panel.grid.major.y = element_line(colour = "#E5EBEE", linewidth = 0.26))

save_figure <- function(plot, name, width_mm, height_mm) {
  file <- file.path(output, name)
  ggsave(paste0(file, ".svg"), plot, width = width_mm, height = height_mm,
         units = "mm", device = svglite::svglite, bg = "white")
  ggsave(paste0(file, ".pdf"), plot, width = width_mm, height = height_mm,
         units = "mm", device = grDevices::pdf, family = "Arial", useDingbats = FALSE, bg = "white")
  ggsave(paste0(file, ".png"), plot, width = width_mm, height = height_mm,
         units = "mm", device = ragg::agg_png, dpi = 300, bg = "white")
  ggsave(paste0(file, ".tiff"), plot, width = width_mm, height = height_mm,
         units = "mm", device = ragg::agg_tiff, dpi = 600, compression = "lzw", bg = "white")
}

save_figure(ora_plot, "ora-pathways", 183, 88)
save_figure(gsea_plot, "gsea-dna-replication", 183, 93)

utils::write.csv(ora[c("ID", "Description", "Count", "BgRatio", "FoldEnrich", "p.adjust")],
                 file.path(output, "ora-source.csv"), row.names = FALSE)
utils::write.csv(data.frame(rank = seq_along(ranking), gene = names(ranking), t = unname(ranking),
                            member = names(ranking) %in% members),
                 file.path(output, "gsea-ranks.csv"), row.names = FALSE)
utils::write.csv(score$curve, file.path(output, "gsea-curve.csv"), row.names = FALSE)
