#!/usr/bin/env Rscript
# Layout drafted with Claude Painter and reviewed against the six source rows.
# Usage: Rscript plot-lingula-ora.R INPUT_CSV OUTPUT_DIR
suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
input <- args[1]
outdir <- args[2]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

terms <- read.csv(input, check.names = FALSE, stringsAsFactors = FALSE)
terms <- terms[order(terms$p.adjust), ]
n <- nrow(terms)

# Figure coordinates are in millimetres.
width_mm <- 183
height_mm <- 108
xmap <- function(fold) 74 + (fold - 1) * 12.7
x_lab <- 5
x_hits <- 153
x_p <- 179
y_rows <- 77 - (seq_len(n) - 1) * 11
y_axis <- 15

ink <- "#243746"
grey <- "#506372"
hair <- "#CDD9DE"
bluegray <- "#607789"
teal <- "#00766E"

focus <- terms$GO == "GO:0006260"
terms$y <- y_rows
terms$col <- ifelse(focus, teal, bluegray)
terms$shape <- ifelse(focus, 23, 21)
terms$face <- ifelse(focus, "bold", "plain")
terms$x <- xmap(terms$FoldEnrich)
terms$lab <- vapply(terms$Description, function(s) paste(strwrap(s, width = 37), collapse = "\n"), "")

# adjusted P as plotmath (live text): m x 10^e
s <- sprintf("%.2e", terms$p.adjust)
mantissa <- sub("e.*", "", s)
exponent <- as.integer(sub(".*e", "", s))
terms$ptxt <- sprintf("%s %%*%% 10^%d", mantissa, exponent)
terms$hits <- as.character(terms$Count)

pt <- function(x) x / .pt
fam <- "Helvetica"
ticks <- data.frame(v = 1:6, x = xmap(1:6))
top <- y_rows[1] + 8.5

plot <- ggplot() +
  annotate("rect", xmin = 2.5, xmax = width_mm - 2.5,
           ymin = terms$y[focus] - 4.15, ymax = terms$y[focus] + 4.15,
           fill = "#EDF5F2") +
  # reference at fold enrichment 1
  annotate("segment", x = xmap(1), xend = xmap(1), y = y_axis, yend = top - 1,
           colour = "#8A96A5", linewidth = 0.35, linetype = "dashed") +
  # lollipop stems from 1
  geom_segment(data = terms, aes(x = xmap(1), xend = x, y = y, yend = y, colour = col),
               linewidth = 0.62, lineend = "round") +
  geom_point(data = terms, aes(x = x, y = y, shape = shape, fill = col, colour = col),
             size = 3.05, stroke = 0.22) +
  # left labels
  geom_text(data = terms, aes(x = x_lab, y = y, label = lab, fontface = face),
            hjust = 0, vjust = 0.5, size = pt(9.5), lineheight = 0.95,
            family = fam, colour = ink) +
  # right columns
  geom_text(data = terms, aes(x = x_hits, y = y, label = hits, fontface = face),
            hjust = 1, size = pt(9.5), family = fam, colour = ink) +
  geom_text(data = terms, aes(x = x_p, y = y, label = ptxt), parse = TRUE,
            hjust = 1, size = pt(11), family = fam, colour = ink) +
  # headers and hairline rules
  annotate("text", x = x_lab, y = top, label = "GO biological process", hjust = 0,
           fontface = "bold", size = pt(9.5), family = fam, colour = ink) +
  annotate("text", x = x_hits, y = top, label = "Hits", hjust = 1,
           fontface = "bold", size = pt(9.5), family = fam, colour = ink) +
  annotate("text", x = x_p, y = top, label = "Adjusted P", hjust = 1,
           fontface = "bold", size = pt(9.5), family = fam, colour = ink) +
  annotate("segment", x = x_lab, xend = width_mm - 4, y = top - 3.6, yend = top - 3.6,
           colour = hair, linewidth = 0.3) +
  annotate("text", x = x_lab, y = 101.8, hjust = 0, size = pt(13.6),
           family = fam, colour = ink, fontface = "bold",
           label = "GO enrichment among downregulated features") +
  annotate("text", x = x_lab, y = 94.2, hjust = 0, size = pt(9.8), family = fam,
           colour = grey, label = "Lingula anatina v3.0", fontface = "italic") +
  # local linear axis
  annotate("segment", x = xmap(1), xend = xmap(6), y = y_axis, yend = y_axis,
           colour = grey, linewidth = 0.35) +
  geom_segment(data = ticks, aes(x = x, xend = x, y = y_axis, yend = y_axis - 1.4),
               colour = grey, linewidth = 0.35) +
  geom_text(data = ticks, aes(x = x, y = y_axis - 4.2, label = v), size = pt(9),
            family = fam, colour = grey) +
  annotate("text", x = (xmap(1) + xmap(6)) / 2, y = 4.5, label = "Fold enrichment",
           size = pt(9.5), family = fam, colour = ink) +
  scale_colour_identity() + scale_fill_identity() + scale_shape_identity() +
  scale_x_continuous(limits = c(0, width_mm), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, height_mm), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(0, 0, 0, 0))

stem <- file.path(outdir, "lingula-ora")
ggsave(paste0(stem, ".svg"), plot, device = svglite::svglite,
       width = width_mm, height = height_mm, units = "mm", bg = "white")
ggsave(paste0(stem, ".pdf"), plot, device = grDevices::pdf,
       width = width_mm, height = height_mm, units = "mm",
       family = fam, bg = "white", useDingbats = FALSE)
ggsave(paste0(stem, ".tiff"), plot, device = ragg::agg_tiff,
       width = width_mm, height = height_mm, units = "mm",
       dpi = 600, compression = "lzw", bg = "white")
if (identical(Sys.getenv("GENESET_FIGURE_PREVIEW"), "1")) {
  ggsave(paste0(stem, "-preview.png"), plot, device = ragg::agg_png,
         width = width_mm, height = height_mm, units = "mm", dpi = 102, bg = "white")
}
