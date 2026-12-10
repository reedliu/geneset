#!/usr/bin/env Rscript
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Provide the coverage CSV and the output folder.", call. = FALSE)
in_csv <- args[1]
out_dir <- args[2]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#--- GO coverage ---#
coverage <- read.csv(in_csv, stringsAsFactors = FALSE, check.names = FALSE, strip.white = TRUE)
ref_n <- coverage$Reference[1]
coverage$pct <- 100 * coverage$Proteins / coverage$Reference
coverage$ylab <- paste0(coverage$Ontology, " (", coverage$Code, ")")
coverage$ylab <- factor(coverage$ylab, levels = rev(coverage$ylab))
coverage$label <- sprintf("%s (%.1f%%)", format(coverage$Proteins, big.mark = ",", scientific = FALSE, trim = TRUE),
                   coverage$pct)
ref_txt <- format(ref_n, big.mark = ",", scientific = FALSE, trim = TRUE)

teal <- "#1F7A78"
charcoal <- "#28373C"
grey_ref <- "#E7EBEC"
base_pt <- 9
fam <- "Helvetica"

xlab_expr <- bquote("Share of the " * .(ref_txt) * " proteins in the " *
                      italic("Lingula anatina") * " v3.0 reference (%)")

bh <- 0.40
coverage_plot <- ggplot(coverage) +
  geom_rect(aes(xmin = 0, xmax = 100, ymin = as.numeric(ylab) - bh, ymax = as.numeric(ylab) + bh),
            fill = grey_ref, colour = NA) +
  geom_rect(aes(xmin = 0, xmax = pct, ymin = as.numeric(ylab) - bh, ymax = as.numeric(ylab) + bh),
            fill = teal, colour = NA) +
  geom_text(aes(x = 103, y = as.numeric(ylab), label = label), hjust = 0, vjust = 0.5,
            family = fam, colour = charcoal, size = base_pt / .pt) +
  scale_x_continuous(breaks = seq(0, 100, 25),
                     labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_len(nrow(coverage)), labels = levels(coverage$ylab),
                     limits = c(0.4, nrow(coverage) + 0.6), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 100), clip = "off") +
  labs(x = xlab_expr, y = NULL) +
  theme_minimal(base_size = base_pt, base_family = fam) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.line.x = element_line(colour = charcoal, linewidth = 0.35),
    axis.ticks.x = element_line(colour = charcoal, linewidth = 0.35),
    axis.ticks.length.x = grid::unit(1.5, "mm"),
    axis.text = element_text(colour = charcoal, size = base_pt),
    axis.text.y = element_text(colour = charcoal, margin = margin(r = 3)),
    axis.title.x = element_text(colour = charcoal, size = base_pt, margin = margin(t = 6)),
    plot.margin = margin(t = 5, r = 30, b = 5, l = 5, unit = "mm")
  )

#--- Save figure ---#
w_mm <- 183
h_mm <- 64
w_in <- w_mm / 25.4
h_in <- h_mm / 25.4
stem <- file.path(out_dir, "lingula-go-coverage")

# PDF (text kept as text)
grDevices::pdf(paste0(stem, ".pdf"), width = w_in, height = h_in,
               family = fam, useDingbats = FALSE)
print(coverage_plot)
invisible(dev.off())

# SVG (text as text)
svglite::svglite(paste0(stem, ".svg"), width = w_in, height = h_in)
print(coverage_plot)
invisible(dev.off())

# PNG and TIFF, 600 dpi RGB
ragg::agg_png(paste0(stem, ".png"), width = w_in, height = h_in, units = "in", res = 600,
              background = "white")
print(coverage_plot)
invisible(dev.off())

ragg::agg_tiff(paste0(stem, ".tiff"), width = w_in, height = h_in, units = "in", res = 600,
               background = "white", compression = "lzw")
print(coverage_plot)
invisible(dev.off())

# Optional 730 px QA preview
if (identical(Sys.getenv("GENESET_FIGURE_PREVIEW"), "1")) {
  ragg::agg_png(file.path(out_dir, "lingula-go-coverage-preview-730px.png"),
                width = 730, height = round(730 * h_mm / w_mm), units = "px",
                res = 730 / w_in, background = "white")
  print(coverage_plot)
  invisible(dev.off())
}

message("Wrote figures to: ", normalizePath(out_dir))
