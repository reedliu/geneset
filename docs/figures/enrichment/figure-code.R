#!/usr/bin/env Rscript
# ORA and GSEA figures for the Geneset User Guide.
# Initial plotting draft generated with Claude Painter, then reviewed and revised.
# Usage: Rscript figure-code.R INPUT_DIRECTORY OUTPUT_DIRECTORY
# Inputs read (only): ora-source.csv, gsea-curve.csv, gsea-ranks.csv
# Outputs: ora-pathways.* and gsea-dna-replication.* (svg, pdf, png, tiff)
# Optional: GENESET_FIGURE_PREVIEW=1 also writes 730 px wide *-preview.png files.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript figure-code.R INPUT_DIRECTORY OUTPUT_DIRECTORY", call. = FALSE)
}
in_dir <- normalizePath(args[1], mustWork = TRUE)
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(args[2], mustWork = TRUE)

library(ggplot2)

width_mm <- 183
family <- "Helvetica"
COL_FOCUS <- "#006B5E"   # teal, focus
COL_OTHER <- "#8A94A0"   # neutral gray-blue
COL_INK   <- "#1F2933"
COL_AUX   <- "#4A5561"
COL_CDK2  <- "#A04A00"   # burnt orange, CDK2
FG_TOTAL  <- 262         # annotated foreground size (from study summary)

pt2mm <- function(pt) pt / ggplot2::.pt
txt <- function(..., size_pt = 8, colour = COL_INK) {
  annotate("text", family = family, size = pt2mm(size_pt), colour = colour, ...)
}
fmt_int <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)

read_table <- function(file, ...) {
  utils::read.csv(file.path(in_dir, file), ...)
}

base_theme <- function() {
  theme_classic(base_size = 8, base_family = family) +
    theme(
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      text         = element_text(colour = COL_INK),
      axis.text    = element_text(size = 8, colour = COL_INK),
      axis.title   = element_text(size = 9, colour = COL_INK),
      axis.line    = element_line(linewidth = 0.35, colour = COL_INK),
      axis.ticks   = element_line(linewidth = 0.35, colour = COL_INK),
      axis.ticks.length = unit(1.2, "mm"),
      legend.position = "none",
      plot.margin  = margin(5, 6, 4, 5, "mm")
    )
}

## ---------------------------------------------------------------- export
render <- function(open, p) {
  open()
  on.exit(grDevices::dev.off())
  print(p)
  invisible(NULL)
}

save_figure <- function(p, stem, h_mm) {
  w_in <- width_mm / 25.4
  h_in <- h_mm / 25.4
  f <- function(ext) file.path(out_dir, paste0(stem, ".", ext))

  render(function() svglite::svglite(f("svg"), width = w_in, height = h_in,
                                     bg = "white", fix_text_size = FALSE), p)
  render(function() grDevices::pdf(f("pdf"), width = w_in, height = h_in,
                                   family = family, bg = "white", useDingbats = FALSE), p)
  render(function() ragg::agg_png(f("png"), width = width_mm, height = h_mm, units = "mm",
                                  res = 600, background = "white"), p)
  render(function() ragg::agg_tiff(f("tiff"), width = width_mm, height = h_mm, units = "mm",
                                   res = 600, background = "white",
                                   compression = "lzw"), p)

  prev <- tolower(Sys.getenv("GENESET_FIGURE_PREVIEW", ""))
  if (nzchar(prev) && !(prev %in% c("0", "false", "no", "off"))) {
    render(function() ragg::agg_png(file.path(out_dir, paste0(stem, "-preview.png")),
                                    width = 730, height = round(730 * h_mm / width_mm),
                                    units = "px", res = 730 / (width_mm / 25.4),
                                    background = "white"), p)
  }
  message("Wrote ", stem, ".{svg,pdf,png,tiff}")
}

## ================================================================ Figure 1
ora <- read_table("ora-source.csv")
ora <- ora[order(ora$p.adjust), , drop = FALSE]      # ascending q, top to bottom
ora$y <- rev(seq_len(nrow(ora)))
ora$focus <- ora$ID == "WP466"
ora$label <- vapply(ora$Description, function(label) {
  paste(strwrap(label, width = 35), collapse = "\n")
}, character(1))

f1 <- ora[ora$focus, , drop = FALSE]
o1 <- ora[!ora$focus, , drop = FALSE]
x_max1 <- 25
y_top1 <- nrow(ora) + 0.55

p1 <- ggplot() +
  geom_vline(xintercept = 1, colour = COL_AUX, linewidth = 0.4, linetype = "22") +
  geom_segment(data = o1, aes(x = 1, xend = FoldEnrich, y = y, yend = y),
               colour = COL_OTHER, linewidth = 0.55) +
  geom_segment(data = f1, aes(x = 1, xend = FoldEnrich, y = y, yend = y),
               colour = COL_FOCUS, linewidth = 0.9) +
  geom_point(data = o1, aes(x = FoldEnrich, y = y),
             shape = 16, size = 2.8, colour = COL_OTHER) +
  geom_point(data = f1, aes(x = FoldEnrich, y = y),
             shape = 23, size = 4.2, stroke = 0.5, fill = COL_FOCUS, colour = COL_FOCUS) +
  txt(x = f1$FoldEnrich + 0.9, y = f1$y + 0.25,
      label = sprintf("%.1f-fold", f1$FoldEnrich),
      hjust = 0, vjust = 0.5, size_pt = 9, colour = COL_FOCUS, fontface = "bold") +
  txt(x = f1$FoldEnrich + 0.9, y = f1$y - 0.25,
      label = sprintf("%d of %d annotated", as.integer(f1$Count), FG_TOTAL),
      hjust = 0, vjust = 0.5, size_pt = 8, colour = COL_FOCUS) +
  scale_x_continuous(breaks = seq(0, x_max1, 5), expand = c(0, 0)) +
  scale_y_continuous(breaks = ora$y, labels = ora$label, expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, x_max1), ylim = c(0.45, y_top1), expand = FALSE, clip = "off") +
  labs(x = "Fold enrichment", y = NULL) +
  base_theme() +
  theme(axis.text.y = element_text(hjust = 1, lineheight = 0.9, colour = COL_INK),
        plot.margin = margin(5, 6, 4, 4, "mm"))

save_figure(p1, "ora-pathways", 105)

## ================================================================ Figure 2
curve <- read_table("gsea-curve.csv")
rk <- read_table("gsea-ranks.csv", colClasses = c(gene = "character"))
mem <- rk[rk$member, , drop = FALSE]
cdk <- mem[mem$gene == "1017", , drop = FALSE]

xl <- min(curve$rank, rk$rank)
xr <- max(curve$rank, rk$rank)
R  <- xr - xl
x0 <- xl + 0.015 * R
x1 <- xr - 0.015 * R

imin     <- which.min(curve$ES)
min_rank <- curve$rank[imin]
min_es   <- curve$ES[imin]
ymin_c <- min(curve$ES)
ymax_c <- max(curve$ES, 0)
u <- ymax_c - ymin_c

# vertical layout (data units of ES)
y_minlab <- ymin_c - 0.11 * u
s_hi     <- ymin_c - 0.235 * u
s_lo     <- s_hi - 0.12 * u
y_tri    <- s_lo - 0.065 * u
y_dtxt   <- s_lo - 0.18 * u
y_arr    <- s_lo - 0.25 * u
y_bot    <- y_arr - 0.07 * u
y_top    <- ymax_c + 0.09 * u
y_stats  <- ymax_c - 0.70 * u

br <- pretty(c(ymin_c, ymax_c), n = 5)
br <- br[br >= ymin_c - 1e-9 & br <= ymax_c + 1e-9]
br_lab <- sprintf("%.1f", br)
h_title <- ((ymin_c + ymax_c) / 2 - y_bot) / (y_top - y_bot)

xbr <- c(xl, seq(5000, 15000, 5000), max(rk$rank))
xbr <- sort(unique(xbr[xbr >= xl & xbr <= xr]))

p2 <- ggplot() +
  annotate("rect", xmin = xl, xmax = xr, ymin = s_lo, ymax = s_hi,
           fill = "#F4F6F8", colour = "#C3CBD3", linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = COL_AUX, linewidth = 0.35, linetype = "22") +
  geom_path(data = curve, aes(x = rank, y = ES), colour = COL_FOCUS,
            linewidth = 0.6, linejoin = "mitre", lineend = "butt") +
  geom_segment(data = mem, aes(x = rank, xend = rank, y = s_lo, yend = s_hi),
               colour = "#2B3A47", linewidth = 0.25) +
  geom_segment(data = cdk, aes(x = rank, xend = rank, y = s_lo, yend = s_hi),
               colour = COL_CDK2, linewidth = 0.5) +
  geom_point(data = cdk, aes(x = rank, y = y_tri), shape = 17, size = 3.0,
             colour = COL_CDK2) +
  txt(x = cdk$rank - 0.014 * R, y = y_tri,
      label = sprintf("CDK2 (rank %s)", fmt_int(cdk$rank)),
      hjust = 1, vjust = 0.5, colour = COL_CDK2, fontface = "bold") +
  annotate("point", x = min_rank, y = min_es, shape = 21, size = 3.0, stroke = 0.9,
           fill = "white", colour = COL_FOCUS) +
  annotate("segment", x = min_rank - 0.045 * R, xend = min_rank - 0.006 * R,
           y = y_minlab, yend = min_es - 0.02 * u,
           colour = COL_AUX, linewidth = 0.3) +
  txt(x = min_rank - 0.05 * R, y = y_minlab, hjust = 1, vjust = 0.5, lineheight = 0.95,
      label = sprintf("Minimum ES %.3f at rank %s", min_es, fmt_int(min_rank))) +
  txt(x = x0, y = y_stats, hjust = 0, vjust = 0.5, lineheight = 1.1, size_pt = 8.5,
      label = "NES = -2.74   |   Adjusted P = 1.12e-8") +
  txt(x = x0, y = s_hi + 0.045 * u, hjust = 0, vjust = 0.5,
      label = sprintf("Member genes (n = %d)", nrow(mem))) +
  txt(x = x0, y = y_dtxt, hjust = 0, vjust = 0.5, label = "Higher in treated cells") +
  txt(x = x1, y = y_dtxt, hjust = 1, vjust = 0.5, label = "Lower in treated cells") +
  annotate("segment", x = x0, xend = x1, y = y_arr, yend = y_arr, colour = COL_AUX,
           linewidth = 0.35, arrow = arrow(length = unit(1.8, "mm"), type = "closed")) +
  annotate("segment", x = xl, xend = xl, y = min(br), yend = max(br),
           colour = COL_INK, linewidth = 0.35) +
  scale_x_continuous(breaks = xbr, labels = fmt_int(xbr), expand = c(0, 0)) +
  scale_y_continuous(breaks = br, labels = br_lab, expand = c(0, 0)) +
  coord_cartesian(xlim = c(xl, xr), ylim = c(y_bot, y_top), expand = FALSE, clip = "off") +
  labs(x = "Gene rank (decreasing signed t)",
       y = "Running enrichment score (ES)") +
  base_theme() +
  theme(axis.line.y = element_blank(),
        axis.title.y = element_text(hjust = h_title),
        plot.margin = margin(5, 8, 4, 4, "mm"))

save_figure(p2, "gsea-dna-replication", 105)

invisible(NULL)
