# Figure helpers: colours, theme, grouped bars with 95% CIs, and export to PNG, TIFF (600 dpi, LZW)
# and PDF. Sourced by the figure scripts.
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(grid) })
FONT <- "Arial"
INK <- "#1A1A1A"; GREY2 <- "#6E6E68"; WARM <- "#7C7A75"
TF_NAVY <- "#1F3A5F"; TF_BG <- "#FFFFFF"; TINT <- "#A9B6C8"
FIG_W <- 170 / 25.4         # maximum figure width, 170 mm
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

## Confidence interval text with an "to" between the limits.
ci_text <- function(e, l, u, d = 1) sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), e, l, u)

## Writes results/figures/<stem>.png, .tiff and .pdf. `x` is a ggplot or a drawing function.
export_figure <- function(x, stem, width, height) {
  draw <- if (is.function(x)) x else function() print(x)
  pref <- file.path("results/figures", stem)
  ragg::agg_png(paste0(pref, ".png"), width = width, height = height, units = "in", res = 600, background = "white"); draw(); invisible(dev.off())
  ragg::agg_tiff(paste0(pref, ".tiff"), width = width, height = height, units = "in", res = 600, compression = "lzw", background = "white"); draw(); invisible(dev.off())
  svg <- tempfile(fileext = ".svg")
  svglite::svglite(svg, width = width, height = height, bg = "white"); draw(); invisible(dev.off())
  pdf_tmp <- tempfile(fileext = ".pdf")
  rsvg::rsvg_pdf(svg, pdf_tmp); unlink(svg)
  # Copy the page into a new file so the PDF carries no producer or creation-date properties.
  qpdf::pdf_combine(pdf_tmp, output = paste0(pref, ".pdf")); unlink(pdf_tmp)
  invisible(pref)
}

## Theme and grouped bars. Percentages are printed above the interval; an asterisk marks an estimate
## that does not meet the NCHS presentation standards.
theme_paper <- function() theme_classic(base_size = 9, base_family = FONT) +
  theme(axis.text = element_text(size = 8.5, colour = INK), axis.title = element_text(size = 9, colour = INK),
        axis.line = element_line(linewidth = 0.35, colour = INK), axis.ticks = element_line(linewidth = 0.35, colour = INK), axis.ticks.x = element_blank(),
        legend.position = "top", legend.justification = "left", legend.title = element_blank(), legend.text = element_text(size = 8.5, colour = INK),
        legend.key.size = unit(9, "pt"), legend.key.spacing.x = unit(8, "pt"), legend.margin = margin(0, 0, 2, 0), legend.box.spacing = unit(2, "pt"),
        plot.tag = element_text(size = 10, face = "bold", colour = INK), plot.tag.position = c(0, 1), plot.margin = margin(8, 6, 4, 8))
bars_ci <- function(d, fills, ylab, xlab = NULL, width = 0.74, ymax = 100, by = 20, gap = 2.2) {
  d$lab <- paste0(sprintf("%.1f", d$percent), ifelse(d$star, "*", ""))
  ggplot(d, aes(x, percent, fill = series, group = series)) +
    geom_col(position = position_dodge(width = width, preserve = "single"), width = width * 0.92) +
    geom_errorbar(aes(ymin = lower, ymax = upper), position = position_dodge(width = width, preserve = "single"), width = 0.12, linewidth = 0.35, colour = INK) +
    geom_text(aes(y = upper + gap, label = lab), position = position_dodge(width = width, preserve = "single"), vjust = 0, size = 8 / .pt, family = FONT, colour = INK) +
    scale_fill_manual(values = fills) + scale_y_continuous(limits = c(0, ymax * 1.09), breaks = seq(0, ymax, by), expand = c(0, 0)) +
    labs(x = xlab, y = ylab) + theme_paper()
}
