# Figure helpers: table-forest layouts (one or two estimates per row) and export to PNG, TIFF
# (600 dpi, LZW) and PDF. Sourced by the figure scripts.
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(grid) })
FONT <- "Arial"
TF_NAVY <- "#1D3557"; TF_BLUE <- TF_NAVY; TF_BG <- "#F1F4F8"
TF_ORANGE <- "#C47A3A"      # untreated stage 2 BP, in every figure
FIG_W <- 170 / 25.4         # maximum figure width, 170 mm
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

## Confidence interval text with an en dash between the limits.
ci_text <- function(e, l, u, d = 1) sprintf(paste0("%.", d, "f (%.", d, "f\u2013%.", d, "f)"), e, l, u)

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

## Table-forest plot. rows: type ("sec", "sub", "row", "gap"), lab, indent, est, lo, hi, key, supp and text
## columns named in `cols` (list of list(var, header1, header2, x, hjust)); the forest spans F0..F1 of 100.
## Optional row columns: colour (marker, line and text of that row) and shape (22 square, 21 circle).
## Optional legend: list(labels, shape, fill, x) drawn above the table.
tf_plot <- function(rows, cols, F0, F1, xlim, ticks, xlab, log = FALSE, ref = NA, ref_lab = NULL, ref_dash = FALSE,
                    est_fmt = function(e, l, u) ci_text(e, l, u), est_x = 99.4, est_head = c("", "% (95% CI)"),
                    RH = 2.75, size = 2.5, sized = FALSE, title = NULL, width = 7.0, legend = NULL, legend_y = 9.3) {
  tr <- if (log) log10 else identity
  fx <- function(v) F0 + (tr(pmin(pmax(v, xlim[1]), xlim[2])) - tr(xlim[1])) / (tr(xlim[2]) - tr(xlim[1])) * (F1 - F0)
  hgt <- ifelse(rows$type == "gap", 0.35, 1) * RH
  rows$y <- -(cumsum(hgt) - hgt / 2) - 0.6
  for (v in c("indent", "key", "supp")) if (is.null(rows[[v]])) rows[[v]] <- if (v == "indent") 1 else FALSE
  rows$key[is.na(rows$key)] <- FALSE; rows$supp[is.na(rows$supp)] <- FALSE
  if (is.null(rows$colour)) rows$colour <- NA_character_
  if (is.null(rows$shape)) rows$shape <- 22
  rows$shape[is.na(rows$shape)] <- 22
  txt_col <- function(x) ifelse(x$supp, "#8A8A8A", ifelse(is.na(x$colour), "#1A1A1A", x$colour))
  r <- subset(rows, type == "row" & !is.na(est))
  yBot <- min(rows$y) - RH * 0.6; yH1 <- 4.4; yH2 <- 1.7
  r$col <- ifelse(is.na(r$colour), ifelse(r$key, TF_NAVY, TF_BLUE), r$colour); r$tcol <- txt_col(r)
  r$face <- ifelse(r$key, "bold", "plain")
  r$sz <- if (sized) { se <- (tr(r$hi) - tr(r$lo)); w <- 1 / se^2; 1.3 + 2.0 * sqrt(w / max(w, na.rm = TRUE)) } else 2.1
  r$lo2 <- pmax(r$lo, xlim[1]); r$hi2 <- pmin(r$hi, xlim[2])
  p <- ggplot() +
    annotate("rect", xmin = 0, xmax = 100, ymin = yBot, ymax = 0, fill = TF_BG) +
    annotate("segment", x = 0, xend = 100, y = c(6.2, 0, yBot), yend = c(6.2, 0, yBot), linewidth = c(0.6, 0.45, 0.45), colour = "#1A1A1A")
  for (cc in cols) {
    p <- p + annotate("text", x = cc$x, y = yH1, hjust = cc$hjust, family = FONT, size = size + 0.05, fontface = "bold", label = cc$header1) +
      annotate("text", x = cc$x, y = yH2, hjust = cc$hjust, family = FONT, size = size + 0.05, fontface = "bold", label = cc$header2)
    rr <- subset(rows, type == "row")
    p <- p + annotate("text", x = cc$x, y = rr$y, hjust = cc$hjust, family = FONT, size = size, label = rr[[cc$var]],
                      colour = txt_col(rr))
  }
  p <- p + annotate("text", x = est_x, y = c(yH1, yH2), hjust = 1, family = FONT, size = size + 0.05, fontface = "bold", label = est_head)
  if (!is.na(ref)) p <- p + annotate("segment", x = fx(ref), xend = fx(ref), y = 0, yend = yBot, colour = if (ref_dash) TF_NAVY else "#1A1A1A",
                                     linetype = if (ref_dash) "22" else "solid", linewidth = 0.4)
  sec <- subset(rows, type %in% c("sec", "sub"))
  if (nrow(sec)) p <- p + annotate("text", x = 0.8 + 1.6 * sec$indent, y = sec$y, hjust = 0, family = FONT, size = size + 0.05,
                                   fontface = ifelse(sec$type == "sec", "bold", "bold.italic"), label = sec$lab)
  rr <- subset(rows, type == "row")
  p <- p + annotate("text", x = 0.8 + 1.6 * rr$indent, y = rr$y, hjust = 0, family = FONT, size = size, label = rr$lab,
                    fontface = ifelse(rr$key, "bold", "plain"), colour = txt_col(rr))
  if (nrow(r)) p <- p +
    annotate("segment", x = fx(r$lo2), xend = fx(r$hi2), y = r$y, yend = r$y, linewidth = 0.4,
             colour = ifelse(r$supp, "#9A9A9A", ifelse(is.na(r$colour), "#262626", r$colour))) +
    annotate("point", x = fx(r$est), y = r$y, shape = r$shape, size = r$sz, fill = ifelse(r$supp, "white", r$col),
             colour = ifelse(r$supp, ifelse(is.na(r$colour), "#7A7A7A", r$colour), r$col), stroke = 0.5) +
    annotate("text", x = est_x, y = r$y, hjust = 1, family = FONT, size = size, fontface = r$face, colour = r$tcol,
             label = ifelse(r$supp, paste0(est_fmt(r$est, r$lo, r$hi), "*"), est_fmt(r$est, r$lo, r$hi)))
  # arrows for intervals truncated at the axis limits
  tl <- subset(r, lo < xlim[1]); th <- subset(r, hi > xlim[2])
  if (nrow(tl)) p <- p + annotate("segment", x = fx(xlim[1]) + 0.8, xend = fx(xlim[1]), y = tl$y, yend = tl$y, arrow = arrow(length = unit(1.4, "pt"), type = "closed"), linewidth = 0.35)
  if (nrow(th)) p <- p + annotate("segment", x = fx(xlim[2]) - 0.8, xend = fx(xlim[2]), y = th$y, yend = th$y, arrow = arrow(length = unit(1.4, "pt"), type = "closed"), linewidth = 0.35)
  p <- p +
    annotate("segment", x = fx(min(ticks)), xend = fx(max(ticks)), y = yBot - 1.2, yend = yBot - 1.2, linewidth = 0.4) +
    annotate("segment", x = fx(ticks), xend = fx(ticks), y = yBot - 1.2, yend = yBot - 1.9, linewidth = 0.4) +
    annotate("text", x = fx(ticks), y = yBot - 3.2, label = format(ticks, trim = TRUE, drop0trailing = TRUE), family = FONT, size = size - 0.05) +
    annotate("text", x = (F0 + F1) / 2, y = yBot - 5.6, label = xlab, family = FONT, size = size)
  if (!is.null(ref_lab)) p <- p + annotate("text", x = fx(ref), y = yH2, label = ref_lab, family = FONT, size = size - 0.1, colour = "#4D4D4D")
  top <- if (!is.null(legend)) legend_y + 1.6 else if (is.null(title)) 7 else 10.5
  if (!is.null(legend)) p <- p +
    annotate("point", x = legend$x, y = legend_y, shape = legend$shape, size = 2.2, fill = legend$fill, colour = legend$fill, stroke = 0.5) +
    annotate("text", x = legend$x + 1.5, y = legend_y, hjust = 0, family = FONT, size = size, label = legend$labels)
  if (!is.null(title)) p <- p + annotate("text", x = 0, y = 8.6, hjust = 0, family = FONT, size = size + 0.6, fontface = "bold", label = title)
  p <- p + scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) + scale_y_continuous(limits = c(yBot - 6.8, top), expand = c(0, 0)) +
    coord_fixed(clip = "off") + theme_void(base_family = FONT) + theme(plot.margin = margin(2, 4, 2, 4))
  attr(p, "h_in") <- width * (top - (yBot - 6.8)) / 100
  p
}


## Table-forest plot with two estimates per row (two groups or two populations).
tf_dual <- function(rows, cols, F0, F1, xlim, ticks, xlab, log = FALSE, ref = NA, series = c("Series 1", "Series 2"),
                    pch = c(22, 21), fill = c(TF_NAVY, "#B8B8B8"), colr = c(TF_NAVY, "#7A7A7A"),
                    RH = 4.2, size = 2.5, width = 7.0, legend_y = 9.3, legend_x2 = 30) {
  tr <- if (log) log10 else identity
  fx <- function(v) F0 + (tr(pmin(pmax(v, xlim[1]), xlim[2])) - tr(xlim[1])) / (tr(xlim[2]) - tr(xlim[1])) * (F1 - F0)
  for (v in c("supp1", "supp2", "shade", "bold", "header")) if (is.null(rows[[v]])) rows[[v]] <- FALSE
  hgt <- RH * ifelse(rows$header, 0.62, 1); rows$y <- -(cumsum(hgt) - hgt / 2) - 0.6
  if (is.null(rows$sub)) rows$sub <- ""
  yBot <- min(rows$y) - RH * 0.5; hd <- rows$header; rows_all <- rows; yH1 <- 4.4; yH2 <- 1.7; off <- RH * 0.17
  p <- ggplot() + annotate("rect", xmin = 0, xmax = 100, ymin = yBot, ymax = 0, fill = TF_BG)
  sh <- subset(rows, shade)
  if (nrow(sh)) p <- p + annotate("rect", xmin = 0, xmax = 100, ymin = sh$y - RH / 2, ymax = sh$y + RH / 2, fill = "#DCE5EF")
  p <- p + annotate("segment", x = 0, xend = 100, y = c(6.2, 0, yBot), yend = c(6.2, 0, yBot), linewidth = c(0.6, 0.45, 0.45), colour = "#1A1A1A")
  for (cc in cols) {
    p <- p + annotate("text", x = cc$x, y = yH1, hjust = cc$hjust, family = FONT, size = size + 0.05, fontface = "bold", label = cc$header1) +
      annotate("text", x = cc$x, y = yH2, hjust = cc$hjust, family = FONT, size = size + 0.05, fontface = "bold", label = cc$header2)
    if (!is.null(cc$var2)) {
      p <- p + annotate("text", x = cc$x, y = rows$y + off, hjust = cc$hjust, family = FONT, size = size, label = rows[[cc$var]],
                        colour = colr[1], fontface = ifelse(rows$bold, "bold", "plain")) +
        annotate("text", x = cc$x, y = rows$y - off, hjust = cc$hjust, family = FONT, size = size, label = rows[[cc$var2]], colour = colr[2], fontface = ifelse(rows$bold, "bold", "plain"))
    } else p <- p + annotate("text", x = cc$x, y = rows$y, hjust = cc$hjust, family = FONT, size = size, label = rows[[cc$var]],
                             colour = if (is.null(cc$colour)) "#1A1A1A" else cc$colour, fontface = ifelse(rows$bold & isTRUE(cc$boldable), "bold", "plain"))
  }
  has_sub <- nzchar(rows$sub)
  ind <- 0.8 + ifelse(rows$header | !any(rows$header), 0, 1.6)
  p <- p + annotate("text", x = ind, y = ifelse(has_sub, rows$y + RH * 0.15, rows$y), hjust = 0, family = FONT, size = size + 0.05,
                    fontface = ifelse(rows$bold | rows$header, "bold", "plain"), label = rows$lab)
  if (any(has_sub)) p <- p + annotate("text", x = ind[has_sub], y = rows$y[has_sub] - RH * 0.2, hjust = 0, family = FONT, size = size - 0.35,
                                      fontface = "italic", colour = "#5A5A5A", label = rows$sub[has_sub])
  if (!is.na(ref)) p <- p + annotate("segment", x = fx(ref), xend = fx(ref), y = 0, yend = yBot, colour = "#1A1A1A", linewidth = 0.4)
  for (k in 1:2) {
    e <- rows[[paste0("est", k)]]; l <- rows[[paste0("lo", k)]]; h <- rows[[paste0("hi", k)]]; s <- rows[[paste0("supp", k)]]
    yy <- rows$y + ifelse(k == 1, off, -off); ok <- !is.na(e)
    p <- p + annotate("segment", x = fx(l[ok]), xend = fx(h[ok]), y = yy[ok], yend = yy[ok], linewidth = 0.4, colour = ifelse(s[ok], "#9A9A9A", colr[k])) +
      annotate("point", x = fx(e[ok]), y = yy[ok], shape = pch[k], size = 2.2, stroke = 0.6,
               fill = ifelse(s[ok], "white", fill[k]), colour = ifelse(s[ok], "#8A8A8A", colr[k]))
  }
  # legend (top left, above table)
  p <- p + annotate("point", x = c(1.5, legend_x2), y = legend_y, shape = pch, size = 2.4, fill = fill, colour = colr, stroke = 0.6) +
    annotate("text", x = c(3, legend_x2 + 1.5), y = legend_y, hjust = 0, family = FONT, size = size, label = series) +
    annotate("segment", x = fx(min(ticks)), xend = fx(max(ticks)), y = yBot - 1.2, yend = yBot - 1.2, linewidth = 0.4) +
    annotate("segment", x = fx(ticks), xend = fx(ticks), y = yBot - 1.2, yend = yBot - 1.9, linewidth = 0.4) +
    annotate("text", x = fx(ticks), y = yBot - 3.2, label = format(ticks, trim = TRUE, drop0trailing = TRUE), family = FONT, size = size - 0.05) +
    annotate("text", x = (F0 + F1) / 2, y = yBot - 5.6, label = xlab, family = FONT, size = size) +
    scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) + scale_y_continuous(limits = c(yBot - 6.8, legend_y + 1.6), expand = c(0, 0)) +
    coord_fixed(clip = "off") + theme_void(base_family = FONT) + theme(plot.margin = margin(2, 4, 2, 4))
  attr(p, "h_in") <- width * (legend_y + 1.6 - (yBot - 6.8)) / 100
  p
}
