# Supplementary Figure S3. Sensitivity analyses of the three study measures (scenarios s01-s12).
# Reads results/tables/sensitivity_summary.csv.
# Writes results/figures/Figure_S3.{png,tiff,pdf} and Figure_S3_values.csv.

source("code/00_setup.R")
source("code/helpers/figure_style.R")
s <- read_table("sensitivity_summary")
ids <- sprintf("s%02d", 1:12)
labels <- c(s01 = "Primary analysis", s02 = "Multiple imputation", s03 = "Excluding diabetes, ages 40\u201375 y",
            s04 = "Diabetes by report or HbA1c \u22656.5%", s05 = "Fasting LDL-C 70\u2013189 mg/dL", s06 = "Statin users included",
            s07 = "UACR-enhanced equations", s08 = "Bridged creatinine, 2017\u2013March 2020", s09 = "Untreated by medication inventory",
            s10 = "2011\u20132016 (auscultatory BP)", s11 = "2017\u2013March 2020 (oscillometric BP)", s12 = "BMI \u226540 kg/m\u00b2 included")
panels <- list(
  list(measure = "either_threshold", letter = "A", title = c("Met either threshold, %", ""), xlim = c(0, 40), ticks = seq(0, 40, 10), col = TF_NAVY),
  list(measure = "untreated_stage2", letter = "B", title = c("Untreated stage 2 BP, %", ""), xlim = c(0, 40), ticks = seq(0, 40, 10), col = TF_ORANGE),
  list(measure = "share_untreated_stage2_below_both", letter = "C", title = c("Share of untreated stage 2 BP", "below both thresholds, %"),
       xlim = c(70, 100), ticks = seq(70, 100, 10), col = TF_ORANGE))
SZ <- 2.3; RH <- 3.2                                  # 6.5 pt text; row height in plot units (1 unit = 1.7 mm)
y <- -(seq_along(ids) - 0.5) * RH; yBot <- -length(ids) * RH
vals <- do.call(rbind, lapply(seq_along(panels), function(k) {
  x <- s[s$measure == panels[[k]]$measure, ]; x <- x[match(ids, x$scenario_id), ]; stopifnot(!anyNA(x$percent))
  data.frame(panel = panels[[k]]$letter, scenario_id = ids, label = labels[ids], sample_n = x$sample_n, n = x$n, N = x$N,
             est = x$percent, lo = x$lower, hi = x$upper, flagged = !startsWith(x$NCHS_status, "PRESENT"), y = y)
}))
for (k in seq_along(panels)) {
  v <- vals[vals$panel == panels[[k]]$letter, ]
  stopifnot(all(v$est >= panels[[k]]$xlim[1] & v$est <= panels[[k]]$xlim[2]))
}

p <- ggplot() + annotate("rect", xmin = 0, xmax = 100, ymin = yBot, ymax = 0, fill = TF_BG) +
  annotate("segment", x = 0, xend = 100, y = c(10.2, 0, yBot), yend = c(10.2, 0, yBot), linewidth = c(0.6, 0.45, 0.45), colour = "#1A1A1A") +
  annotate("text", x = 0.8, y = 2.0, hjust = 0, family = FONT, size = SZ + 0.1, fontface = "bold", label = "Scenario") +
  annotate("text", x = 29.4, y = 2.0, hjust = 1, family = FONT, size = SZ + 0.1, fontface = "bold", label = "n") +
  annotate("text", x = 0.8, y = y, hjust = 0, family = FONT, size = SZ, label = labels[ids], fontface = ifelse(ids == "s01", "bold", "plain")) +
  annotate("text", x = 29.4, y = y, hjust = 1, family = FONT, size = SZ, label = format(vals$sample_n[vals$panel == "A"], big.mark = ","),
           fontface = ifelse(ids == "s01", "bold", "plain"))
for (k in seq_along(panels)) {
  pn <- panels[[k]]; v <- vals[vals$panel == pn$letter, ]
  P0 <- 30.4 + (k - 1) * 23.2; F0 <- P0 + 0.6; F1 <- P0 + 10.0; TX <- P0 + 22.9
  fx <- function(e) F0 + (pmin(pmax(e, pn$xlim[1]), pn$xlim[2]) - pn$xlim[1]) / diff(pn$xlim) * (F1 - F0)
  ref <- v$est[v$scenario_id == "s01"]
  tcol <- ifelse(v$flagged, "#8A8A8A", "#1A1A1A")
  p <- p +
    annotate("text", x = P0 + 0.2, y = 8.0, hjust = 0, family = FONT, size = SZ + 0.15, fontface = "bold", label = paste0(pn$letter, "  ", pn$title[1])) +
    annotate("text", x = P0 + 2.6, y = 5.4, hjust = 0, family = FONT, size = SZ + 0.15, fontface = "bold", label = pn$title[2]) +
    annotate("text", x = TX, y = 2.0, hjust = 1, family = FONT, size = SZ + 0.1, fontface = "bold", label = "% (95% CI)") +
    annotate("segment", x = fx(ref), xend = fx(ref), y = 0, yend = yBot, linetype = "22", linewidth = 0.35, colour = "#4D4D4D") +
    annotate("segment", x = fx(v$lo), xend = fx(v$hi), y = v$y, yend = v$y, linewidth = 0.4, colour = ifelse(v$flagged, "#9A9A9A", pn$col)) +
    annotate("point", x = fx(v$est), y = v$y, shape = 22, size = 1.8, stroke = 0.5, fill = ifelse(v$flagged, "white", pn$col), colour = pn$col) +
    annotate("text", x = TX, y = v$y, hjust = 1, family = FONT, size = SZ, colour = tcol,
             fontface = ifelse(v$scenario_id == "s01", "bold", "plain"),
             label = paste0(ci_text(v$est, v$lo, v$hi), ifelse(v$flagged, "*", ""))) +
    annotate("segment", x = F0, xend = F1, y = yBot - 1.0, yend = yBot - 1.0, linewidth = 0.4) +
    annotate("segment", x = fx(pn$ticks), xend = fx(pn$ticks), y = yBot - 1.0, yend = yBot - 1.7, linewidth = 0.4) +
    annotate("text", x = fx(pn$ticks), y = yBot - 3.0, label = pn$ticks, family = FONT, size = SZ - 0.1)
  tl <- v[v$lo < pn$xlim[1], ]; th <- v[v$hi > pn$xlim[2], ]
  if (nrow(tl)) p <- p + annotate("segment", x = F0 + 0.8, xend = F0, y = tl$y, yend = tl$y, arrow = arrow(length = unit(1.3, "pt"), type = "closed"), linewidth = 0.35)
  if (nrow(th)) p <- p + annotate("segment", x = F1 - 0.8, xend = F1, y = th$y, yend = th$y, arrow = arrow(length = unit(1.3, "pt"), type = "closed"), linewidth = 0.35)
}
top <- 11.0; bottom <- yBot - 4.6
p <- p + scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) + scale_y_continuous(limits = c(bottom, top), expand = c(0, 0)) +
  coord_fixed(clip = "off") + theme_void(base_family = FONT) + theme(plot.margin = margin(2, 4, 2, 4))
export_figure(p, "Figure_S3", FIG_W, FIG_W * (top - bottom) / 100 + 4 / 72)
write.csv(vals, "results/figures/Figure_S3_values.csv", row.names = FALSE)
cat("Figure S3 written\n")
