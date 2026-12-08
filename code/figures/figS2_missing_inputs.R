# Supplementary Figure S2. Missing and out-of-range PREVENT inputs among the clinical candidates.
# Reads results/tables/missing_inputs_by_variable.csv.
# Writes results/figures/Figure_S2.{png,tiff,pdf} and Figure_S2_values.csv.

source("code/00_setup.R")
source("code/helpers/figure_style.R")
m <- read_table("missing_inputs_by_variable")
lab <- c(any = "At least one input", egfr = "eGFR (serum creatinine)", tc = "Total cholesterol", hdl = "HDL cholesterol", sbp = "Systolic BP",
         statin = "Statin use", bmi = "Body mass index", bp_tx = "Antihypertensive treatment", smoking = "Current smoking",
         diabetes = "Reported diabetes", age = "Age", sex = "Sex")
rng <- c(egfr = "15\u2013140 mL/min/1.73 m\u00b2", tc = "130\u2013320 mg/dL", hdl = "20\u2013100 mg/dL", sbp = "90\u2013200 mmHg", bmi = "18.5\u201339.9 kg/m\u00b2")
stopifnot(setequal(m$variable, names(lab)))
m <- m[match(names(lab), m$variable), ]
m$label <- lab[m$variable]; m$range <- ifelse(m$variable %in% names(rng), rng[m$variable], "")
N <- m$candidates[1]; fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
txt <- function(n, p) ifelse(is.na(n), "\u2013", ifelse(n > 0 & p < 0.05, sprintf("%s (<0.1)", fmt_n(n)), sprintf("%s (%.1f)", fmt_n(n), p)))
SZ <- 2.4; RH <- 3.3; nr <- nrow(m); y <- -(seq_len(nr) - 0.5) * RH; yBot <- -nr * RH
XM <- 16                                   # axis maximum, % of candidates
stopifnot(max(m$missing_percent, m$outside_range_percent, na.rm = TRUE) <= XM)
A0 <- 50; A1 <- 62; B0 <- 76; B1 <- 88     # bar areas (plot units of 100)
fa <- function(p) A0 + p / XM * (A1 - A0); fb <- function(p) B0 + p / XM * (B1 - B0)
face <- ifelse(m$variable == "any", "bold", "plain")
p <- ggplot() + annotate("rect", xmin = 0, xmax = 100, ymin = yBot, ymax = 0, fill = TF_BG) +
  annotate("segment", x = 0, xend = 100, y = c(9.6, 0, yBot), yend = c(9.6, 0, yBot), linewidth = c(0.6, 0.45, 0.45), colour = "#1A1A1A") +
  annotate("text", x = 0.8, y = 2.0, hjust = 0, family = FONT, size = SZ + 0.1, fontface = "bold", label = "PREVENT input") +
  annotate("text", x = 28, y = 2.0, hjust = 0, family = FONT, size = SZ + 0.1, fontface = "bold", label = "Accepted range") +
  annotate("text", x = A0, y = 7.4, hjust = 0, family = FONT, size = SZ + 0.15, fontface = "bold", label = "A  Missing") +
  annotate("text", x = B0, y = 7.4, hjust = 0, family = FONT, size = SZ + 0.15, fontface = "bold", label = "B  Outside accepted range") +
  annotate("text", x = c(A0, B0), y = 4.8, hjust = 0, family = FONT, size = SZ + 0.1, fontface = "bold", label = "n (%)") +
  annotate("text", x = 0.8, y = y, hjust = 0, family = FONT, size = SZ, label = m$label, fontface = face) +
  annotate("text", x = 28, y = y, hjust = 0, family = FONT, size = SZ, label = m$range, colour = "#4D4D4D") +
  annotate("rect", xmin = A0, xmax = fa(m$missing_percent), ymin = y - RH * 0.3, ymax = y + RH * 0.3, fill = TF_NAVY) +
  annotate("text", x = fa(m$missing_percent) + 0.6, y = y, hjust = 0, family = FONT, size = SZ, label = txt(m$missing_n, m$missing_percent), fontface = face)
o <- m[!is.na(m$outside_range_n), ]; yo <- y[!is.na(m$outside_range_n)]; fo <- face[!is.na(m$outside_range_n)]
p <- p + annotate("rect", xmin = B0, xmax = fb(o$outside_range_percent), ymin = yo - RH * 0.3, ymax = yo + RH * 0.3, fill = "#8A8A8A") +
  annotate("text", x = fb(o$outside_range_percent) + 0.6, y = yo, hjust = 0, family = FONT, size = SZ, label = txt(o$outside_range_n, o$outside_range_percent), fontface = fo) +
  annotate("text", x = B0, y = y[is.na(m$outside_range_n)], hjust = 0, family = FONT, size = SZ, colour = "#8A8A8A", label = "\u2013")
ticks <- seq(0, XM, 4)
for (f in list(fa, fb)) p <- p +
  annotate("segment", x = f(0), xend = f(XM), y = yBot - 1.0, yend = yBot - 1.0, linewidth = 0.4) +
  annotate("segment", x = f(ticks), xend = f(ticks), y = yBot - 1.0, yend = yBot - 1.7, linewidth = 0.4) +
  annotate("text", x = f(ticks), y = yBot - 3.0, label = ticks, family = FONT, size = SZ - 0.1) +
  annotate("text", x = (f(0) + f(XM)) / 2, y = yBot - 5.4, label = "% of candidates", family = FONT, size = SZ)
top <- 10.4; bottom <- yBot - 6.6
p <- p + scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) + scale_y_continuous(limits = c(bottom, top), expand = c(0, 0)) +
  coord_fixed(clip = "off") + theme_void(base_family = FONT) + theme(plot.margin = margin(2, 4, 2, 4))
export_figure(p, "Figure_S2", FIG_W, FIG_W * (top - bottom) / 100 + 4 / 72)
write.csv(m[c("variable", "label", "candidates", "missing_n", "missing_percent", "range", "below_range_n", "above_range_n", "outside_range_n", "outside_range_percent")],
          "results/figures/Figure_S2_values.csv", row.names = FALSE)
cat("Figure S2 written; candidates:", N, "\n")
