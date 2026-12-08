# Figure 3. PREVENT thresholds and untreated stage 2 BP by age group (primary sample, n=1,383).
# Reads results/tables/age_groups_thresholds_bp.csv.
# Writes results/figures/Figure_3.{png,tiff,pdf} and Figure_3_values.csv.

source("code/00_setup.R")
source("code/helpers/figure_style.R")
a <- read_table("age_groups_thresholds_bp")
flagged <- function(s) !startsWith(s, "PRESENT")

row <- function(lab, est = NA_real_, lo = NA_real_, hi = NA_real_, nn = "", type = "row", indent = 0, supp = FALSE,
                colour = NA_character_, shape = 22)
  data.frame(type, lab, indent, est, lo, hi, key = FALSE, supp, nn, colour, shape)
series <- list(either_threshold = list("Met either PREVENT threshold", TF_NAVY, 22),
               untreated_stage2 = list("Untreated stage 2 BP", TF_ORANGE, 21))
blocks <- lapply(c("30-49", "50-59", "60-79"), function(g) {
  x <- subset(a, age_group == g); N <- x$N[x$measure == "either_threshold"]
  hdr <- row(sprintf("%s years (N = %s)", sub("-", "\u2013", g), format(N, big.mark = ",")), type = "sec")
  rr <- lapply(names(series), function(m) {
    z <- subset(x, measure == m); s <- series[[m]]; stopifnot(nrow(z) == 1, z$N == N)
    row(s[[1]], z$percent, z$lower, z$upper, sprintf("%d / %s", z$n, format(z$N, big.mark = ",")), indent = 1,
        supp = flagged(z$NCHS_status), colour = s[[2]], shape = s[[3]])
  })
  do.call(rbind, c(list(hdr), rr))
})
r3 <- do.call(rbind, list(blocks[[1]], row("", type = "gap"), blocks[[2]], row("", type = "gap"), blocks[[3]]))
hi <- max(r3$hi, na.rm = TRUE); xmax <- if (hi <= 50) 50 else 10 * ceiling(hi / 10)
p3 <- tf_plot(r3, list(list(var = "nn", header1 = "Adults,", header2 = "n / N", x = 49, hjust = 1)),
              F0 = 55, F1 = 80, xlim = c(0, xmax), ticks = seq(0, xmax, 10), xlab = "Adults, %",
              est_head = c("Prevalence,", "% (95% CI)"), RH = 3.8, size = 2.7, width = FIG_W,
              legend = list(labels = sapply(series, `[[`, 1), shape = c(22, 21), fill = c(TF_NAVY, TF_ORANGE), x = c(1.5, 36)))
export_figure(p3, "Figure_3", FIG_W, attr(p3, "h_in"))
write.csv(r3[setdiff(names(r3), "colour")], "results/figures/Figure_3_values.csv", row.names = FALSE)
cat("Figure 3 written\n")
