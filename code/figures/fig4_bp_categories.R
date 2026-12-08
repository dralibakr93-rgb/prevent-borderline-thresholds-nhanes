# Figure 4. Blood pressure categories by PREVENT-CVD threshold (primary sample, n=1,383).
# Reads results/tables/bp_categories_by_cvd_threshold.csv.
# Writes results/figures/Figure_4.{png,tiff,pdf} and Figure_4_values.csv.

source("code/00_setup.R")
source("code/helpers/figure_style.R")
b <- read_table("bp_categories_by_cvd_threshold")
cats <- c("Treated, at target", "Treated, above target", "Untreated stage 2", "Untreated stage 1, diabetes/kidney marker",
          "Untreated stage 1, no diabetes/kidney marker", "Untreated, below 130/80")
labs <- c("Treated, at target", "Treated, above target", "Untreated stage 2", "Untreated stage 1", "Untreated stage 1", "Untreated, BP <130/80 mmHg")
subs <- c("", "", "", "Diabetes or kidney marker", "No diabetes or kidney marker", "")
fmt <- function(e, l, u, s = FALSE) paste0(ci_text(e, l, u), ifelse(s, "*", ""))
bp_rows <- do.call(rbind, lapply(seq_along(cats), function(i) {
  a <- subset(b, category == cats[i] & cvd_threshold); c <- subset(b, category == cats[i] & !cvd_threshold)
  stopifnot(nrow(a) == 1, nrow(c) == 1)
  data.frame(lab = labs[i], sub = subs[i], est1 = a$value, lo1 = a$lower, hi1 = a$upper, est2 = c$value, lo2 = c$lower, hi2 = c$upper,
             supp1 = a$unreliable, supp2 = c$unreliable, shade = i == 5, bold = i == 5,
             n1 = sprintf("%d / %s", a$n, format(a$N, big.mark = ",")), n2 = sprintf("%d / %s", c$n, format(c$N, big.mark = ",")),
             t1 = fmt(a$value, a$lower, a$upper, a$unreliable), t2 = fmt(c$value, c$lower, c$upper, c$unreliable))
}))
stopifnot(all(bp_rows$lo1 >= 0), all(bp_rows$hi1 <= 70), all(bp_rows$lo2 >= 0), all(bp_rows$hi2 <= 70))
p3 <- tf_dual(bp_rows, list(list(var = "n1", var2 = "n2", header1 = "Adults,", header2 = "n / N", x = 49, hjust = 1),
                       list(var = "t1", var2 = "t2", header1 = "Weighted prevalence,", header2 = "% (95% CI)", x = 99.4, hjust = 1)),
              F0 = 54, F1 = 80, xlim = c(0, 70), ticks = seq(0, 70, 10), xlab = "Weighted prevalence within CVD threshold group, %",
              series = c("PREVENT-CVD \u22657.5%", "PREVENT-CVD <7.5%"), legend_x2 = 36, RH = 5.2, size = 2.7)
export_figure(p3, "Figure_4", FIG_W, FIG_W / 7 * attr(p3, "h_in"))
write.csv(bp_rows, "results/figures/Figure_4_values.csv", row.names = FALSE)
cat("Figure 4 written\n")
