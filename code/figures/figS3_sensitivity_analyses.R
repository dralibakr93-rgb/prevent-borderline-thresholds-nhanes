# Supplementary Figure S3. Sensitivity analyses of the three main estimates (scenarios s01-s12), as bars with 95% CIs.
# Reads results/tables/sensitivity_summary.csv. Writes results/figures/Figure_S3.* and Figure_S3_values.csv.
source("code/00_setup.R"); source("code/helpers/figure_style.R")
s <- read_table("sensitivity_summary")
L <- c(s01 = "Primary analysis", s02 = "Multiple imputation", s03 = "Diabetes excluded, 40 to 75 years",
       s04 = "Diabetes by report or HbA1c", s05 = "Fasting LDL cholesterol 70 to 189 mg/dL", s06 = "Statin users included",
       s07 = "UACR-enhanced equations", s08 = "Bridged creatinine", s09 = "Untreated by medication inventory",
       s10 = "2011 to 2016 (auscultation)", s11 = "2017 to March 2020 (oscillometry)", s12 = "BMI of 40 kg/m\u00b2 or higher included")
M <- c(untreated_stage2 = "Untreated stage 2 BP, %", share_untreated_stage2_below_both = "Below both thresholds, %", either_threshold = "Met either threshold, %")
s <- s[s$measure %in% names(M) & s$scenario_id %in% names(L), ]; stopifnot(nrow(s) == 36, !anyNA(s$percent))
s$star <- !startsWith(s$NCHS_status, "PRESENT"); n <- s$sample_n[match(names(L), s$scenario_id)]
s$y <- factor(s$scenario_id, rev(names(L))); s$main <- s$scenario_id == "s01"
panel <- function(m, tag, xmax, by, first = FALSE, pad = 1.25) {
  d <- s[s$measure == m, ]; ref <- d$percent[d$main]
  ggplot(d, aes(percent, y, fill = main)) + geom_col(width = 0.66) + geom_vline(xintercept = ref, linetype = "22", linewidth = 0.3, colour = GREY2) +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = 0.18, linewidth = 0.35, colour = INK) +
    geom_text(aes(x = upper + xmax * 0.025, label = paste0(sprintf("%.1f", percent), ifelse(star, "*", ""))), hjust = 0, size = 8 / .pt, family = FONT, colour = INK) +
    scale_fill_manual(values = c(`FALSE` = TINT, `TRUE` = TF_NAVY), guide = "none") +
    scale_x_continuous(limits = c(0, xmax * pad), breaks = seq(0, xmax, by), expand = c(0, 0)) +
    scale_y_discrete(labels = if (first) rev(sprintf("%s\n(n = %s)", L, format(n, big.mark = ",", trim = TRUE))) else NULL) +
    labs(x = M[[m]], y = NULL, title = tag) + theme_paper() +
    theme(plot.title = element_text(size = 10, face = "bold", colour = INK, margin = margin(0, 0, 4, 0)), plot.title.position = "plot", axis.ticks.y = element_blank(), axis.ticks.x = element_line(linewidth = 0.35, colour = INK), axis.text.y = element_text(size = 8, lineheight = 0.9))
}
p <- panel("untreated_stage2", "A", 30, 10, TRUE) + panel("share_untreated_stage2_below_both", "B", 100, 25, pad = 1.3) + panel("either_threshold", "C", 30, 10) + plot_layout(widths = c(1, 1, 1))
export_figure(p, "Figure_S3", FIG_W, 5.2)
write.csv(s[order(s$measure, s$scenario_id), c("measure", "scenario_id", "sample_n", "n", "N", "percent", "lower", "upper", "star")], "results/figures/Figure_S3_values.csv", row.names = FALSE)
