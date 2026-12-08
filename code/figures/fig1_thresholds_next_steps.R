# Figure 1. PREVENT thresholds and next steps in care (primary sample, n=1,383).
# Reads results/tables/thresholds_next_steps.csv and clinical_definition_sensitivity.csv.
# Writes results/figures/Figure_1.{png,tiff,pdf} and Figure_1_values.csv.

source("code/00_setup.R")
source("code/helpers/figure_style.R")
actions <- read_table("thresholds_next_steps")
aligned <- read_table("clinical_definition_sensitivity")

row <- function(lab, est = NA_real_, lo = NA_real_, hi = NA_real_, nn = "", type = "row", indent = 0, key = FALSE, supp = FALSE)
  data.frame(type, lab, indent, est, lo, hi, key, supp, nn)
action <- function(id, lab, key = FALSE, indent = 0) {
  a <- subset(actions, variable == id); stopifnot(nrow(a) == 1)
  row(lab, a$value, a$lower, a$upper, sprintf("%d / %s", a$n, format(a$N, big.mark = ",")), indent = indent, key = key, supp = a$unreliable)
}
bp_dm <- subset(aligned, population == "Primary nonusers" & metric == "non_hf_union")
stopifnot(nrow(bp_dm) == 1, bp_dm$n == 46, bp_dm$N == 1383)
r1 <- rbind(
  row("PREVENT threshold", type = "sec"),
  action("any_threshold", "CVD \u22657.5% or HF \u22655%"),
  row("Next steps in care", type = "sec"),
  row("BP or diabetes next step", bp_dm$percent, bp_dm$lower, bp_dm$upper, sprintf("%d / %s", bp_dm$n, format(bp_dm$N, big.mark = ",")), key = TRUE),
  action("path_bp", "Earlier BP treatment assessment", indent = 1),
  action("strict_ckm", "Diabetes treatment review", indent = 1),
  action("hf_threshold", "HF testing consideration"),
  action("strict_any", "At least one next step"),
  row("Finding assessed regardless of risk", type = "sec"),
  action("untreated2", "Untreated stage 2 BP"))
r1$colour <- ifelse(r1$lab == "Untreated stage 2 BP", TF_ORANGE, NA_character_)   # same colour in every figure
p1 <- tf_plot(r1, list(list(var = "nn", header1 = "Adults,", header2 = "n / N", x = 49, hjust = 1)),
              F0 = 55, F1 = 80, xlim = c(0, 25), ticks = seq(0, 25, 5),
              xlab = "Survey-weighted prevalence, %", est_head = c("Prevalence,", "% (95% CI)"), RH = 3.8, size = 2.7)
export_figure(p1, "Figure_1", FIG_W, FIG_W / 7 * attr(p1, "h_in"))
write.csv(r1[setdiff(names(r1), "colour")], "results/figures/Figure_1_values.csv", row.names = FALSE)
cat("Figure 1 written\n")
