# Profile of the adults with untreated stage 2 BP in the primary sample (n=255): awareness of high
# BP, BP level, and mean systolic and diastolic BP.
# Awareness uses BPQ020 (ever told by a doctor or other health professional of high BP); answers
# 7 (refused) and 9 (don't know) and missing answers are excluded from the denominator and counted
# in the note column.
# Writes: untreated_stage2_profile.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs(); D <- pd$D
U <- subset(D, domain_primary & untreated2 == 1)
v <- U$variables
stopifnot(nrow(v) == 255, identical(is.na(v$told_high_bp), !(v$BPQ020 %in% 1:2)),
          all((v$told_high_bp == "Yes") == (v$BPQ020 == 1), na.rm = TRUE))

excluded_note <- function(v) {
  k <- c(sum(v$BPQ020 %in% 7), sum(v$BPQ020 %in% 9), sum(is.na(v$BPQ020)))
  sprintf("Denominator excludes BPQ020 = 7 (refused): %d; BPQ020 = 9 (don't know): %d; missing: %d", k[1], k[2], k[3])
}
prop_row <- function(Z, z, measure, note = "") {
  Z$variables$z <- as.numeric(z(Z$variables)); r <- kg(Z, measure)
  data.frame(measure = measure, unit = "%", n = r$n, N = r$N, estimate = r$percent, lower = r$lower, upper = r$upper,
             NCHS_status = r$NCHS_status, interval_method = "Korn-Graubard 95% CI with design df", note = note)
}
mean_row <- function(Z, x, measure) {
  f <- svymean(reformulate(x), Z); ci <- confint(f, df = degf(Z)); rse <- 100 * as.numeric(SE(f)) / as.numeric(coef(f))
  data.frame(measure = measure, unit = "mmHg", n = NA_integer_, N = nrow(Z$variables), estimate = as.numeric(coef(f)),
             lower = ci[1], upper = ci[2], NCHS_status = sprintf("Not applicable (mean); relative standard error %.1f%%", rse),
             interval_method = sprintf("Design-based mean, t interval with %d design df", degf(Z)), note = "", row.names = NULL)
}
A <- subset(U, !is.na(told_high_bp))
B <- subset(U, !is.na(told_high_bp) & !any_threshold)
out <- rbind(
  prop_row(A, function(v) v$told_high_bp == "No", "never_told_high_bp", excluded_note(v)),
  prop_row(B, function(v) v$told_high_bp == "No", "never_told_high_bp_below_both", excluded_note(subset(U, !any_threshold)$variables)),
  prop_row(U, function(v) v$sbp >= 140, "systolic_140_or_higher"),
  prop_row(U, function(v) v$sbp >= 160 | v$dbp >= 100, "bp_160_100_or_higher"),
  mean_row(U, "sbp", "mean_systolic"),
  mean_row(U, "dbp", "mean_diastolic"))
dz <- sum(v$dbp == 0)
if (dz > 0) out$note[out$measure == "mean_diastolic"] <- sprintf("Includes %d adult(s) with a recorded diastolic BP of 0 mmHg", dz)
save_table(out, "untreated_stage2_profile")
cat("Untreated stage 2 profile written\n")
