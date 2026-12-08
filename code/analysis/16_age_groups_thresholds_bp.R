# PREVENT thresholds and untreated stage 2 BP by age group in the primary sample (Figure 3).
# Age groups 30-49, 50-59 and 60-79 years (70-79 merged with 60-69 because of small numbers).
# Measures: either threshold (PREVENT-CVD >=7.5% or PREVENT-HF >=5%); untreated BP in the stage 2
# range (no reported BP treatment and measured BP >=140/90 mmHg, as in Table 2); and, among adults
# of the age group with untreated stage 2 BP, the share below both thresholds.
# Writes: age_groups_thresholds_bp.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs(); D <- pd$D
D <- update(D, age_group = as.character(cut(age, c(29, 49, 59, 79), labels = c("30-49", "50-59", "60-79"))))
stopifnot(!anyNA(D$variables$age_group[D$variables$domain_primary %in% TRUE]))

one <- function(Z, z, g, measure) {
  Z$variables$z <- as.numeric(z(Z$variables)); r <- kg(Z, measure)
  data.frame(age_group = g, measure = measure, n = r$n, N = r$N, percent = r$percent, lower = r$lower, upper = r$upper,
             NCHS_status = r$NCHS_status)
}
out <- do.call(rbind, lapply(c("30-49", "50-59", "60-79"), function(g) {
  A <- subset(D, domain_primary & age_group == g)
  rbind(one(A, function(v) v$any_threshold, g, "either_threshold"),
        one(A, function(v) v$untreated2 == 1, g, "untreated_stage2"),
        one(subset(A, untreated2 == 1), function(v) !v$any_threshold, g, "share_untreated_stage2_below_both"))
}))
stopifnot(sum(out$N[out$measure == "either_threshold"]) == 1383, sum(out$N[out$measure == "share_untreated_stage2_below_both"]) == 255)
save_table(out, "age_groups_thresholds_bp")
cat("Age groups written\n")
