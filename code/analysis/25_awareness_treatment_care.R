# Awareness, treatment and control of hypertension by age, with hypertension defined at 140/90 and at
# 130/80 mmHg, and access to care in adults with untreated stage 2 BP and the rest of the band
# (Figure 3 and Supplementary Table S4, panels C and D).
# Writes: hypertension_care.csv, hypertension_care_age_differences.csv, access_to_care.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
d <- subset(full_design(band_frame()), domain_primary)
care <- function(H, def, vars) do.call(rbind, lapply(names(vars), function(x) cbind(definition = def, by_age(H, x, vars[[x]]))))
H <- subset(d, htn140 == 1)
save_table(rbind(
  care(H, "140/90 mmHg", c(told = "Told of high BP", bp_tx = "Treated", control140 = "Treated with BP below 140/90 mmHg", control130 = "Treated with BP below 130/80 mmHg")),
  care(subset(d, htn130 == 1), "130/80 mmHg", c(told = "Told of high BP", bp_tx = "Treated", control130 = "Treated with BP below 130/80 mmHg"))), "hypertension_care")
young_old <- subset(H, age_group != "50-59")
gap <- function(x) { m <- svyglm(reformulate("I(age_group == '30-49')", x), young_old); ci <- confint(m, ddf = degf(young_old))
  data.frame(measure = x, difference = 100 * coef(m)[[2]], lower = 100 * ci[2, 1], upper = 100 * ci[2, 2]) }
save_table(rbind(gap("told"), gap("bp_tx"), gap("control140")), "hypertension_care_age_differences")
acc <- c(insured = "Health insurance", usual_place = "Routine place for health care", visit_12m = "Health care visit in the past 12 months")
save_table(do.call(rbind, lapply(names(acc), function(x) rbind(share(subset(d, untreated2 == 1), x, acc[[x]], "Untreated stage 2 BP"),
                                                              share(subset(d, untreated2 == 0), x, acc[[x]], "Rest of the band")))), "access_to_care")
cat("Awareness, treatment and access written\n")
