# Supporting comparisons: untreated stage 2 BP across PREVENT-ASCVD categories, overall and by age
# (Supplementary Table S4, panel H); systolic BP and cholesterol in the same adults when
# cholesterol is also clearly raised (Supplementary Table S5, panel D); the two care gaps in adults
# with hypertension by age; and differences in access to care.
# Writes: untreated_stage2_by_risk_category.csv, same_adults_raised_cholesterol.csv, care_gaps_by_age.csv,
#         access_differences.csv, untreated_stage2_population.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
P <- band_frame()
P$category <- cut(P$ascvd10, c(-Inf, .03, .05, .10, Inf), right = FALSE, labels = c("Below 3%", "3% to <5%", "5% to <10%", "10% or higher"))
D <- full_design(P); A <- subset(D, score_ready %in% TRUE & statin %in% 0); d <- subset(D, domain_primary)

## Untreated stage 2 BP by category and age group, adults not using statins.
cats <- levels(P$category)
crude <- do.call(rbind, lapply(cats, function(k) { Z <- subset(A, category == k); cbind(share(Z, "untreated2", "Untreated stage 2 BP", k), age = coef(svymean(~age, Z))[[1]], never_told = share(subset(Z, untreated2 == 1), "never_told", "", "")$percent) }))
by <- do.call(rbind, lapply(cats[1:3], function(k) do.call(rbind, lapply(AGE_GROUPS, function(g) share(subset(A, category == k & age_group == g), "untreated2", paste("Untreated stage 2 BP, aged", g), k)))))
save_table(rbind(crude, cbind(by, age = NA, never_told = NA)), "untreated_stage2_by_risk_category")

U <- subset(d, untreated2 == 1)
pair <- function(Z, label) { v <- Z$variables; a <- ascvd(with_input(v, "sbp")) < .03; b <- ascvd(with_input(v, "nonhdl")) < .03
  Z$variables$z <- a - b; f <- svymean(~z, Z); ci <- confint(f, df = degf(Z)); x <- share(Z, a, ""); y <- share(Z, b, "")
  data.frame(group = label, N = nrow(v), sbp_n = x$n, sbp = x$percent, sbp_lower = x$lower, sbp_upper = x$upper, sbp_nchs = x$meets_nchs, nonhdl_n = y$n, nonhdl = y$percent, nonhdl_lower = y$lower, nonhdl_upper = y$upper, nonhdl_nchs = y$meets_nchs,
             difference = 100 * coef(f)[[1]], lower = 100 * ci[1], upper = 100 * ci[2], drop_sbp = coef(svymean(~I(sbp - pmin(sbp, 120)), Z))[[1]], drop_nonhdl = coef(svymean(~I(pmax(nonhdl - 130, 0)), Z))[[1]]) }
save_table(rbind(pair(subset(U, nonhdl > 130), "above 130"), pair(subset(U, nonhdl >= 160), "160 or higher"), pair(subset(U, nonhdl >= 190), "190 or higher"),
  pair(subset(d, untreated2 == 0 & nonhdl >= 160), "no untreated stage 2, 160 or higher")), "same_adults_raised_cholesterol")

H <- subset(d, htn140 == 1); H$variables$told_untreated <- as.numeric(H$variables$told == 1 & H$variables$bp_tx == 0); H$variables$gap <- H$variables$told_untreated - H$variables$never_told
g <- do.call(rbind, lapply(c("All ages", AGE_GROUPS), function(k) { Z <- if (k == "All ages") H else subset(H, age_group == k); f <- svymean(~gap, Z); ci <- confint(f, df = degf(Z)); a <- share(Z, "never_told", "Never told", k); b <- share(Z, "told_untreated", "Told, untreated", k)
  data.frame(group = k, N = a$N, never_told = a$percent, nt_lower = a$lower, nt_upper = a$upper, nt_ok = a$meets_nchs, told_untreated = b$percent, tu_lower = b$lower, tu_upper = b$upper, tu_ok = b$meets_nchs, difference = 100 * coef(f)[[1]], lower = 100 * ci[1], upper = 100 * ci[2]) }))
save_table(g, "care_gaps_by_age")
acc <- c(insured = "Health insurance", usual_place = "Routine place for health care", visit_12m = "Health care visit in the past 12 months")
save_table(do.call(rbind, lapply(names(acc), function(x) { m <- svyglm(reformulate("untreated2", x), d); ci <- confint(m, ddf = degf(d)); data.frame(measure = acc[[x]], difference = 100 * coef(m)[[2]], lower = 100 * ci[2, 1], upper = 100 * ci[2, 2]) })), "access_differences")
t <- svytotal(~untreated2, d); ci <- confint(t, df = degf(d)); save_table(data.frame(millions = coef(t)[[1]] / 1e6, lower = ci[1] / 1e6, upper = ci[2] / 1e6), "untreated_stage2_population")

cat("Risk categories and gaps written\n")
