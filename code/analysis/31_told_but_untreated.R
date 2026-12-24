# Adults with untreated stage 2 BP who had been told of high BP (Supplementary Table S4, panel G): access to care
# compared with adults never told, treatment by sex among adults told of high BP, and the group with
# untreated stage 2 BP, never told and below both PREVENT thresholds. Estimates that do not meet the NCHS
# presentation standards are kept in the output with a flag and are not presented in the paper.
# Writes: told_but_untreated.csv, told_but_untreated_sex_difference.csv, not_told_below_both.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
D <- full_design(band_frame()); d <- subset(D, domain_primary); v <- d$variables
d$variables$women <- as.numeric(v$sex == 2); d$variables$untreated <- 1 - v$bp_tx
d$variables$triple <- as.numeric(v$untreated2 == 1 & v$never_told == 1 & v$below_both == 1)

U <- subset(d, untreated2 == 1); acc <- c(insured = "Health insurance", usual_place = "Routine place for health care", visit_12m = "Health care visit in the past 12 months")
care <- do.call(rbind, lapply(names(acc), function(x) rbind(share(subset(U, told == 1), x, acc[[x]], "Told of high BP, untreated"), share(subset(U, told == 0), x, acc[[x]], "Never told of high BP"))))
care3 <- rbind(share(subset(U, told == 1), as.numeric(with(subset(U, told == 1)$variables, insured == 1 & usual_place == 1 & visit_12m == 1)), "All three", "Told of high BP, untreated"),
               share(subset(U, told == 0), as.numeric(with(subset(U, told == 0)$variables, insured == 1 & usual_place == 1 & visit_12m == 1)), "All three", "Never told of high BP"))
## Sex: adults with hypertension (140/90 mmHg definition) who had been told.
H <- subset(d, htn140 == 1 & told == 1); S <- list("Men" = 1, "Women" = 2)
sex <- do.call(rbind, lapply(c("All ages", "30-49", "50-79"), function(a) {
  Z <- if (a == "All ages") H else if (a == "30-49") subset(H, age < 50) else subset(H, age >= 50)
  rbind(share(subset(Z, untreated == 1), "women", "Women, among adults told but untreated", a), share(subset(Z, untreated == 0), "women", "Women, among adults told and treated", a),
        do.call(rbind, lapply(names(S), function(s) share(subset(Z, sex == S[[s]]), "untreated", paste("Untreated, among adults told of high BP:", tolower(s)), a)))) }))
sexU <- do.call(rbind, lapply(names(S), function(s) rbind(share(subset(d, sex == S[[s]]), "untreated2", paste("Untreated stage 2 BP in the band:", tolower(s)), "All ages"),
  share(subset(d, sex == S[[s]] & age < 50), "untreated2", paste("Untreated stage 2 BP in the band:", tolower(s)), "30-49"),
  share(subset(U, sex == S[[s]]), "told", paste("Told, among adults with untreated stage 2 BP:", tolower(s)), "All ages"))))
save_table(rbind(care, care3, sex, sexU), "told_but_untreated")
gap <- function(Z, a) { m <- svyglm(untreated ~ I(sex == 1), Z); ci <- confint(m, ddf = degf(Z)); data.frame(group = a, comparison = "Untreated among adults told, men minus women", N = nrow(Z$variables), difference = 100 * coef(m)[[2]], lower = 100 * ci[2, 1], upper = 100 * ci[2, 2]) }
gc <- function(x) { m <- svyglm(reformulate("I(told == 1)", x), U); ci <- confint(m, ddf = degf(U)); data.frame(group = acc[[x]], comparison = "Untreated stage 2 BP, told minus never told", N = nrow(U$variables), difference = 100 * coef(m)[[2]], lower = 100 * ci[2, 1], upper = 100 * ci[2, 2]) }
m <- svyglm(untreated ~ I(sex == 1) + age, H); ci <- confint(m, ddf = degf(H))
adj <- data.frame(group = "All ages, adjusted for age", comparison = "Untreated among adults told, men minus women", N = nrow(H$variables), difference = 100 * coef(m)[[2]], lower = 100 * ci[2, 1], upper = 100 * ci[2, 2])
save_table(rbind(adj, gap(H, "All ages"), gap(subset(H, age < 50), "30-49"), gap(subset(H, age >= 50), "50-79"), do.call(rbind, lapply(names(acc), gc))), "told_but_untreated_sex_difference")

tot <- svytotal(~triple, d); ci <- confint(tot, df = degf(d)) / 1e6; tu <- svytotal(~untreated2, d); cu <- confint(tu, df = degf(d)) / 1e6
save_table(cbind(share(d, "triple", "Untreated stage 2 BP, never told and below both thresholds", "All ages"), millions = coef(tot)[[1]] / 1e6, millions_lower = ci[1], millions_upper = ci[2],
                 share_of_untreated2 = share(U, U$variables$never_told == 1 & U$variables$below_both == 1, "", "")[c("percent", "lower", "upper")]), "not_told_below_both")
cat("Told but untreated written\n")
