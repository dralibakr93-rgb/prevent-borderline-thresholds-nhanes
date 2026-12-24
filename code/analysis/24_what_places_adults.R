# What places adults in the borderline band: PREVENT-ASCVD recalculated with inputs at reference levels
# (Figures 2 and Supplementary Table S5). Reference levels: systolic BP 120 mmHg, non-HDL cholesterol
# 130 mg/dL, no smoking, no diabetes, eGFR 90 mL/min/1.73 m2.
# Writes: reference_profile_by_age.csv, one_input_at_reference.csv, one_input_same_adults.csv,
#         untreated_stage2_systolic_levels.csv, reference_profile_age.csv, age_equivalent.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
P <- band_frame(); D <- full_design(P); d <- subset(D, domain_primary); v <- d$variables
stopifnot(max(abs(ascvd(v) - v$ascvd10)) < 1e-12)
d$variables$nonhdl_ge190 <- as.numeric(v$nonhdl >= 190)

## Still in the band on age, sex and HDL cholesterol alone, under four reference sets.
sets <- expand.grid(nonhdl = c(130, 160), sbp = c(120, 130))
ref <- do.call(rbind, lapply(seq_len(nrow(sets)), function(i) {
  r <- ascvd(reference_profile(v, sets$sbp[i], sets$nonhdl[i])); stopifnot(all(r < .05), all(r <= v$ascvd10 + 1e-12))
  cbind(sbp = sets$sbp[i], nonhdl = sets$nonhdl[i], by_age(d, r >= .03, "In band with every modifiable input at reference"))
}))
save_table(ref, "reference_profile_by_age")

## One input at a time: among all adults, and among adults who have the factor.
inputs <- c(sbp = "Systolic BP 120 mmHg", nonhdl = "Non-HDL cholesterol 130 mg/dL", smoking = "Not smoking", diabetes = "No diabetes", egfr = "eGFR 90 mL/min/1.73 m2")
has <- list(sbp = v$sbp > 120, nonhdl = v$nonhdl > 130, smoking = v$smoking == 1, diabetes = v$diabetes == 1, egfr = v$egfr < 90)
new <- sapply(names(inputs), function(x) ascvd(with_input(v, x)))
for (x in names(inputs)) { d$variables[[paste0("low_", x)]] <- as.numeric(new[, x] < .03); d$variables[[paste0("has_", x)]] <- as.numeric(has[[x]]) }
d$variables$largest <- names(inputs)[max.col(v$ascvd10 - new, ties.method = "first")]
G <- c(list("All adults" = d), setNames(lapply(AGE_GROUPS, function(g) subset(d, age_group == g)), AGE_GROUPS), list("Untreated stage 2 BP" = subset(d, untreated2 == 1)))
one <- do.call(rbind, lapply(names(G), function(g) do.call(rbind, lapply(names(inputs), function(x) {
  Z <- G[[g]]; H <- Z[which(Z$variables[[paste0("has_", x)]] == 1), ]
  rbind(cbind(input = inputs[[x]], share(Z, paste0("has_", x), "Has the factor", g)),
        cbind(input = inputs[[x]], share(Z, paste0("low_", x), "Below 3%, all adults in the group", g)),
        cbind(input = inputs[[x]], share(H, paste0("low_", x), "Below 3%, adults with the factor", g)),
        cbind(input = inputs[[x]], share(Z, Z$variables$largest == x, "Largest fall in the estimate", g)))
}))))
hi <- rbind(cbind(input = inputs[["sbp"]], share(subset(d, sbp >= 140), "low_sbp", "Below 3%, adults with the factor", "Systolic BP 140 mmHg or higher")),
            cbind(input = inputs[["nonhdl"]], share(subset(d, nonhdl >= 190), "low_nonhdl", "Below 3%, adults with the factor", "Non-HDL cholesterol 190 mg/dL or higher")))
save_table(rbind(one, hi), "one_input_at_reference")

## The same adults under two inputs: paired difference with a design-based t interval.
pair <- function(Z, a, b, label) {
  Z$variables$z <- Z$variables[[a]] - Z$variables[[b]]; f <- svymean(~z, Z); ci <- confint(f, df = degf(Z)); A <- share(Z, a, a); B <- share(Z, b, b)
  data.frame(comparison = label, N = nrow(Z$variables), first = A$percent, first_lower = A$lower, first_upper = A$upper, first_nchs = A$meets_nchs, first_n = A$n,
             second = B$percent, second_lower = B$lower, second_upper = B$upper, second_nchs = B$meets_nchs, second_n = B$n, difference = 100 * coef(f)[[1]], lower = 100 * ci[1], upper = 100 * ci[2])
}
U <- G[["Untreated stage 2 BP"]]
save_table(rbind(pair(subset(U, nonhdl > 130), "low_sbp", "low_nonhdl", "Untreated stage 2 BP and non-HDL cholesterol above 130 mg/dL: systolic BP vs cholesterol"),
                 pair(subset(U, smoking == 1), "low_sbp", "low_smoking", "Untreated stage 2 BP and current smoking: systolic BP vs smoking"),
                 pair(G[["30-49"]], "low_nonhdl", "low_sbp", "Aged 30-49 years: cholesterol vs systolic BP")), "one_input_same_adults")

## Other systolic levels in adults with untreated stage 2 BP. The diastolic-only group has 1 design df.
u <- U$variables; lev <- list("120 mmHg" = with_input(u, "sbp"), "130 mmHg" = with_input(u, "sbp", sbp = 130), "10 mmHg lower" = within(u, sbp <- sbp - 10))
lv <- do.call(rbind, lapply(names(lev), function(k) share(U, ascvd(lev[[k]]) < .03, paste("Systolic BP", k), "All with untreated stage 2 BP")))
lv <- rbind(lv, do.call(rbind, lapply(AGE_GROUPS, function(g) share(subset(U, age_group == g), "low_sbp", "Systolic BP 120 mmHg", g))),
            share(subset(U, sbp >= 140), "low_sbp", "Systolic BP 120 mmHg", "Systolic BP 140 mmHg or higher"), share(subset(U, sbp < 140), "low_sbp", "Systolic BP 120 mmHg", "Diastolic BP only"))
save_table(lv, "untreated_stage2_systolic_levels")
nh <- pmax(u$nonhdl - 130, 0); mean_u <- function(x) { U$variables$x <- x; coef(svymean(~x, U))[[1]] }
save_table(data.frame(measure = c("systolic drop to 120, mmHg", "systolic drop, %", "non-HDL drop to 130, mg/dL", "non-HDL drop, %"),
                      mean = c(mean_u(u$sbp - pmin(u$sbp, 120)), mean_u(100 * (u$sbp - pmin(u$sbp, 120)) / u$sbp), mean_u(nh), mean_u(100 * nh / u$nonhdl))), "reference_step_size")

## Age at which the reference profile reaches 3%, at the band's median HDL cholesterol in each sex.
prof <- function(sex, age, hdl) data.frame(sex = sex, age = age, hdl = hdl, tc = hdl + 130, sbp = 120, egfr = 90, bmi = 25, smoking = 0, diabetes = 0, bp_tx = 0, statin = 0)
ages <- do.call(rbind, lapply(1:2, function(s) {
  h <- as.numeric(coef(svyquantile(~hdl, subset(d, sex == s), .5))); f <- function(a, hh) ascvd(prof(s, a, hh)) - .03
  data.frame(sex = c("Men", "Women")[s], median_hdl = h, age_3pct = uniroot(f, c(30, 79), hh = h, tol = 1e-8)$root,
             risk_at_49 = 100 * ascvd(prof(s, 49, h)), age_3pct_hdl20 = uniroot(f, c(30, 79), hh = 20, tol = 1e-8)$root, risk_at_49_hdl20 = 100 * ascvd(prof(s, 49, 20)))
}))
stopifnot(all(ages$risk_at_49_hdl20 < 3)); save_table(ages, "reference_profile_age")

## Years of age that untreated stage 2 BP is equivalent to.
target <- ascvd(u); U$variables$age_equiv <- sapply(seq_len(nrow(u)), function(i) { w <- with_input(u[i, ], "sbp")
  if (u$sbp[i] <= 120) return(0); uniroot(function(a) { w$age <- a; ascvd(w) - target[i] }, c(u$age[i], 120), tol = 1e-8)$root - u$age[i] })
q <- function(Z, g) { r <- svyquantile(~age_equiv, Z, c(.25, .5, .75), ci = TRUE)$age_equiv
  data.frame(group = g, n = nrow(Z$variables), median = r[2, 1], p25 = r[1, 1], p75 = r[3, 1], median_lower = r[2, 2], median_upper = r[2, 3]) }
save_table(do.call(rbind, c(list(q(U, "All ages")), lapply(AGE_GROUPS, function(g) q(subset(U, age_group == g), g)))), "age_equivalent")
cat("Recalculations written\n")
