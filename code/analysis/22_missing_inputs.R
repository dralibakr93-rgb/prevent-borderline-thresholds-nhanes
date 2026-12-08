# Missing and out-of-range PREVENT inputs among the clinical candidates of 2011-March 2020, the
# characteristics of candidates by input status, and the specification of the imputation model
# (Results, study population; Supplementary Figure S2; Supplementary Tables S2 and S3).
# Requires missing_input_imputation_diagnostics.csv from 19_missing_input_imputation.R.
# Writes: missing_inputs_by_variable.csv, missing_inputs_patterns.csv, imputation_model.csv,
#         candidates_by_input_status.csv

source("code/00_setup.R")
source("code/helpers/imputation.R")
K <- read_frame("primary_2011_2020")
a <- K[K$clinical_candidate %in% TRUE, ]
ex <- read_table("exclusions"); ge <- function(i) ex$n[ex$item == i]
stopifnot(nrow(a) == ge("clinical_candidates"))
w <- a$analysis_weight

## 1. Missing and out-of-range values, one row per PREVENT input.
inputs <- data.frame(
  variable = c("egfr", "tc", "hdl", "sbp", "statin", "bmi", "bp_tx", "smoking", "diabetes", "age", "sex"),
  label = c("eGFR (serum creatinine)", "Total cholesterol", "HDL cholesterol", "Systolic BP", "Statin use (prescription inventory)",
            "Body mass index", "Antihypertensive treatment", "Current smoking", "Reported diabetes", "Age", "Sex"),
  lo = c(15, 130, 20, 90, NA, 18.5, NA, NA, NA, NA, NA), hi = c(140, 320, 100, 200, NA, 39.9, NA, NA, NA, NA, NA),
  unit = c("mL/min/1.73 m2", "mg/dL", "mg/dL", "mmHg", "", "kg/m2", "", "", "", "", ""))
stopifnot(setequal(inputs$variable, prevent_inputs))
by_var <- do.call(rbind, lapply(seq_len(nrow(inputs)), function(i) {
  x <- a[[inputs$variable[i]]]; m <- is.na(x); lo <- inputs$lo[i]; hi <- inputs$hi[i]; ranged <- !is.na(lo)
  below <- if (ranged) sum(!m & x < lo) else NA_integer_; above <- if (ranged) sum(!m & x > hi) else NA_integer_
  data.frame(variable = inputs$variable[i], label = inputs$label[i], candidates = nrow(a),
             missing_n = sum(m), missing_percent = 100 * mean(m), missing_weighted_percent = 100 * sum(w[m]) / sum(w),
             accepted_range = if (ranged) paste0(lo, "-", hi, " ", inputs$unit[i]) else "",
             below_range_n = below, above_range_n = above, outside_range_n = below + above,
             outside_range_percent = 100 * (below + above) / nrow(a))
}))
any_missing <- !a$complete_inputs; any_out <- !in_range_observed(a)
total <- data.frame(variable = "any", label = "At least one input", candidates = nrow(a), missing_n = sum(any_missing),
                    missing_percent = 100 * mean(any_missing), missing_weighted_percent = 100 * sum(w[any_missing]) / sum(w),
                    accepted_range = "", below_range_n = NA_integer_, above_range_n = NA_integer_,
                    outside_range_n = sum(any_out), outside_range_percent = 100 * mean(any_out))
stopifnot(total$missing_n == ge("missing_inputs"), total$outside_range_n == ge("any_observed_out_of_range"),
          sum(any_out & !any_missing) == ge("outside_ranges_complete"), sum(any_out & any_missing) == ge("missing_and_out_of_range_observed"),
          by_var$above_range_n[by_var$variable == "bmi"] == ge("BMI_ge40_all_candidates"),
          by_var$missing_n[by_var$variable %in% c("age", "sex")] == 0)
save_table(rbind(total, by_var), "missing_inputs_by_variable")

## 2. Patterns: which inputs were missing together (candidates with at least one missing input).
grp <- list("Blood sample (total cholesterol, HDL cholesterol or creatinine)" = c("tc", "hdl", "egfr"), "Systolic BP" = "sbp",
            "Body mass index" = "bmi", "Statin use" = "statin", "Questionnaire (diabetes, smoking or BP treatment)" = c("diabetes", "smoking", "bp_tx"))
gm <- sapply(grp, function(v) rowSums(is.na(a[, v, drop = FALSE])) > 0)
pat <- apply(gm[any_missing, , drop = FALSE], 1, function(r) paste(names(grp)[r], collapse = " + "))
pt <- as.data.frame(table(pattern = pat), stringsAsFactors = FALSE); pt <- pt[order(-pt$Freq), ]
names(pt)[2] <- "n"; pt$percent_of_candidates_with_missing_input <- 100 * pt$n / sum(any_missing)
nm <- rowSums(is.na(a[, prevent_inputs]))
stopifnot(sum(pt$n) == sum(any_missing))
save_table(rbind(pt, data.frame(pattern = paste("Number of missing inputs:", c("1", "2", "3 or more")),
                                n = c(sum(nm == 1), sum(nm == 2), sum(nm >= 3)),
                                percent_of_candidates_with_missing_input = 100 * c(sum(nm == 1), sum(nm == 2), sum(nm >= 3)) / sum(any_missing))),
           "missing_inputs_patterns")

## 3. Imputation model: every variable in the chained equations, its role and its missing values.
z <- imputation_data(a, "analysis_weight"); im <- imputation_methods(z)
dg <- read_table("missing_input_imputation_diagnostics")
spec <- data.frame(
  variable = c("age", "sex", "tc", "hdl", "sbp", "log_scr", "bmi", "diabetes", "smoking", "bp_tx", "statin", "dbp", "log_uacr",
               "hba1c", "pir", "education", "race", "log_weight", "cluster_id"),
  label = c("Age", "Sex", "Total cholesterol", "HDL cholesterol", "Systolic BP", "Serum creatinine (log scale; gives eGFR)", "Body mass index",
            "Reported diabetes", "Current smoking", "Antihypertensive treatment", "Statin use", "Diastolic BP", "UACR (log scale)",
            "HbA1c", "Income-to-poverty ratio", "Education (five levels)", "Race and ethnicity (five groups)", "Examination weight (log scale)",
            "Primary sampling unit within stratum (fixed effect)"),
  role = c(rep("PREVENT input", 11), rep("Needed for BP categories and next steps", 2), rep("Auxiliary predictor", 4), rep("Survey design", 2)))
stopifnot(setequal(spec$variable, names(z)))
spec$missing_n <- sapply(spec$variable, function(v) sum(is.na(z[[v]])))
spec$missing_percent <- 100 * spec$missing_n / nrow(z)
spec$imputed <- im$method[spec$variable] == "pmm_fe"
spec$method <- ifelse(spec$imputed, "Predictive mean matching, 5 donors", "Complete; predictor only")
spec$predictors <- ifelse(spec$imputed, "All other variables in this table", "")
spec$Rhat_chain_mean <- dg$Rhat_chain_mean[match(spec$variable, dg$variable)]
stopifnot(all(spec$missing_n[spec$imputed] == dg$missing[match(spec$variable[spec$imputed], dg$variable)]), all(spec$imputed == (spec$missing_n > 0)))
save_table(spec, "imputation_model")

## 4. Characteristics of the clinical candidates by input status (survey-weighted).
K$input_status <- ifelse(!(K$clinical_candidate %in% TRUE), NA,
                         ifelse(K$score_ready %in% TRUE, "Complete inputs within accepted ranges",
                                ifelse(!K$complete_inputs, "Missing at least one input", "Complete inputs, at least one outside accepted ranges")))
K$women <- as.numeric(K$sex == 2); K$nhwhite <- as.numeric(K$RIDRETH1 == 3); K$nhblack <- as.numeric(K$RIDRETH1 == 4)
K$hispanic <- as.numeric(K$RIDRETH1 %in% c(1, 2)); K$other_race <- as.numeric(K$RIDRETH1 == 5)
D <- primary_design(K)
vars <- data.frame(variable = c("age", "women", "nhwhite", "nhblack", "hispanic", "other_race", "bmi", "sbp", "tc", "hdl", "egfr", "diabetes", "bp_tx", "smoking", "statin"),
                   label = c("Age, y", "Women, %", "Non-Hispanic White, %", "Non-Hispanic Black, %", "Hispanic, %", "Other race or ethnicity, %",
                             "BMI, kg/m2", "Systolic BP, mmHg", "Total cholesterol, mg/dL", "HDL cholesterol, mg/dL", "eGFR, mL/min/1.73 m2",
                             "Reported diabetes, %", "Reported BP treatment, %", "Current smoking, %", "Statin use, %"),
                   type = c("mean", rep("prop", 5), rep("mean", 5), rep("prop", 4)))
status <- c("Complete inputs within accepted ranges", "Missing at least one input", "Complete inputs, at least one outside accepted ranges")
cs <- do.call(rbind, lapply(status, function(s) {
  Ds <- subset(D, input_status %in% s)
  do.call(rbind, lapply(seq_len(nrow(vars)), function(i) {
    v <- vars$variable[i]; x <- Ds$variables[[v]]; Dv <- Ds[!is.na(x), ]; f <- as.formula(paste0("~", v))
    m <- as.numeric(coef(svymean(f, Dv))); sdv <- if (vars$type[i] == "mean") sqrt(as.numeric(coef(svyvar(f, Dv)))) else NA_real_
    data.frame(input_status = s, group_n = nrow(Ds$variables), variable = v, label = vars$label[i], type = vars$type[i],
               observed_n = sum(!is.na(x)), value = if (vars$type[i] == "prop") 100 * m else m, sd = sdv)
  }))
}))
stopifnot(cs$group_n[cs$input_status == status[1]][1] == sum(K$score_ready %in% TRUE),
          cs$group_n[cs$input_status == status[2]][1] == ge("missing_inputs"), cs$group_n[cs$input_status == status[3]][1] == ge("outside_ranges_complete"))
save_table(cs, "candidates_by_input_status")
cat("Missing inputs:", total$missing_n, "of", nrow(a), "candidates; outside accepted ranges (observed):", total$outside_range_n, "\n")
