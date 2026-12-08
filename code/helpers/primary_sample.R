# Analysis variables of the primary sample (NHANES 2011-March 2020, borderline PREVENT-ASCVD
# 3% to <5%, not using statins). Sourced by the primary-sample analysis scripts.

prepare_primary <- function(P) {
  aa <- ns(P$age, knots = c(50, 65), Boundary.knots = c(30, 79))
  P$std_age1 <- aa[, 1]; P$std_age2 <- aa[, 2]; P$std_age3 <- aa[, 3]
  P$any_threshold <- P$total_cvd10 >= .075 | P$heart_failure10 >= .05
  P$grp <- ifelse(!P$any_threshold, "Below both", ifelse(P$heart_failure10 >= .05, "HF threshold", "CVD only"))
  P$women <- as.numeric(P$sex == 2); P$nhwhite <- as.numeric(P$RIDRETH1 == 3); P$nhblack <- as.numeric(P$RIDRETH1 == 4)
  P$hispanic <- as.numeric(P$RIDRETH1 %in% c(1, 2)); P$other_race <- as.numeric(P$RIDRETH1 == 5)
  P$obesity <- as.numeric(P$bmi >= 30); P$low_egfr <- as.numeric(P$egfr < 60); P$albuminuria <- as.numeric(P$uacr >= 30)
  P$stage2 <- as.numeric(P$sbp >= 140 | P$dbp >= 90); P$untreated2 <- as.numeric(P$stage2 == 1 & P$bp_tx == 0)
  P$above_target <- as.numeric(P$bp_tx == 1 & (P$sbp >= 130 | P$dbp >= 80))
  P$unrecognized_dm <- ifelse(is.na(P$hba1c), NA, as.numeric(P$hba1c >= 6.5 & P$diabetes == 0))
  P$cvd_threshold <- P$total_cvd10 >= .075; P$hf_threshold <- P$heart_failure10 >= .05
  P$strict_ckm <- P$cvd_threshold & P$diabetes == 1              # diabetes treatment review
  P$strict_any <- P$path_bp | P$hf_threshold | P$strict_ckm       # at least one next step
  P$margin_cvd <- as.numeric(P$total_cvd10 >= .065 & P$total_cvd10 < .085)
  P$margin_hf <- as.numeric(P$heart_failure10 >= .04 & P$heart_failure10 < .05)
  P$hf_only <- as.numeric(P$hf_threshold & !P$cvd_threshold)
  P$bp_category <- with(P, ifelse(bp_tx == 1, ifelse(sbp >= 130 | dbp >= 80, "Treated, above target", "Treated, at target"),
                          ifelse(stage2 == 1, "Untreated stage 2",
                                 ifelse(st1, ifelse(diabetes == 1 | ckd, "Untreated stage 1, diabetes/kidney marker",
                                                    "Untreated stage 1, no diabetes/kidney marker"), "Untreated, below 130/80"))))
  P
}

## Full primary design and the primary-sample domain.
primary_designs <- function() {
  P <- prepare_primary(read_frame("primary_2011_2020"))
  D <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = P[P$analysis_weight > 0, ])
  d <- subset(D, domain_primary)
  stopifnot(nrow(d$variables) == 1383, table(d$variables$grp)[["CVD only"]] == 172, table(d$variables$grp)[["HF threshold"]] == 80)
  list(P = P, D = D, d = d)
}

## Table 1 variables.
table1_spec <- data.frame(
  variable = c("age", "women", "nhwhite", "nhblack", "hispanic", "other_race", "bmi", "obesity", "sbp", "dbp", "bp_tx",
               "tc", "hdl", "nonhdl", "diabetes", "hba1c", "smoking", "egfr", "low_egfr", "uacr", "albuminuria",
               "asc_pct", "cvd_pct", "hf_pct", "stage2", "untreated2"),
  label = c("Age, y", "Women, %", "Non-Hispanic White, %", "Non-Hispanic Black, %", "Hispanic, %", "Other race or ethnicity, %",
            "BMI, kg/m\u00b2", "BMI \u226530 kg/m\u00b2, %", "Systolic BP, mmHg", "Diastolic BP, mmHg", "Reported BP treatment, %",
            "Total cholesterol, mg/dL", "HDL cholesterol, mg/dL", "Non-HDL cholesterol, mg/dL", "Reported diabetes, %",
            "HbA1c, %", "Current smoking, %", "eGFR, mL/min/1.73 m\u00b2", "eGFR <60 mL/min/1.73 m\u00b2, %", "UACR, mg/g",
            "UACR \u226530 mg/g, %", "PREVENT-ASCVD, %", "PREVENT-CVD, %", "PREVENT-HF, %", "Measured stage 2 BP, %",
            "Untreated stage 2 BP, %"),
  type = c("mean", "prop", "prop", "prop", "prop", "prop", "mean", "prop", "mean", "mean", "prop", "mean", "mean", "mean",
           "prop", "mean", "prop", "mean", "prop", "quantile", "prop", "quantile", "quantile", "quantile", "prop", "prop"))
