# Analytic extract of the primary sample (n=1,383) with its survey design variables, and its data
# dictionary, for the Supplementary Data file.
#   data/analytic/primary_sample.csv
#   data/dictionary/primary_sample_dictionary.csv
# Confidence intervals in the paper use the design built on all 42,995 examination records of
# 2011-March 2020 (data/analytic/primary_2011_2020.rds) with the primary sample as a domain.

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
P <- prepare_primary(read_frame("primary_2011_2020"))
d <- P[P$domain_primary %in% TRUE, ]
stopifnot(nrow(d) == 1383, !anyDuplicated(d$SEQN))
d <- d[order(d$SEQN), ]

rel <- c(`2011` = "2011-2012", `2013` = "2013-2014", `2015` = "2015-2016", `2017_March2020` = "2017-March 2020")
race <- c("Mexican American", "Other Hispanic", "Non-Hispanic White", "Non-Hispanic Black", "Other race or multiracial")
yn <- function(x) as.integer(x %in% c(1, TRUE))
D <- "DEMO_G, DEMO_H, DEMO_I, P_DEMO"
RX <- "RXQ_RX_G, RXQ_RX_H, RXQ_RX_I, P_RXQ_RX with RXQ_DRUG"
TG <- "TRIGLY_G, TRIGLY_H, TRIGLY_I, P_TRIGLY"
spec <- list(
  list("seqn", d$SEQN, "Respondent sequence number", "Integer", D, "SEQN"),
  list("release", unname(rel[d$cycle]), "NHANES release", "2011-2012; 2013-2014; 2015-2016; 2017-March 2020 (prepandemic file)", D, "File release"),
  list("sdmvstra", d$SDMVSTRA, "Masked variance pseudo-stratum", "Integer", D, "SDMVSTRA"),
  list("sdmvpsu", d$SDMVPSU, "Masked variance pseudo-PSU", "Integer, nested within stratum", D, "SDMVPSU"),
  list("exam_weight_released", d$weight_native, "Examination weight as released", "Persons", D, "WTMEC2YR (2011-2016); WTMECPRP (2017-March 2020)"),
  list("analysis_weight", d$analysis_weight, "Pooled examination weight used in the analysis", "WTMEC2YR x 2/9.2 (2011-2016); WTMECPRP x 3.2/9.2 (2017-March 2020)", D, "WTMEC2YR; WTMECPRP"),
  list("fasting_weight_released", d$fast_weight_native, "Fasting subsample weight as released", "Persons; missing outside the fasting subsample", TG, "WTSAF2YR (2011-2016); WTSAFPRP (2017-March 2020)"),
  list("fasting_weight", d$fast_weight, "Pooled fasting subsample weight used for LDL-C and triglyceride estimates", "WTSAF2YR x 2/9.2; WTSAFPRP x 3.2/9.2", TG, "WTSAF2YR; WTSAFPRP"),
  list("age_years", d$age, "Age at screening", "Years (30-79)", D, "RIDAGEYR"),
  list("sex", ifelse(d$sex == 1, "Male", "Female"), "Sex", "Male; Female", D, "RIAGENDR (1 male, 2 female)"),
  list("race_ethnicity", race[d$RIDRETH1], "Race and Hispanic origin", paste(race, collapse = "; "), D, "RIDRETH1 (1-5)"),
  list("total_cholesterol_mg_dl", d$tc, "Total cholesterol", "mg/dL", "TCHOL_G, TCHOL_H, TCHOL_I, P_TCHOL", "LBXTC"),
  list("hdl_cholesterol_mg_dl", d$hdl, "HDL cholesterol", "mg/dL", "HDL_G, HDL_H, HDL_I, P_HDL", "LBDHDD"),
  list("non_hdl_cholesterol_mg_dl", d$nonhdl, "Non-HDL cholesterol", "mg/dL; total minus HDL cholesterol", "TCHOL, HDL files", "LBXTC - LBDHDD"),
  list("systolic_bp_mmhg", d$sbp, "Systolic blood pressure", "mmHg; mean of readings 2-4 when more than one reading (2011-2016, auscultatory); mean of all valid readings (2017-March 2020, oscillometric)",
       "BPX_G, BPX_H, BPX_I, P_BPXO", "BPXSY1-BPXSY4; BPXOSY1-BPXOSY3"),
  list("diastolic_bp_mmhg", d$dbp, "Diastolic blood pressure", "mmHg; same reading rules as systolic BP; zero kept only when every reading is zero",
       "BPX_G, BPX_H, BPX_I, P_BPXO", "BPXDI1-BPXDI4; BPXODI1-BPXODI3"),
  list("bmi_kg_m2", d$bmi, "Body mass index", "kg/m2", "BMX_G, BMX_H, BMX_I, P_BMX", "BMXBMI"),
  list("serum_creatinine_mg_dl", d$scr, "Serum creatinine as released", "mg/dL", "BIOPRO_G, BIOPRO_H, BIOPRO_I, P_BIOPRO", "LBXSCR"),
  list("egfr_ml_min_1_73m2", d$egfr, "Estimated GFR, 2021 CKD-EPI creatinine equation without race", "mL/min/1.73 m2", "BIOPRO files; DEMO files", "LBXSCR, RIDAGEYR, RIAGENDR"),
  list("egfr_bridged_ml_min_1_73m2", ifelse(d$special, d$egfr_historical, NA), "Estimated GFR with creatinine bridged to the earlier analyzer (sensitivity analysis)",
       "mL/min/1.73 m2; 1.051 x LBXSCR - 0.06945; 2017-March 2020 only", "P_BIOPRO; P_DEMO", "LBXSCR, RIDAGEYR, RIAGENDR"),
  list("uacr_mg_g", d$uacr, "Urine albumin-to-creatinine ratio", "mg/g; 100 x urine albumin (mg/L) / urine creatinine (mg/dL)", "ALB_CR_G, ALB_CR_H, ALB_CR_I, P_ALB_CR", "URXUMA, URXUCR"),
  list("hba1c_pct", d$hba1c, "Glycated hemoglobin", "%", "GHB_G, GHB_H, GHB_I, P_GHB", "LBXGH"),
  list("ldl_cholesterol_mg_dl", d$ldl, "LDL cholesterol (Friedewald), fasting subsample", "mg/dL; missing outside the fasting subsample", TG, "LBDLDL"),
  list("triglycerides_mg_dl", d$tg, "Triglycerides, fasting subsample", "mg/dL; missing outside the fasting subsample", TG, "LBXTR"),
  list("diabetes", yn(d$diabetes), "Reported diabetes diagnosis (PREVENT input)", "1 = yes (DIQ010 = 1); 0 = no or borderline (DIQ010 = 2 or 3)", "DIQ_G, DIQ_H, DIQ_I, P_DIQ", "DIQ010"),
  list("current_smoking", yn(d$smoking), "Current smoking (PREVENT input)", "1 = SMQ020 = 1 and SMQ040 = 1 or 2; 0 = never (SMQ020 = 2) or former (SMQ040 = 3)", "SMQ_G, SMQ_H, SMQ_I, P_SMQ", "SMQ020, SMQ040"),
  list("bp_treatment_reported", yn(d$bp_tx), "Reported current antihypertensive medication (PREVENT input)", "1 = BPQ050A = 1; 0 = BPQ050A = 2, or no diagnosis or no prescription (BPQ020 = 2, or BPQ040A = 2)", "BPQ_G, BPQ_H, BPQ_I, P_BPQ", "BPQ020, BPQ040A, BPQ050A"),
  list("told_high_bp", d$told_high_bp, "Ever told by a doctor or other health professional of high blood pressure",
       "Yes = BPQ020 = 1; No = BPQ020 = 2; missing = refused, don't know (BPQ020 = 7 or 9) or not answered", "BPQ_G, BPQ_H, BPQ_I, P_BPQ", "BPQ020"),
  list("statin_use", yn(d$statin), "Current statin use (PREVENT input; 0 for every primary-sample participant)", "1 = statin in the 30-day prescription inventory; 0 = no statin", RX, "RXDUSE, RXDDRUG, RXDDRGID; Multum class 173"),
  list("bp_medication_inventory", yn(d$bp_rx), "Antihypertensive drug in the prescription inventory", "1 = yes; 0 = no; Multum classes 42, 43, 44, 47, 48, 49, 55, 56, 342, 482, hydralazine, minoxidil", RX, "RXDUSE, RXDDRGID"),
  list("diabetes_medication_inventory", yn(d$diabetes_rx), "Antidiabetic drug in the prescription inventory", "1 = yes; 0 = no; Multum class 99", RX, "RXDUSE, RXDDRGID"),
  list("prevent_ascvd_10y_pct", 100 * d$ascvd10, "PREVENT 10-year ASCVD risk, base equation", "%; borderline range 3 to <5", "Derived", "PREVENT inputs above"),
  list("prevent_cvd_10y_pct", 100 * d$total_cvd10, "PREVENT 10-year total CVD risk, base equation", "%", "Derived", "PREVENT inputs above"),
  list("prevent_hf_10y_pct", 100 * d$heart_failure10, "PREVENT 10-year heart failure risk, base equation", "%", "Derived", "PREVENT inputs above"),
  list("cvd_threshold", yn(d$cvd), "PREVENT-CVD at or above 7.5%", "1 = yes; 0 = no", "Derived", "prevent_cvd_10y_pct"),
  list("hf_threshold", yn(d$hf), "PREVENT-HF at or above 5%", "1 = yes; 0 = no", "Derived", "prevent_hf_10y_pct"),
  list("threshold_group", c(S1 = "Below both", S2 = "HF only", S3 = "CVD only", S4 = "Both")[as.character(d$state)], "Joint threshold status",
       "Below both; CVD only; HF only; Both", "Derived", "cvd_threshold, hf_threshold"),
  list("kidney_marker", yn(d$ckd), "eGFR <60 mL/min/1.73 m2 or UACR >=30 mg/g", "1 = yes; 0 = no or not measured", "Derived", "egfr_ml_min_1_73m2, uacr_mg_g"),
  list("bp_category", d$bp_category, "Measured BP category", "Treated, at target; Treated, above target (>=130/80); Untreated stage 2 (>=140/90); Untreated stage 1 with or without diabetes or kidney marker; Untreated, below 130/80",
       "Derived", "systolic_bp_mmhg, diastolic_bp_mmhg, bp_treatment_reported, diabetes, kidney_marker"),
  list("earlier_bp_treatment_assessment", yn(d$path_bp), "Potential next step: untreated stage 1 BP without diabetes or kidney marker and PREVENT-CVD >=7.5%", "1 = yes; 0 = no", "Derived", "bp_category, cvd_threshold"),
  list("hf_testing_consideration", yn(d$path_hf), "Potential next step: PREVENT-HF >=5%", "1 = yes; 0 = no", "Derived", "hf_threshold"),
  list("diabetes_treatment_review", yn(d$strict_ckm), "Potential next step: reported diabetes and PREVENT-CVD >=7.5%", "1 = yes; 0 = no", "Derived", "diabetes, cvd_threshold"),
  list("at_least_one_next_step", yn(d$strict_any), "At least one of the three potential next steps", "1 = yes; 0 = no", "Derived", "next-step variables above")
)
out <- as.data.frame(setNames(lapply(spec, `[[`, 2), sapply(spec, `[[`, 1)), stringsAsFactors = FALSE)
dict <- data.frame(variable = sapply(spec, `[[`, 1), label = sapply(spec, `[[`, 3), units_coding = sapply(spec, `[[`, 4),
                   source_nhanes_file = sapply(spec, `[[`, 5), source_nhanes_variable = sapply(spec, `[[`, 6))
stopifnot(nrow(out) == 1383, identical(names(out), dict$variable), all(out$statin_use == 0),
          sum(out$cvd_threshold) == 233, sum(out$hf_threshold) == 80)
write.csv(out, file.path(paths$analytic, "primary_sample.csv"), row.names = FALSE, na = "")
write.csv(dict, file.path(paths$dictionary, "primary_sample_dictionary.csv"), row.names = FALSE, na = "")
cat("Analytic extract:", nrow(out), "rows,", ncol(out), "variables\n")
