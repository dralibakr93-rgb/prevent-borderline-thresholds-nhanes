# Derive one participant-level frame per NHANES release of the primary period: PREVENT inputs,
# eligibility, survey weights, medication classes and PREVENT risks.
# Writes data/derived/nhanes_scored.rds with two frames:
#   cycles_2011_2016       NHANES 2011-2012, 2013-2014 and 2015-2016
#   prepandemic_2017_2020  NHANES 2017-March 2020 prepandemic file (P_ files)

source("code/00_setup.R")
raw <- readRDS(file.path(paths$derived, "nhanes_raw.rds"))

build_cycle <- function(year, special = FALSE) {
  cycle <- if (special) "2017_March2020" else as.character(year)
  dat <- raw$components[[cycle]]
  stem <- function(x) names(dat)[startsWith(names(dat), paste0(if (special) "P_" else "", x))][1]
  demo_name <- stem("DEMO"); rx_name <- stem("RXQ_RX")
  d <- dat[[demo_name]]
  stopifnot(!anyDuplicated(d$SEQN)); start_n <- nrow(d)
  keep_demo <- c("SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "RIDRETH3", "DMDEDUC2", "INDFMPIR", "RIDEXPRG",
                 "RIDSTATR", "SDMVSTRA", "SDMVPSU", "WTMEC2YR", "WTMECPRP")
  d <- d[, intersect(keep_demo, names(d)), drop = FALSE]
  ## Every other component has one row per participant; only the variables used are joined.
  want_pattern <- paste0("^(SEQN|BMXBMI|BPXSY[1-4]|BPXDI[1-4]|BPXOSY[1-3]|BPXODI[1-3]|BPQ020|BPQ040A|BPQ050A|",
                         "SMQ020|SMQ040|DIQ010|MCQ160[B-F]|LBXTC|LBDHDD|",
                         "LBXSCR|URXUMA|URXUCR|LBXGH|LBDLDL|LBXTR|WTSAF2YR|WTSAFPRP)$")
  for (n in setdiff(names(dat), c(demo_name, rx_name))) {
    z <- dat[[n]]
    stopifnot(!anyDuplicated(z$SEQN))
    z <- z[, grepl(want_pattern, names(z)), drop = FALSE]
    stopifnot(!length(setdiff(intersect(names(z), names(d)), "SEQN")))
    d <- left_join(d, z, by = "SEQN")
  }
  d <- left_join(d, collapse_rx(dat[[rx_name]]), by = "SEQN")
  stopifnot(nrow(d) == start_n, !anyDuplicated(d$SEQN))
  d$cycle <- cycle; d$year <- year; d$special <- special
  d$age <- d$RIDAGEYR; d$sex <- d$RIAGENDR; d$bmi <- getv(d, "BMXBMI"); d$tc <- getv(d, "LBXTC")
  d$hdl <- getv(d, "LBDHDD"); d$hdl_source <- "LBDHDD"

  ## Blood pressure: auscultatory cycles omit the first usable reading; the prepandemic
  ## oscillometric file uses every valid reading.
  sys <- if (special) paste0("BPXOSY", 1:3) else paste0("BPXSY", 1:4)
  dia <- if (special) paste0("BPXODI", 1:3) else paste0("BPXDI", 1:4)
  sm <- sapply(sys, function(n) getv(d, n)); dm <- sapply(dia, function(n) getv(d, n))
  d$sbp_all <- apply(sm, 1, bpmean, omit = FALSE); d$sbp_omit <- apply(sm, 1, bpmean, omit = TRUE)
  d$dbp_all <- apply(dm, 1, bpmean, omit = FALSE, diastolic = TRUE)
  d$dbp_omit <- apply(dm, 1, bpmean, omit = TRUE, diastolic = TRUE)
  d$sbp <- if (special) d$sbp_all else d$sbp_omit
  d$dbp <- if (special) d$dbp_all else d$dbp_omit
  d$bp_method <- if (special) "oscillometric_all_valid" else "auscultatory_first_usable_omitted"

  ## Serum creatinine as released. scr_historical holds the NCHS backward Deming bridge to the
  ## earlier analyzer for the 2017-March 2020 file (1.051 x Cobas - 0.06945), used only in the
  ## bridging sensitivity analysis; the primary analysis keeps the released value.
  d$scr_raw <- getv(d, "LBXSCR"); d$scr_source <- "LBXSCR"; d$scr_historical <- d$scr_raw
  if (year == 2017) d$scr_historical <- 1.051 * d$scr_raw - .06945
  d$scr <- if (special) d$scr_raw else d$scr_historical
  d$egfr <- egfr(d$scr, d$age, d$sex)
  d$egfr_historical <- egfr(d$scr_historical, d$age, d$sex)
  d$egfr_released <- egfr(d$scr_raw, d$age, d$sex)
  d$uacr <- 100 * getv(d, "URXUMA") / getv(d, "URXUCR")    # mg/g: albumin mg/L over creatinine mg/dL
  d$hba1c <- getv(d, "LBXGH"); d$ldl <- getv(d, "LBDLDL"); d$tg <- getv(d, "LBXTR")

  ## Diabetes is a reported diagnosis; borderline is not a diagnosis.
  di <- getv(d, "DIQ010")
  d$diabetes <- case_when(di == 1 ~ 1, di %in% c(2, 3) ~ 0, TRUE ~ NA_real_)
  s1 <- getv(d, "SMQ020"); s2 <- getv(d, "SMQ040")
  d$smoking <- case_when(s1 == 1 & s2 %in% c(1, 2) ~ 1, s1 == 2 | (s1 == 1 & s2 == 3) ~ 0, TRUE ~ NA_real_)
  b1 <- getv(d, "BPQ020"); b2 <- getv(d, "BPQ040A"); b3 <- getv(d, "BPQ050A")
  d$bp_tx <- case_when(b3 == 1 ~ 1, b3 == 2 ~ 0, is.na(b3) & (b1 == 2 | (b1 == 1 & b2 == 2)) ~ 0, TRUE ~ NA_real_)
  ## Ever told by a doctor or other health professional of high BP (BPQ020); 7 and 9 are missing.
  d$told_high_bp <- case_when(b1 == 1 ~ "Yes", b1 == 2 ~ "No", TRUE ~ NA_character_)

  ## Reported CVD: congestive HF, coronary heart disease, angina, myocardial infarction, stroke.
  cv <- sapply(paste0("MCQ160", LETTERS[2:6]), function(n) getv(d, n))
  d$cvd_positive <- rowSums(cv == 1, na.rm = TRUE) > 0
  d$cvd_negative <- rowSums(cv == 2, na.rm = TRUE) == 5
  d$cvd_unknown <- !d$cvd_positive & !d$cvd_negative
  pg <- getv(d, "RIDEXPRG"); d$pregnant_known <- pg %in% 1
  pg_age <- d$age >= 20 & d$age <= 44
  d$pregnancy_unknown <- d$sex == 2 & pg_age & !(pg %in% c(1, 2))

  ## Examination and fasting weights as released (pooled in code/03_derive_samples.R).
  d$weight_native <- if (special) getv(d, "WTMECPRP") else getv(d, "WTMEC2YR")
  d$fast_weight_native <- if (special) getv(d, "WTSAFPRP") else getv(d, "WTSAF2YR")
  d$valid_design <- !is.na(d$weight_native) & d$weight_native > 0 & !is.na(d$SDMVSTRA) & !is.na(d$SDMVPSU)

  ## Clinical candidates: valid design, aged 30-79, no reported CVD, not known to be pregnant.
  d$age_eligible <- d$age >= 30 & d$age <= 79
  d$clinical_candidate <- d$valid_design & d$age_eligible & d$cvd_negative & !d$pregnant_known
  d$complete_inputs <- complete.cases(d[, prevent_inputs])
  d$in_input_range <- in_range(d)
  d$score_ready <- d$clinical_candidate & d$complete_inputs & d$in_input_range

  cat(cycle, nrow(d), "rows;", sum(d$score_ready), "with complete, in-range inputs\n")
  d
}

## Checks of the derivations against hand-calculated values.
stopifnot(bpmean(c(120, 130, 140)) == 135, bpmean(c(NA, 130)) == 130, bpmean(c(0, 0), diastolic = TRUE) == 0,
          bpmean(c(0, 80, 90), diastolic = TRUE) == 90, is.na(bpmean(c(NA, NA))))
stopifnot(abs(egfr(.9, 55, 1) - 100.8632) < .001, all(grepl(statin_pat, c("AMLODIPINE; ATORVASTATIN", "CERIVASTATIN SODIUM"))))

cat("PREVENT equations agree with the AHA calculator arithmetic; maximum difference",
    format(check_prevent_profiles(), digits = 3), "\n")

cycles_2011_2016 <- bind_rows(lapply(c(2011, 2013, 2015), build_cycle))
prepandemic <- build_cycle(2017, TRUE)
stopifnot(!anyDuplicated(cycles_2011_2016$SEQN), !anyDuplicated(prepandemic$SEQN))
cycles_2011_2016 <- score(cycles_2011_2016)
prepandemic <- score(prepandemic)

## Medication classes from the NHANES prescription drug dictionary (Multum classes):
## statins (173), antihypertensives (42, 43, 44, 47, 48, 49, 55, 56, 342, 482, plus hydralazine
## and minoxidil) and antidiabetic agents (99).
dictionary <- raw$files$RXQ_DRUG
stopifnot(!anyDuplicated(dictionary$RXDDRGID))
catcols <- grep("^RXD[DI]CI[1-6][ABC]$", names(dictionary), value = TRUE)
hit <- function(code) rowSums(dictionary[catcols] == code, na.rm = TRUE) > 0
dictionary$statin_class <- hit(173)
dictionary$bp_class <- Reduce(`|`, lapply(c(42, 43, 44, 47, 48, 49, 55, 56, 342, 482), hit)) |
  grepl("HYDRALAZINE|MINOXIDIL$", dictionary$RXDDRUG)
dictionary$diabetes_class <- hit(99)
medication_status <- function(cycle) {
  dat <- raw$components[[cycle]]
  z <- dat[[grep("RXQ_RX", names(dat), value = TRUE)]]
  use <- if ("RXDUSE" %in% names(z)) z$RXDUSE else z$RXD030
  drug <- if ("RXDDRUG" %in% names(z)) z$RXDDRUG else z$RXD240B
  j <- match(trimws(z$RXDDRGID), dictionary$RXDDRGID)
  namehit <- grepl(statin_pat, toupper(drug))
  ## An unresolved product is not confirmed nonuse; a statin-coded product is confirmed use.
  unknown <- is.na(drug) | trimws(drug) == "" | grepl(unresolved_pat, toupper(drug))
  rr <- data.frame(SEQN = z$SEQN, cycle = cycle, use = as.numeric(use), unknown = unknown,
                   hit = namehit | dictionary$statin_class[j] %in% TRUE,
                   bp = dictionary$bp_class[j] %in% TRUE, dm = dictionary$diabetes_class[j] %in% TRUE)
  rr %>% group_by(SEQN, cycle) %>%
    summarise(statin_reconciled = case_when(any(hit) ~ 1, all(use == 2 & !is.na(use)) ~ 0,
                                            all(use == 1 & !is.na(use)) & !any(unknown) ~ 0, TRUE ~ NA_real_),
              statin_uncertainty = any(unknown & use %in% 1) & !any(hit),
              bp_rx = case_when(any(bp) ~ 1, all(use == 2 & !is.na(use)) ~ 0,
                                all(use == 1 & !is.na(use)) & !any(unknown) ~ 0, TRUE ~ NA_real_),
              diabetes_rx = case_when(any(dm) ~ 1, all(use == 2 & !is.na(use)) ~ 0,
                                      all(use == 1 & !is.na(use)) & !any(unknown) ~ 0, TRUE ~ NA_real_),
              .groups = "drop")
}
rx <- bind_rows(lapply(raw$cycles$cycle, medication_status))
reconcile <- function(d) {
  j <- match(paste(d$cycle, d$SEQN), paste(rx$cycle, rx$SEQN)); stopifnot(!anyNA(j))
  d$statin_initial <- d$statin; d$statin <- rx$statin_reconciled[j]
  d$statin_uncertainty <- rx$statin_uncertainty[j]; d$bp_rx <- rx$bp_rx[j]; d$diabetes_rx <- rx$diabetes_rx[j]
  rescore(d)
}
cycles_2011_2016 <- reconcile(cycles_2011_2016)
prepandemic <- reconcile(prepandemic)

saveRDS(list(cycles_2011_2016 = cycles_2011_2016, prepandemic_2017_2020 = prepandemic),
        file.path(paths$derived, "nhanes_scored.rds"))
cat("2011-2016:", nrow(cycles_2011_2016), "participants,", sum(cycles_2011_2016$score_ready),
    "with complete, in-range inputs; 2017-March 2020:", nrow(prepandemic), "participants\n")
