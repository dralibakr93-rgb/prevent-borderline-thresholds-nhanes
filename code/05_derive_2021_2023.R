# Derive the confirmation sample from NHANES August 2021-August 2023 with the rules of the primary
# sample (code/03_derive_nhanes.R). Three definitions follow the changes in this release:
#   medicines  no drug names were collected, so adults reporting current use of prescribed medicine to
#              lower cholesterol (BPQ101D) take the place of statin users;
#   treatment  BPQ150 replaces BPQ050A and is asked of every adult ever told of high BP;
#   weights    the phlebotomy weight (WTPH2YR), which NCHS recommends for analyses of blood analytes.
# BP is the mean of all oscillometric readings, as in 2017-March 2020. Total cholesterol, HDL cholesterol
# and creatinine are used as released (NCHS recommends no adjustment for the analyzer change).
# Writes: data/derived/confirmation_2021_2023.rds, data/analytic/confirmation_sample_2021_2023.csv

source("code/00_setup.R")
read_l <- function(stem, vars) { d <- as.data.frame(read_xpt(file.path(paths$raw_nhanes, paste0(stem, "_L.xpt")))); stopifnot(!anyDuplicated(d$SEQN)); d[c("SEQN", vars)] }
d <- Reduce(function(a, b) left_join(a, b, by = "SEQN"), list(
  read_l("DEMO", c("RIDAGEYR", "RIAGENDR", "RIDRETH1", "RIDEXPRG", "SDMVSTRA", "SDMVPSU", "WTMEC2YR")),
  read_l("BMX", "BMXBMI"), read_l("BPXO", c(paste0("BPXOSY", 1:3), paste0("BPXODI", 1:3))),
  read_l("BPQ", c("BPQ020", "BPQ150", "BPQ101D")), read_l("SMQ", c("SMQ020", "SMQ040")), read_l("DIQ", "DIQ010"),
  read_l("MCQ", paste0("MCQ160", c("B", "C", "D", "E", "F"))), read_l("TCHOL", c("WTPH2YR", "LBXTC")), read_l("HDL", "LBDHDD"), read_l("BIOPRO", "LBXSCR")))
stopifnot(!anyDuplicated(d$SEQN))

d$cycle <- "2021_2023"; d$special <- TRUE
d$age <- d$RIDAGEYR; d$sex <- d$RIAGENDR; d$bmi <- d$BMXBMI; d$tc <- d$LBXTC; d$hdl <- d$LBDHDD; d$scr <- d$LBXSCR
d$sbp <- apply(d[paste0("BPXOSY", 1:3)], 1, bpmean, omit = FALSE)
d$dbp <- apply(d[paste0("BPXODI", 1:3)], 1, bpmean, omit = FALSE, diastolic = TRUE)
d$egfr <- egfr(d$scr, d$age, d$sex)
d$diabetes <- case_when(d$DIQ010 == 1 ~ 1, d$DIQ010 %in% c(2, 3) ~ 0, TRUE ~ NA_real_)
d$smoking <- case_when(d$SMQ020 == 1 & d$SMQ040 %in% c(1, 2) ~ 1, d$SMQ020 == 2 | (d$SMQ020 == 1 & d$SMQ040 == 3) ~ 0, TRUE ~ NA_real_)
d$bp_tx <- case_when(d$BPQ150 == 1 ~ 1, d$BPQ150 == 2 ~ 0, is.na(d$BPQ150) & d$BPQ020 == 2 ~ 0, TRUE ~ NA_real_)
d$statin <- case_when(d$BPQ101D == 1 ~ 1, d$BPQ101D == 2 ~ 0, TRUE ~ NA_real_)
cv <- d[paste0("MCQ160", c("B", "C", "D", "E", "F"))]
d$cvd_negative <- rowSums(cv == 2, na.rm = TRUE) == 5
d$weight_phlebotomy <- ifelse(is.na(d$WTPH2YR), 0, d$WTPH2YR); d$weight_examination <- d$WTMEC2YR
d$age_eligible <- d$age >= 30 & d$age <= 79
d$clinical_candidate <- d$weight_examination > 0 & d$age_eligible & d$cvd_negative & !(d$RIDEXPRG %in% 1)
d$complete_inputs <- complete.cases(d[prevent_inputs]); d$in_input_range <- in_range(d)
d$score_ready <- d$clinical_candidate & d$complete_inputs & d$in_input_range
d <- score(d)
d$band <- d$score_ready & d$ascvd10 >= .03 & d$ascvd10 < .05; d$band[is.na(d$band)] <- FALSE
d$domain <- d$band & d$statin %in% 0
stopifnot(all(d$weight_phlebotomy[d$score_ready] > 0))
saveRDS(d, file.path(paths$derived, "confirmation_2021_2023.rds"))

x <- d[d$domain, ]
out <- data.frame(seqn = x$SEQN, sdmvstra = x$SDMVSTRA, sdmvpsu = x$SDMVPSU, weight_phlebotomy = x$weight_phlebotomy, weight_examination = x$weight_examination,
                  age = x$age, sex = c("Men", "Women")[x$sex], systolic_bp = x$sbp, diastolic_bp = x$dbp, bp_treatment = x$bp_tx, told_high_bp = as.numeric(x$BPQ020 == 1),
                  total_cholesterol = x$tc, hdl_cholesterol = x$hdl, egfr = x$egfr, bmi = x$bmi, smoking = x$smoking, diabetes = x$diabetes,
                  prevent_ascvd = x$ascvd10, prevent_cvd = x$total_cvd10, prevent_hf = x$heart_failure10,
                  untreated_stage2 = as.numeric(x$bp_tx == 0 & (x$sbp >= 140 | x$dbp >= 90)))
write.csv(out[order(out$seqn), ], file.path(paths$analytic, "confirmation_sample_2021_2023.csv"), row.names = FALSE, na = "")
cat("NHANES 2021-2023:", sum(d$clinical_candidate), "eligible;", sum(d$score_ready), "with complete, in-range inputs;", sum(d$band), "borderline;", nrow(x), "taking no cholesterol medicine\n")
