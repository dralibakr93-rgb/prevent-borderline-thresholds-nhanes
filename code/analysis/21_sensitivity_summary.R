# Sensitivity analyses of the three study measures (Supplementary Figure S3): adults meeting either
# PREVENT threshold (PREVENT-CVD >=7.5% or PREVENT-HF >=5%); untreated BP in the stage 2 range (no
# reported BP treatment and measured BP >=140/90 mmHg, as in Table 2); and, among adults with
# untreated stage 2 BP, the share below both thresholds. Scenarios s01-s12 are defined in the
# README and in Code_Rebuild_Notes.md. Every design is the full 2011-March 2020 design (or the full
# fasting-subsample design for s05) with the scenario sample as a domain.
# Requires data/derived/primary_imputations.rds from 19_missing_input_imputation.R (s02).
# Writes: sensitivity_summary.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
source("code/helpers/imputation.R")
source("code/helpers/domain_summaries.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs(); D <- pd$D; P <- D$variables
stopifnot(nrow(P) == 42995, degf(D) == 72, sum(P$domain_primary) == 1383)
KG <- "Korn-Graubard 95% CI with design df"

## Korn-Graubard estimate of z among rows with keep TRUE and z observed.
kg_row <- function(S, keep, z, measure) {
  S$variables$.k <- keep %in% TRUE & !is.na(z); S$variables$.z <- as.numeric(z)
  Z <- subset(S, .k); Z$variables$z <- Z$variables$.z; r <- kg(Z, measure)
  data.frame(measure = measure, n = r$n, N = r$N, percent = r$percent, lower = r$lower, upper = r$upper,
             NCHS_status = r$NCHS_status, interval_method = KG)
}
three <- function(S, dom, either, u2) rbind(
  kg_row(S, dom, either, "either_threshold"),
  kg_row(S, dom, u2, "untreated_stage2"),
  kg_row(S, dom & u2 %in% 1, !either, "share_untreated_stage2_below_both"))
res <- list()
add <- function(id, label, dom, rows, note = "") {
  rows <- cbind(scenario_id = id, scenario_label = label, sample_n = sum(dom %in% TRUE), rows, note = note)
  res[[id]] <<- rows
}
borderline <- function(d) d$score_ready %in% TRUE & d$ascvd10 >= .03 & d$ascvd10 < .05
either_of <- function(d) d$total_cvd10 >= .075 | d$heart_failure10 >= .05
untreated2_of <- function(d) as.numeric(d$bp_tx %in% 0 & (d$sbp >= 140 | d$dbp >= 90))

## s01 Primary analysis.
add("s01", "Primary analysis", P$domain_primary, three(D, P$domain_primary, P$any_threshold, P$untreated2))

## s02 Multiple imputation of missing inputs: the 20 completed datasets of 19_missing_input_imputation.R;
## eGFR, the three risks, borderline status, BP category and thresholds recomputed in each dataset;
## Rubin's rules on the logit scale.
a <- P[P$clinical_candidate %in% TRUE, ]
z <- imputation_data(a, "analysis_weight")
imp <- readRDS(file.path(paths$derived, "primary_imputations.rds")); stopifnot(identical(imp$data, z), imp$m == 20)
j <- match(a$SEQN, P$SEQN); orig_oor <- !in_range_observed(P)
per <- list()
for (i in seq_len(imp$m)) {
  d <- complete_primary(P, imp, i, j, orig_oor)
  dom <- borderline(d) & d$statin %in% 0; e <- either_of(d); u <- untreated2_of(d)
  stopifnot(!any(dom & orig_oor), !anyNA(e[dom]))
  S <- D; S$variables <- d
  for (m in list(list("either_threshold", dom, e), list("untreated_stage2", dom, u), list("share_untreated_stage2_below_both", dom & u == 1, !e))) {
    S$variables$.k <- m[[2]]; Z <- subset(S, .k); Z$variables$z <- as.numeric(m[[3]][m[[2]]])
    f <- svymean(~z, Z); p <- as.numeric(coef(f)); v <- as.numeric(vcov(f)); stopifnot(p > 0, p < 1)
    per[[length(per) + 1]] <- data.frame(imputation = i, measure = m[[1]], sample_n = sum(dom), N = nrow(Z$variables),
                                         n = sum(Z$variables$z), p = p, logit = qlogis(p), logit_variance = v / (p * (1 - p))^2, df = degf(Z))
  }
}
per <- do.call(rbind, per)
mi <- do.call(rbind, lapply(unique(per$measure), function(ms) {
  x <- per[per$measure == ms, ]
  pm <- mice::pool.scalar(x$logit, x$logit_variance, n = min(x$df) + 1, k = 1, rule = "rubin1987"); q <- qt(.975, pm$df)
  ci <- plogis(pm$qbar + c(-1, 1) * q * sqrt(pm$t)); width <- diff(ci); p <- plogis(pm$qbar)
  status <- if (min(x$N) < 30) "SUPPRESS: nominal denominator <30" else if (width >= .30) "SUPPRESS: absolute CI width >=0.30" else
    if (width > .05 && width / p > 1.30) "SUPPRESS: relative CI width >130% with absolute width >0.05" else
      if (pm$df < 8) "REVIEW: fewer than 8 degrees of freedom" else
        "PRESENT: meets the NCHS sample-size and CI-width criteria (effective sample size not defined for pooled estimates)"
  data.frame(measure = ms, n = round(mean(x$n)), N = round(mean(x$N)), percent = 100 * p, lower = 100 * ci[1], upper = 100 * ci[2],
             NCHS_status = status, interval_method = sprintf("Rubin's rules on the logit scale over %d imputations, t interval (%.0f df)", imp$m, pm$df),
             note = sprintf("Mean over imputations; N %d-%d, n %d-%d; sample size %d-%d", min(x$N), max(x$N), min(x$n), max(x$n),
                            min(x$sample_n), max(x$sample_n)))
}))
res[["s02"]] <- cbind(scenario_id = "s02", scenario_label = "Multiple imputation of missing inputs",
                      sample_n = round(mean(per$sample_n[per$measure == "either_threshold"])), mi)

## s03 Excluding reported diabetes at ages 40-75 years.
dom <- P$domain_primary & !(P$diabetes %in% 1 & P$age >= 40 & P$age <= 75)
add("s03", "Excluding reported diabetes at ages 40-75 years", dom, three(D, dom, P$any_threshold, P$untreated2))

## s04 Diabetes defined by report or HbA1c >=6.5%: diabetes input broadened and the three risks
## recalculated; adults without reported diabetes need a measured HbA1c (as in
## 18_clinical_definition_sensitivity.R).
assess <- P$diabetes %in% 1 | (P$diabetes %in% 0 & !is.na(P$hba1c))
K1 <- P
K1$diabetes <- ifelse(P$diabetes %in% 1, 1, ifelse(P$diabetes %in% 0 & !is.na(P$hba1c), as.integer(P$hba1c >= 6.5), NA))
pr <- predict_base(K1); K1$ascvd10 <- pr[, "ascvd"]; K1$total_cvd10 <- pr[, "total_cvd"]; K1$heart_failure10 <- pr[, "heart_failure"]
K1$score_ready <- K1$clinical_candidate %in% TRUE & !is.na(K1$ascvd10)
dom <- borderline(K1) & K1$statin %in% 0 & assess; stopifnot(sum(dom) == 1375)
D1 <- D; D1$variables <- K1
add("s04", "Diabetes defined by report or HbA1c >=6.5%", dom, three(D1, dom, either_of(K1), untreated2_of(K1)),
    "Adults without reported diabetes and without HbA1c excluded")

## s05 Fasting LDL-C 70-189 mg/dL, fasting subsample weights.
P$fast_w <- ifelse(P$year <= 2015, P$WTSAF2YR * 2 / 9.2, P$WTSAFPRP * 3.2 / 9.2)
F <- P[P$fast_w > 0 & !is.na(P$fast_w), ]
SF <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~fast_w, nest = TRUE, data = F)
dom <- F$domain_primary & !is.na(F$LBDLDL) & F$LBDLDL >= 70 & F$LBDLDL < 190
stopifnot(nrow(F) == 12988, sum(dom) == 602)
add("s05", "Fasting LDL-C 70-189 mg/dL", dom, three(SF, dom, F$any_threshold, F$untreated2),
    "Fasting weights WTSAF2YR x 2/9.2 (2011-2016) and WTSAFPRP x 3.2/9.2 (2017-March 2020); design built on 12,988 records")

## s06 Statin users included (all borderline adults).
dom <- borderline(P); stopifnot(sum(dom) == 1805)
add("s06", "Statin users included", dom, three(D, dom, P$any_threshold, P$untreated2))

## s07 UACR-enhanced equations: primary sample with UACR 0.1-25,000 mg/g; thresholds from the
## UACR-enhanced PREVENT-CVD and PREVENT-HF; borderline status stays base-defined.
ok <- P$domain_primary %in% TRUE & !is.na(P$uacr) & P$uacr >= .1 & P$uacr <= 25000; stopifnot(sum(ok) == 1379)
pu <- matrix(NA_real_, nrow(P), 3, dimnames = list(NULL, c("total_cvd", "ascvd", "heart_failure")))
pu[ok, ] <- uacr_scores(P[ok, ])[, colnames(pu)]
add("s07", "UACR-enhanced equations", ok, three(D, ok, pu[, "total_cvd"] >= .075 | pu[, "heart_failure"] >= .05, P$untreated2),
    "Primary sample with UACR 0.1-25,000 mg/g; 4 adults without a usable UACR excluded")

## s08 Bridged creatinine in the 2017-March 2020 file: creatinine converted to the earlier analyzer
## (1.051 x released creatinine - 0.06945), eGFR, the three base risks, borderline status and
## thresholds re-derived for that file; adults not using statins.
B <- P; jb <- B$special %in% TRUE
B$egfr[jb] <- B$egfr_historical[jb]
pb <- predict_base(B[jb, ]); B$ascvd10[jb] <- pb[, "ascvd"]; B$total_cvd10[jb] <- pb[, "total_cvd"]; B$heart_failure10[jb] <- pb[, "heart_failure"]
B$score_ready[jb] <- B$score_ready[jb] %in% TRUE & !is.na(B$ascvd10[jb])
dom <- borderline(B) & B$statin %in% 0
D8 <- D; D8$variables <- B
add("s08", "Bridged creatinine in the 2017-March 2020 file", dom, three(D8, dom, either_of(B), untreated2_of(B)),
    sprintf("2017-March 2020 file: %d adults with bridged creatinine (%d entered and %d left the primary sample of %d); 2011-2016 unchanged",
            sum(dom & jb), sum(dom & jb & !P$domain_primary), sum(!dom & jb & P$domain_primary), sum(P$domain_primary & jb)))

## s09 Untreated status confirmed by the medication inventory: no reported BP treatment and no BP
## drug in the prescription inventory; thresholds unchanged.
u9 <- as.numeric(P$bp_tx == 0 & P$bp_rx == 0 & P$stage2 == 1)
add("s09", "Untreated status confirmed by the medication inventory", P$domain_primary, three(D, P$domain_primary, P$any_threshold, u9),
    sprintf("Of the 255 adults with untreated stage 2 BP by report, %d had a BP drug in the inventory and %d had no inventory record",
            sum(P$domain_primary & P$untreated2 %in% 1 & P$bp_rx %in% 1), sum(P$domain_primary & P$untreated2 %in% 1 & is.na(P$bp_rx))))

## s10-s11 Survey period (BP measurement method), domains of the primary sample.
dom <- P$domain_primary & !P$special
add("s10", "2011-2016 cycles (auscultatory BP)", dom, three(D, dom, P$any_threshold, P$untreated2))
dom <- P$domain_primary & P$special
add("s11", "2017-March 2020 (oscillometric BP)", dom, three(D, dom, P$any_threshold, P$untreated2))

## s12 BMI >=40 kg/m2 included: candidates excluded only because BMI was above 39.9 kg/m2.
## PREVENT-ASCVD and PREVENT-CVD do not use BMI; PREVENT-HF is computed with BMI capped at 39.9.
cf <- read.csv("data/reference/preventr_base_10yr_coefficients.csv", check.names = FALSE)
stopifnot(all(cf[grepl("BMI", cf$beta_coefficients), c("female_total_cvd", "male_total_cvd", "female_ascvd", "male_ascvd")] == 0))
cap <- P; cap$bmi <- pmin(cap$bmi, 39.9)
x12 <- P$clinical_candidate %in% TRUE & P$complete_inputs %in% TRUE & P$bmi > 39.9 & in_range(cap)
stopifnot(!any(x12 & P$score_ready %in% TRUE))
R <- P; pc <- predict_base(cap[x12, ])
R$ascvd10[x12] <- pc[, "ascvd"]; R$total_cvd10[x12] <- pc[, "total_cvd"]; R$heart_failure10[x12] <- pc[, "heart_failure"]
added <- x12 & R$ascvd10 >= .03 & R$ascvd10 < .05 & R$statin %in% 0
dom <- P$domain_primary | added
D12 <- D; D12$variables <- R
add("s12", "BMI >=40 kg/m2 included", dom, three(D12, dom, either_of(R), untreated2_of(R)),
    sprintf("Adds %d adults with BMI %.1f-%.1f kg/m2 to the 1,383 of the primary sample", sum(added), min(P$bmi[added]), max(P$bmi[added])))

out <- do.call(rbind, res)
out <- out[c("scenario_id", "scenario_label", "sample_n", "measure", "n", "N", "percent", "lower", "upper", "NCHS_status", "interval_method", "note")]
rownames(out) <- NULL
stopifnot(nrow(out) == 36, identical(unique(out$scenario_id), sprintf("s%02d", 1:12)))
save_table(out, "sensitivity_summary")
cat("Sensitivity summary written:", nrow(out), "rows\n")
