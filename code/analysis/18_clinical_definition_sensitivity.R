# Thresholds and next steps under alternative clinical populations (Figure 1 row for a BP or
# diabetes next step; the same populations are scenarios s03-s05 of 21_sensitivity_summary.R): exclusion of reported diabetes at ages 40-75,
# diabetes defined as a reported diagnosis or HbA1c >=6.5% (risks recalculated), and the fasting
# subsample with LDL-C 70-189 mg/dL (fasting weights).
# Writes: clinical_definition_sensitivity.csv, fasting_subsample.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs(); D <- pd$D

derive <- function(d) {
  d$cvd <- d$total_cvd10 >= .075; d$hf <- d$heart_failure10 >= .05; d$either <- d$cvd %in% TRUE | d$hf %in% TRUE
  d$borderline <- d$score_ready %in% TRUE & d$ascvd10 >= .03 & d$ascvd10 < .05
  d$domain <- d$borderline & d$statin %in% 0
  d$ckd <- (d$egfr < 60) %in% TRUE | (d$uacr >= 30) %in% TRUE
  d$st1 <- d$bp_tx %in% 0 & d$sbp < 140 & d$dbp < 90 & (d$sbp >= 130 | d$dbp >= 80)
  d$path_bp <- d$st1 & !(d$diabetes %in% 1) & !d$ckd & d$cvd %in% TRUE
  d$path_hf <- d$hf %in% TRUE
  d$strict_ckm <- d$cvd %in% TRUE & d$diabetes %in% 1
  d$strict_any <- d$path_bp | d$path_hf | d$strict_ckm
  d$non_hf_union <- d$path_bp | d$strict_ckm
  d$non_hf_overlap <- d$non_hf_union & d$path_hf
  d
}
K <- derive(D$variables)
stopifnot(nrow(K) == 42995, degf(D) == 72, sum(K$domain) == 1383)
metrics <- c("cvd", "hf", "either", "path_bp", "strict_ckm", "strict_any", "non_hf_union")
kg_cd <- function(ds, v) {
  ds$variables$z <- as.numeric(ds$variables[[v]]); ds <- subset(ds, !is.na(z))
  mm <- svymean(~z, ds); p <- as.numeric(coef(mm)); vv <- as.numeric(vcov(mm)); n <- nrow(ds$variables); df <- degf(ds)
  ne <- if (vv > 0) min(n, p * (1 - p) / vv) else n
  adj <- ne * (qt(.025, n - 1) / qt(.025, df))^2
  ci <- if (p == 0) c(0, 1 - .025^(1 / adj)) else if (p == 1) c(.025^(1 / adj), 1) else
    c(qbeta(.025, adj * p, adj * (1 - p) + 1), qbeta(.975, adj * p + 1, adj * (1 - p)))
  fail <- n < 30 || ne < 30 || df < 8 || diff(ci) >= .30 || (diff(ci) > .05 && diff(ci) / p > 1.30) || p %in% c(0, 1)
  data.frame(metric = v, N = n, n = sum(ds$variables$z), percent = 100 * p, lower = 100 * ci[1], upper = 100 * ci[2],
             df = df, effective_n = ne, unreliable = fail)
}
collect <- function(S, domain, label) {
  S$variables$dom <- domain; ds <- subset(S, dom)
  r <- do.call(rbind, lapply(metrics, function(v) kg_cd(ds, v))); r$population <- label; r
}
D$variables <- K
res <- list(collect(D, K$domain, "Primary nonusers"),
            collect(D, K$domain & !(K$diabetes %in% 1 & K$age >= 40 & K$age <= 75), "Exclude diabetes ages 40-75"))

## Broader diabetes definition in both the risk inputs and the next-step criteria.
assess <- K$diabetes %in% 1 | (K$diabetes %in% 0 & !is.na(K$hba1c))
K1 <- K
K1$diabetes <- ifelse(K$diabetes %in% 1, 1, ifelse(K$diabetes %in% 0 & !is.na(K$hba1c), as.integer(K$hba1c >= 6.5), NA))
pred <- predict_base(K1)
K1$ascvd10 <- pred[, "ascvd"]; K1$total_cvd10 <- pred[, "total_cvd"]; K1$heart_failure10 <- pred[, "heart_failure"]
K1$score_ready <- K1$clinical_candidate %in% TRUE & !is.na(K1$ascvd10)
K1 <- derive(K1); D1 <- D; D1$variables <- K1
stopifnot(sum(K$domain & assess) == 1382, sum(K1$domain & assess) == 1375)
res[[3]] <- collect(D, K$domain & assess, "Reported diabetes common assessable frame")
res[[4]] <- collect(D1, K1$domain & assess, "Reported diabetes or HbA1c >=6.5%")

## Fasting subsample: pooled fasting weights, LDL-C 70 to <190 mg/dL.
K$fast_w <- ifelse(K$year <= 2015, K$WTSAF2YR * 2 / 9.2, K$WTSAFPRP * 3.2 / 9.2)
F <- K[K$fast_w > 0 & !is.na(K$fast_w), ]
SF <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~fast_w, nest = TRUE, data = F)
dom <- F$domain & !is.na(F$LBDLDL) & F$LBDLDL >= 70 & F$LBDLDL < 190
stopifnot(nrow(F) == 12988, sum(dom) == 602, degf(subset(SF, dom)) == 69)
res[[5]] <- collect(SF, dom, "Fasting LDL-C 70-189 mg/dL")
res <- do.call(rbind, res)
save_table(res, "clinical_definition_sensitivity")

## Fasting subsample description (Methods).
fs <- subset(SF, dom)
save_table(data.frame(item = c("Records with positive fasting weight", "Primary-sample criteria met", "Measured LDL-C",
                               "LDL-C 70 to <190 mg/dL", "Design df", "Kish effective sample size"),
                      value = c(nrow(F), sum(F$domain), sum(F$domain & !is.na(F$LBDLDL)), sum(dom), degf(fs), kish(weights(fs)))),
           "fasting_subsample")

cat("BP or diabetes next step:", sprintf("%.1f", res$percent[res$population == "Primary nonusers" & res$metric == "non_hf_union"]), "%\n")
