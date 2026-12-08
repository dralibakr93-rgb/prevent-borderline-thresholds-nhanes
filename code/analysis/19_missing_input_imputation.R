# Missing PREVENT inputs in the primary sample (Methods; the completed datasets also give scenario s02
# of 21_sensitivity_summary.R).
# Twenty imputations by chained equations (20 iterations, seed 20261017) on all 16,883 clinical
# candidates of 2011-March 2020; in each completed dataset eGFR, the three risks, borderline
# status, statin use, threshold status and the next steps are recomputed. Estimates are pooled on
# the logit scale with Rubin's rules. The completed imputations are kept in data/derived.
# Writes: missing_input_complete_case.csv, missing_input_imputation_per_dataset.csv,
#         missing_input_imputation_pooled.csv, missing_input_complete_case_vs_imputation.csv,
#         missing_input_imputation_diagnostics.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
source("code/helpers/imputation.R")
suppressPackageStartupMessages(library(mice))
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)

pd <- primary_designs(); D <- pd$D; K <- D$variables
a <- K[K$clinical_candidate %in% TRUE, ]
stopifnot(nrow(a) == 16883)
z <- imputation_data(a, "analysis_weight")
im <- imputation_methods(z)
imp_file <- file.path(paths$derived, "primary_imputations.rds")
if (file.exists(imp_file)) {
  imp <- readRDS(imp_file); stopifnot(identical(imp$data, z))
} else {
  imp <- mice(z, m = 20, maxit = 20, method = im$method, predictorMatrix = im$predictorMatrix, seed = 20261017,
              printFlag = FALSE, remove.collinear = FALSE, remove.constant = FALSE, donors = 5)
  saveRDS(imp, imp_file, compress = "gzip")
}

## Convergence: potential scale reduction of chain means over the last 10 iterations.
diag_rows <- lapply(names(im$method)[im$method != ""], function(v) {
  vals <- imp$chainMean[v, , ]; x <- vals[tail(seq_len(nrow(vals)), 10), , drop = FALSE]
  W <- mean(apply(x, 2, var)); Bt <- nrow(x) * var(colMeans(x)); rh <- sqrt(((nrow(x) - 1) / nrow(x) * W + Bt / nrow(x)) / W)
  data.frame(variable = v, missing = sum(is.na(z[[v]])), Rhat_chain_mean = if (is.finite(rh)) rh else NA)
})
save_table(do.call(rbind, diag_rows), "missing_input_imputation_diagnostics")

j <- match(a$SEQN, K$SEQN); stopifnot(!anyNA(j), !anyDuplicated(K$SEQN))
orig_oor <- !in_range_observed(K)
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
  d$path_ckm <- d$cvd %in% TRUE & (d$bmi >= 30 | d$diabetes %in% 1)
  d$path_any <- d$path_bp | d$path_hf | d$path_ckm
  d
}
metrics <- c("cvd", "hf", "either", "path_bp", "path_hf", "strict_ckm", "strict_any", "non_hf_union", "non_hf_overlap", "path_ckm", "path_any")
K0 <- derive(K); stopifnot(sum(K0$domain) == 1383)

## Complete cases (Korn-Graubard).
kg_cc <- function(ds, v) {
  ds$variables$z <- as.numeric(ds$variables[[v]]); ds <- subset(ds, !is.na(z)); m <- svymean(~z, ds)
  p <- as.numeric(coef(m)); vv <- as.numeric(vcov(m)); n <- nrow(ds$variables); df <- degf(ds)
  ne <- min(n, p * (1 - p) / vv); adj <- ne * (qt(.025, n - 1) / qt(.025, df))^2
  ci <- c(qbeta(.025, adj * p, adj * (1 - p) + 1), qbeta(.975, adj * p + 1, adj * (1 - p)))
  data.frame(metric = v, n = n, count = sum(ds$variables$z), percent = 100 * p, lower = 100 * ci[1], upper = 100 * ci[2], variance = vv, df = df)
}
D0 <- D; D0$variables <- K0; cc <- subset(D0, domain)
cc_results <- do.call(rbind, lapply(metrics, function(v) kg_cc(cc, v)))
save_table(cc_results, "missing_input_complete_case")

## Completed datasets; observed out-of-range candidates stay excluded.
per <- list()
for (i in seq_len(imp$m)) {
  d <- derive(complete_primary(K, imp, i, j, orig_oor))
  stopifnot(!any(d$domain & orig_oor))
  S <- D; S$variables <- d; ds <- subset(S, domain)
  for (v in metrics) {
    ds$variables$z <- as.numeric(ds$variables[[v]]); mm <- svymean(~z, ds); p <- as.numeric(coef(mm)); u <- as.numeric(vcov(mm))
    stopifnot(is.finite(p), p > 0, p < 1)
    per[[length(per) + 1]] <- data.frame(imputation = i, metric = v, n = nrow(ds$variables), count = sum(ds$variables$z), percent = 100 * p,
                                         variance = u, logit = qlogis(p), logit_variance = u / (p * (1 - p))^2, df = degf(ds))
  }
}
per <- do.call(rbind, per)
save_table(per, "missing_input_imputation_per_dataset")
pooled <- do.call(rbind, lapply(metrics, function(v) {
  x <- per[per$metric == v, ]
  pm <- mice::pool.scalar(x$logit, x$logit_variance, n = min(x$df) + 1, k = 1, rule = "rubin1987"); q <- qt(.975, pm$df)
  data.frame(metric = v, m = imp$m, n_min = min(x$n), n_max = max(x$n), count_min = min(x$count), count_max = max(x$count),
             percent = 100 * plogis(pm$qbar), lower = 100 * plogis(pm$qbar - q * sqrt(pm$t)), upper = 100 * plogis(pm$qbar + q * sqrt(pm$t)),
             df = pm$df, FMI = pm$fmi, MCSE_fraction_totalSE = sqrt(pm$b / imp$m) / sqrt(pm$t))
}))
save_table(pooled, "missing_input_imputation_pooled")
cmp <- merge(cc_results[, c("metric", "n", "count", "percent", "lower", "upper")], pooled, by = "metric", suffixes = c("_cc", "_mi"))
save_table(cmp, "missing_input_complete_case_vs_imputation")
cat("At least one next step: complete cases", sprintf("%.1f", cc_results$percent[cc_results$metric == "strict_any"]),
    "%, imputed", sprintf("%.1f", pooled$percent[pooled$metric == "strict_any"]), "%\n")
