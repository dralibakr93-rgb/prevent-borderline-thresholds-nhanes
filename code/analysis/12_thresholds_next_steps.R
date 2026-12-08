# Prevalence of the CVD and HF thresholds and of the next steps in care in the primary sample,
# with and without statin users (Results; Figure 1).
# Writes: thresholds_next_steps.csv, statin_user_sensitivity.csv, stage1_cvd_threshold.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs(); d <- pd$d; D <- pd$D

## Main estimates: Korn-Graubard 95% CIs with the NCHS presentation flag.
acts <- lapply(c("cvd_threshold", "hf_threshold", "any_threshold", "path_bp", "strict_ckm", "strict_any", "untreated2",
                 "margin_cvd", "margin_hf", "hf_only"), function(x) cbind(variable = x, kg_var(d, x)))
save_table(do.call(rbind, acts), "thresholds_next_steps")

## Primary sample and all borderline adults including statin users, with mutually exclusive cells.
kg_audit <- function(ds, x) {
  ds <- subset(ds, !is.na(get(x))); ds$variables$z <- as.numeric(ds$variables[[x]])
  n <- nrow(ds$variables); count <- sum(ds$variables$z); m <- svymean(~z, ds)
  p <- as.numeric(coef(m)); v <- as.numeric(vcov(m)); df <- degf(ds)
  ne <- if (p == 0 || p == 1) n else min(n, p * (1 - p) / v)
  adj <- if (p == 0 || p == 1) n else ne * (qt(.025, n - 1) / qt(.025, df))^2
  ci <- if (p == 0) c(0, qbeta(.975, 1, n)) else if (p == 1) c(qbeta(.025, n, 1), 1) else
    c(qbeta(.025, adj * p, adj * (1 - p) + 1), qbeta(.975, adj * p + 1, adj * (1 - p)))
  width <- diff(ci)
  bad <- n < 30 || ne < 30 || width >= .30 || (width > .05 && width / p > 1.30) || df < 8 || p %in% c(0, 1)
  data.frame(variable = x, N = n, n = count, estimate = 100 * p, lower = 100 * ci[1], upper = 100 * ci[2],
             effective_n = ne, adjusted_effective_n = adj, df = df, unreliable = bad)
}
D <- update(D, all_borderline = score_ready %in% TRUE & ascvd10 >= .03 & ascvd10 < .05,
            non_hf_union = path_bp | strict_ckm, both_thresholds = cvd_threshold & hf_threshold,
            cvd_only = cvd_threshold & !hf_threshold, below_both = !any_threshold,
            non_hf_overlap = (path_bp | strict_ckm) & hf_threshold, non_hf_only = (path_bp | strict_ckm) & !hf_threshold)
ds <- list(Primary_nonusers = subset(D, domain_primary), All_borderline = subset(D, all_borderline))
stopifnot(nrow(ds[[1]]$variables) == 1383, nrow(ds[[2]]$variables) == 1805)
keys <- c("cvd_threshold", "hf_threshold", "any_threshold", "below_both", "cvd_only", "hf_only", "both_thresholds", "stage2",
          "untreated2", "above_target", "path_bp", "strict_ckm", "strict_any", "non_hf_union", "non_hf_overlap", "non_hf_only",
          "smoking", "obesity", "albuminuria", "unrecognized_dm")
result <- do.call(rbind, lapply(names(ds), function(g) do.call(rbind, lapply(keys, function(x) cbind(population = g, kg_audit(ds[[g]], x))))))
save_table(result, "statin_user_sensitivity")

## CVD threshold among adults with untreated stage 1 BP and no diabetes or kidney marker.
stage1 <- do.call(rbind, lapply(names(ds), function(g) cbind(population = g, kg_audit(subset(ds[[g]], st1clean), "cvd_threshold"))))
save_table(stage1, "stage1_cvd_threshold")
z <- result[result$population == "Primary_nonusers", ]
cat("Either threshold", sprintf("%.1f", z$estimate[z$variable == "any_threshold"]), "%; at least one next step",
    sprintf("%.1f", z$estimate[z$variable == "strict_any"]), "%\n")
