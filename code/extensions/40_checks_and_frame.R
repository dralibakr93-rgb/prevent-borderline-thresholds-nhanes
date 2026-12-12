# New analyses (12 Dec 2026), step 1: reproduce R8 headline numbers and build the extended frame.
source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
library(haven)
out_dir <- "results/thirty_year_care"; dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

P <- prepare_primary(read_frame("primary_2011_2020"))
P$age_group <- as.character(cut(P$age, c(29, 49, 59, 79), labels = c("30-49", "50-59", "60-79")))

## ---- extra variables from raw files (merged by SEQN; values unchanged) ----
rd <- function(f, v) { x <- as.data.frame(read_xpt(file.path("data/raw/nhanes", paste0(f, ".xpt")))); x[intersect(c("SEQN", v), names(x))] }
stackf <- function(files, v) dplyr::bind_rows(lapply(files, rd, v = v))
ex <- Reduce(function(a, b) merge(a, b, by = "SEQN", all = TRUE), list(
  stackf(c("HIQ_G", "HIQ_H", "HIQ_I", "P_HIQ"), "HIQ011"),
  stackf(c("HUQ_G", "HUQ_H", "HUQ_I", "P_HUQ"), c("HUQ030", "HUQ050", "HUQ051")),
  stackf(c("HSCRP_I", "P_HSCRP"), "LBXHSCRP"),
  stackf(c("MCQ_G", "MCQ_H", "MCQ_I", "P_MCQ"), "MCQ300A"),
  stackf(c("BMX_G", "BMX_H", "BMX_I", "P_BMX"), "BMXWAIST"),
  stackf(c("BPQ_G", "BPQ_H", "BPQ_I", "P_BPQ"), c("BPQ030")),
  stackf(c("GLU_G", "GLU_H", "GLU_I", "P_GLU"), "LBXGLU")))
stopifnot(!anyDuplicated(ex$SEQN))
P <- merge(P, ex, by = "SEQN", all.x = TRUE, sort = FALSE)
P <- P[order(P$SEQN), ]

## derived access variables
P$insured <- ifelse(P$HIQ011 == 1, 1, ifelse(P$HIQ011 == 2, 0, NA))
P$usual_place <- ifelse(P$HUQ030 %in% c(1, 3), 1, ifelse(P$HUQ030 == 2, 0, NA))
vis <- ifelse(!is.na(P$HUQ051), P$HUQ051, P$HUQ050)
P$visit_12m <- ifelse(vis %in% 0, 0, ifelse(!is.na(vis) & vis >= 1 & vis < 77, 1, NA))
P$told <- ifelse(P$BPQ020 == 1, 1, ifelse(P$BPQ020 == 2, 0, NA))
P$told_rx <- ifelse(P$BPQ040A == 1, 1, ifelse(P$BPQ040A == 2 | P$BPQ020 == 2, 0, NA))   # ever told to take BP medicine
P$hscrp_ge2 <- ifelse(is.na(P$LBXHSCRP), NA, as.numeric(P$LBXHSCRP >= 2))
P$fam_hx <- ifelse(P$MCQ300A == 1, 1, ifelse(P$MCQ300A == 2, 0, NA))
P$waist_high <- ifelse(is.na(P$BMXWAIST), NA, as.numeric((P$sex == 1 & P$BMXWAIST > 102) | (P$sex == 2 & P$BMXWAIST > 88)))
P$low_hdl <- as.numeric((P$sex == 1 & P$hdl < 40) | (P$sex == 2 & P$hdl < 50))
P$nonhdl_ge190 <- as.numeric(P$nonhdl >= 190)
P$hba1c_pre <- ifelse(is.na(P$hba1c), NA, as.numeric(P$hba1c >= 5.7 & P$diabetes == 0))
saveRDS(P, file.path("data/derived", "primary_extended.rds"))

D <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = P[P$analysis_weight > 0, ])
d <- subset(D, domain_primary)
stopifnot(nrow(d$variables) == 1383)

## ---- rescoring helper (PREVENT-ASCVD 10-year, base equations, preventr 0.12.0 coefficients) ----
asc10 <- function(v) predict_base(v, "10yr")[, "ascvd"]
set_ref <- function(v, sbp = TRUE, chol = TRUE, smk = TRUE, dm = TRUE, egfr = TRUE, tx0 = TRUE, sbp_ref = 120, nh_ref = 130) {
  if (sbp) v$sbp <- pmin(v$sbp, sbp_ref)
  if (chol) { nh <- v$tc - v$hdl; v$tc <- ifelse(nh > nh_ref, v$hdl + nh_ref, v$tc) }
  if (smk) v$smoking <- 0
  if (dm) v$diabetes <- 0
  if (egfr) v$egfr <- pmax(v$egfr, 90)
  if (tx0) v$bp_tx <- 0
  v
}
chk <- list()
add <- function(item, value, reported) chk[[length(chk) + 1]] <<- data.frame(item, rerun = value, R8_reported = reported)
v <- d$variables
## the scored risks reproduce exactly
stopifnot(max(abs(asc10(v) - v$ascvd10)) < 1e-12)
add("Primary sample n", nrow(v), "1,383")
add("Weighted population, millions", sum(weights(d)) / 1e6, "13.7")
pr <- function(dd, x) { dd$variables$z <- as.numeric(x(dd$variables)); kg(dd, "") }
r <- pr(d, function(v) v$untreated2); add("Untreated stage 2 BP, %", sprintf("%.1f (%.1f-%.1f)", r$percent, r$lower, r$upper), "18.2 (14.8 to 22.0)")
U <- subset(d, untreated2 == 1)
r <- pr(U, function(v) !v$any_threshold); add("Untreated stage 2 below both thresholds, %", sprintf("%.1f (%.1f-%.1f)", r$percent, r$lower, r$upper), "92.7 (87.5 to 96.2)")
r <- pr(U, function(v) v$told == 0); add("Never told, among untreated stage 2, %", sprintf("%.1f (%.1f-%.1f); %d/%d", r$percent, r$lower, r$upper, r$n, r$N), "67.2 (57.5 to 76.0); 183/255")
r <- pr(U, function(v) asc10(set_ref(v, chol = FALSE, smk = FALSE, dm = FALSE, egfr = FALSE, tx0 = FALSE)) < .03)
add("SBP 120 moves below 3%, untreated stage 2", sprintf("%.1f (%.1f-%.1f); %d/%d", r$percent, r$lower, r$upper, r$n, r$N), "77.8 (67.8 to 85.8); 199/255")
r <- pr(d, function(v) asc10(set_ref(v, chol = FALSE, smk = FALSE, dm = FALSE, egfr = FALSE, tx0 = FALSE)) < .03)
add("SBP 120 moves below 3%, whole band", sprintf("%.1f (%.1f-%.1f)", r$percent, r$lower, r$upper), "29.4 (25.3 to 33.7)")
for (g in c("30-49", "50-59", "60-79")) {
  r <- pr(subset(d, age_group == g), function(v) { a <- asc10(set_ref(v)); a >= .03 & a < .05 })
  add(paste("All inputs at reference, still in band,", g), sprintf("%.1f (%.1f-%.1f); %d/%d", r$percent, r$lower, r$upper, r$n, r$N),
      c("30-49" = "0 of 212", "50-59" = "12.1 (8.5 to 16.6)", "60-79" = "64.3 (58.2 to 70.0)")[g])
  r <- pr(subset(U, age_group == g), function(v) v$told == 0)
  add(paste("Never told among untreated stage 2,", g), sprintf("%.1f (%.1f-%.1f); %d/%d %s", r$percent, r$lower, r$upper, r$n, r$N, substr(r$NCHS_status, 1, 8)),
      c("30-49" = "43.7 (S4C)", "50-59" = "73.7 (S4C)", "60-79" = "81.5 (S4C)")[g])
}
chk <- do.call(rbind, chk); print(chk, right = FALSE)
write.csv(chk, file.path(out_dir, "00_reproduction_check.csv"), row.names = FALSE)

## ---- 30-year equation check against the preventr boundary profiles ----
pf <- read.csv("data/reference/prevent_check_profiles.csv")
pf <- pf[pf$equation == "base" & pf$horizon == "30yr", ]
pp <- predict_base(pf, "30yr")
pf$ours <- pp[cbind(seq_len(nrow(pf)), match(pf$outcome, colnames(pp)))]
cat("30-year profile check: n =", nrow(pf), " max abs diff =", max(abs(pf$ours - pf$probability), na.rm = TRUE), " NA:", sum(is.na(pf$ours)), "\n")
write.csv(pf, file.path(out_dir, "00_30yr_profile_check.csv"), row.names = FALSE)
