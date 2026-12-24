# Confirmation of the main findings in NHANES August 2021-August 2023 (Supplementary Table S8). The new
# release has no drug names, so the same question-based definition (no prescribed medicine to lower
# cholesterol) is also applied to 2011-March 2020 and to its oscillometric part, 2017-March 2020. Each
# column is estimated in its own survey design; the releases are not pooled and no trend is tested.
# Writes: confirmation_2021_2023.csv, confirmation_flow.csv, confirmation_medicine_agreement.csv,
#         confirmation_differences.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)

## 2011-March 2020 with the question-based definition: BPQ100D is asked of adults ever told to take
## medicine (BPQ090D), who had their cholesterol checked (BPQ060); adults outside these paths take none.
P <- band_frame()
q <- read_stack(c("BPQ_G", "BPQ_H", "BPQ_I", "P_BPQ"), c("BPQ060", "BPQ090D", "BPQ100D")); stopifnot(!anyDuplicated(q$SEQN))
j <- match(P$SEQN, q$SEQN); b60 <- q$BPQ060[j]; b90 <- q$BPQ090D[j]; b100 <- q$BPQ100D[j]
P$chol_medicine <- case_when(b100 == 1 ~ 1, b100 == 2 ~ 0, b90 == 2 ~ 0, is.na(b90) & b60 %in% c(2, 7, 9) ~ 0, TRUE ~ NA_real_)
Q <- P; Q$statin <- Q$chol_medicine; Q <- rescore(Q)
Q$band <- Q$score_ready %in% TRUE & Q$ascvd10 >= .03 & Q$ascvd10 < .05; Q$domain <- Q$band & Q$statin %in% 0
P$band <- P$borderline; P$domain <- P$domain_primary
N <- readRDS(file.path(paths$derived, "confirmation_2021_2023.rds")); N$analysis_weight <- N$weight_phlebotomy

add_vars <- function(d) {
  d$age_group <- as.character(cut(d$age, c(29, 49, 59, 79), labels = AGE_GROUPS))
  d$stage2 <- as.numeric(d$sbp >= 140 | d$dbp >= 90); d$untreated2 <- as.numeric(d$stage2 == 1 & d$bp_tx == 0)
  d$told <- ifelse(d$BPQ020 %in% 1, 1, ifelse(d$BPQ020 %in% 2, 0, NA)); d$never_told <- 1 - d$told
  d$below_both <- as.numeric(d$total_cvd10 < THR$cvd & d$heart_failure10 < THR$hf)
  d$htn140 <- as.numeric(d$stage2 == 1 | d$bp_tx == 1)
  if (!"every_reading_stage2" %in% names(d)) {
    sy <- as.matrix(d[paste0("BPXOSY", 1:3)]); di <- as.matrix(d[paste0("BPXODI", 1:3)]); high <- sy >= 140 | (!is.na(di) & di >= 90); high[is.na(sy)] <- FALSE
    d$every_reading_stage2 <- as.numeric(rowSums(!is.na(sy)) >= 2 & rowSums(high) == rowSums(!is.na(sy)))
  }
  d
}
P <- add_vars(P); Q <- add_vars(Q); N <- add_vars(N)
NE <- N; NE$analysis_weight <- NE$weight_examination
samples <- list("2011-March 2020, no statin (inventory)" = P, "2011-March 2020, no cholesterol medicine (question)" = Q,
                "2017-March 2020, no cholesterol medicine (question)" = { S <- Q; S$domain <- S$domain & S$special; S },
                "2021-2023, no cholesterol medicine (question)" = N, "2021-2023, examination weights" = NE)
designs <- lapply(samples, function(d) svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = d[d$analysis_weight > 0, ]))
designs[[3]] <- subset(designs[[3]], special)

estimates <- function(name) {
  D <- designs[[name]]; d <- subset(D, domain); U <- subset(d, untreated2 == 1); H <- subset(d, htn140 == 1)
  low <- function(Z, s) ascvd(with_input(Z$variables, "sbp", sbp = s)) < .03
  ref <- ascvd(reference_profile(d$variables)) >= .03
  r <- rbind(by_age(d, "untreated2", "Untreated stage 2 BP"), by_age(U, "never_told", "Never told of high BP"),
             by_age(U, low(U, 120), "Below 3% at 120 mmHg"), share(U, low(U, 130), "Below 3% at 130 mmHg", "All ages"),
             share(U, "below_both", "Below both thresholds", "All ages"), share(U, "every_reading_stage2", "Every reading 140/90 mmHg or higher", "All ages"),
             share(d, d$variables$untreated2 == 1 & d$variables$never_told == 1 & d$variables$below_both == 1, "Untreated stage 2 BP, never told and below both thresholds", "All ages"),
             by_age(d, ref, "In band with every modifiable input at reference"),
             by_age(H, "told", "Told of high BP, adults with hypertension"), by_age(H, "bp_tx", "Treated, adults with hypertension"))
  m <- function(Z, x, lab) { f <- svymean(reformulate(x), Z); ci <- confint(f, df = degf(Z)); data.frame(measure = lab, group = "All ages", n = NA, N = nrow(Z$variables), percent = coef(f)[[1]], lower = ci[1], upper = ci[2], design_df = degf(Z), meets_nchs = NA, NCHS_status = "Mean") }
  r <- rbind(r, m(d, "age", "Mean age, y"), m(U, "age", "Mean age, untreated stage 2 BP, y"), m(U, "sbp", "Mean systolic BP, untreated stage 2 BP, mmHg"), m(U, "dbp", "Mean diastolic BP, untreated stage 2 BP, mmHg"))
  cbind(sample = name, band_n = nrow(d$variables), millions = sum(weights(d)) / 1e6, r)
}
out <- do.call(rbind, lapply(names(samples), estimates))
main <- subset(out, sample == names(samples)[1] & group == "All ages")
stopifnot(main$band_n[1] == 1383, round(main$percent[main$measure == "Untreated stage 2 BP"], 1) == 18.2, round(main$percent[main$measure == "Below 3% at 120 mmHg"], 1) == 77.8)
save_table(out, "confirmation_2021_2023")

save_table(do.call(rbind, lapply(names(samples)[c(1, 2, 4)], function(n) { d <- samples[[n]]; data.frame(sample = n, eligible = sum(d$clinical_candidate %in% TRUE), complete_in_range = sum(d$score_ready %in% TRUE),
  borderline = sum(d$band), taking_medicine = sum(d$band & d$statin %in% 1), analyzed = sum(d$domain), design_df = degf(designs[[n]]), untreated_stage2 = sum(d$domain & d$untreated2 %in% 1)) })), "confirmation_flow")

## How the two definitions agree in the 2011-March 2020 band.
A <- P[P$band | Q$band, ]; A$q <- Q$chol_medicine[P$band | Q$band]
ag <- as.data.frame(table(statin_inventory = A$statin, cholesterol_medicine_question = A$q, useNA = "ifany")); ag$both_samples <- sum(P$domain & Q$domain); ag$primary_only <- sum(P$domain & !Q$domain); ag$question_only <- sum(!P$domain & Q$domain)
save_table(ag, "confirmation_medicine_agreement")

## Differences between independent samples, 2021-2023 minus the earlier question-based samples.
key <- c("Untreated stage 2 BP", "Never told of high BP", "Below 3% at 120 mmHg", "Below both thresholds")
fit <- function(n, k) { d <- subset(designs[[n]], domain); if (k != key[1]) d <- subset(d, untreated2 == 1)
  z <- switch(match(k, key), d$variables$untreated2, d$variables$never_told, as.numeric(ascvd(with_input(d$variables, "sbp")) < .03), d$variables$below_both)
  d$variables$z <- z; f <- svymean(~z, d); c(coef(f)[[1]], vcov(f)[1], degf(designs[[n]])) }
dif <- do.call(rbind, lapply(names(samples)[2:3], function(o) do.call(rbind, lapply(key, function(k) {
  a <- fit(names(samples)[4], k); b <- fit(o, k); v <- a[2] + b[2]; df <- v^2 / (a[2]^2 / a[3] + b[2]^2 / b[3]); e <- a[1] - b[1]
  data.frame(measure = k, compared_with = o, difference = 100 * e, lower = 100 * (e - qt(.975, df) * sqrt(v)), upper = 100 * (e + qt(.975, df) * sqrt(v)), df = df) }))))
save_table(dif, "confirmation_differences")
cat("Confirmation in NHANES 2021-2023 written\n")
