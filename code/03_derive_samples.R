# Build the primary analysis frame: every record of the NHANES 2011-March 2020 examination design
# with the primary sample flagged as a domain (domain_primary, n=1,383). The domain must not be
# extracted before the survey design is built.
#   data/analytic/primary_2011_2020.rds

source("code/00_setup.R")
scored <- readRDS(file.path(paths$derived, "nhanes_scored.rds"))

## NHANES prepandemic guidance: 2011-2016 two-year weights x 2/9.2 and the 2017-March 2020
## weight x 3.2/9.2. The 2017-2018 cycle enters only through the prepandemic file.
a <- scored$cycles_2011_2016; a$analysis_weight <- a$WTMEC2YR * 2 / 9.2
b <- scored$prepandemic_2017_2020; b$analysis_weight <- b$WTMECPRP * 3.2 / 9.2
stopifnot(!anyDuplicated(c(a$SEQN, b$SEQN)), length(intersect(unique(a$SDMVSTRA), unique(b$SDMVSTRA))) == 0)
K <- bind_rows(a, b)
K <- K[is.finite(K$analysis_weight) & K$analysis_weight > 0, ]
K$fast_weight <- ifelse(K$special, K$fast_weight_native * 3.2 / 9.2, K$fast_weight_native * 2 / 9.2)
K$state <- state_of(K$total_cvd10, K$heart_failure10)
K$female <- as.integer(K$sex == 2); K$nhb <- as.integer(K$RIDRETH1 == 4); K$hisp <- as.integer(K$RIDRETH1 %in% c(1, 2))
K$nhw <- as.integer(K$RIDRETH1 == 3)
K$nonhdl <- K$tc - K$hdl; K$obese <- as.integer(K$bmi >= 30); K$egfr_lt60 <- as.integer(K$egfr < 60)
K$uacr_ge30 <- as.integer(K$uacr >= 30)
K$delta <- qlogis(K$total_cvd10) - qlogis(K$ascvd10)
K$asc_pct <- 100 * K$ascvd10; K$cvd_pct <- 100 * K$total_cvd10; K$hf_pct <- 100 * K$heart_failure10

## Threshold status and potential next steps in care -----------------------------------------
K$borderline <- K$score_ready %in% TRUE & K$ascvd10 >= .03 & K$ascvd10 < .05; K$borderline[is.na(K$borderline)] <- FALSE
K$P1 <- K$borderline                                                    # all borderline adults
K$P2 <- K$borderline & K$statin %in% 0                                  # primary sample
K$P3 <- K$P2 & !(K$diabetes %in% 1 & K$age >= 40 & K$age <= 75)
K$cvd <- as.integer(K$total_cvd10 >= .075); K$hf <- as.integer(K$heart_failure10 >= .05)
K$either <- as.integer(K$cvd %in% 1 | K$hf %in% 1)
K$ckd <- (K$egfr < 60) %in% TRUE | (K$uacr >= 30) %in% TRUE              # kidney marker
K$st1 <- K$bp_tx %in% 0 & K$sbp < 140 & K$dbp < 90 & (K$sbp >= 130 | K$dbp >= 80)   # untreated stage 1 BP
K$st1clean <- K$st1 & !(K$diabetes %in% 1) & !K$ckd
K$path_bp <- K$st1clean & K$cvd %in% 1                                  # earlier BP treatment assessment
K$path_hf <- K$hf %in% 1                                                # HF testing consideration
K$path_ckm <- K$cvd %in% 1 & (K$bmi >= 30 | K$diabetes %in% 1)
K$path_any <- K$path_bp | K$path_hf | K$path_ckm
K$domain_primary <- K$P2

stopifnot(sum(K$P2) == 1383, degf(primary_design(K)) == 72)
saveRDS(K, file.path(paths$analytic, "primary_2011_2020.rds"), compress = "xz")
cat("Primary sample", sum(K$domain_primary), "of", nrow(K), "records in the design\n")
