# The PREVENT band and the pooled cohort equations in adults aged 40-79 years (Supplementary Table S6).
# Coefficients: Goff et al., Circulation 2014, Appendix 7, Table A; checked against its worked examples.
# Non-Hispanic Black adults are scored with the African American equations, all others with the White equations.
# Writes: pooled_cohort_categories.csv, pooled_cohort_agreement.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
PCE <- list( # age, age2, tc, age*tc, hdl, age*hdl, treated sbp, age*treated sbp, untreated sbp, age*untreated sbp, smoker, age*smoker, diabetes; mean; S10
  white_2 = list(b = c(-29.799, 4.884, 13.540, -3.114, -13.578, 3.149, 2.019, 0, 1.957, 0, 7.574, -1.665, .661), m = -29.18, s = .9665),
  black_2 = list(b = c(17.114, 0, .940, 0, -18.920, 4.475, 29.291, -6.432, 27.820, -6.087, .691, 0, .874), m = 86.61, s = .9533),
  white_1 = list(b = c(12.344, 0, 11.853, -2.664, -7.990, 1.769, 1.797, 0, 1.764, 0, 7.837, -1.795, .658), m = 61.18, s = .9144),
  black_1 = list(b = c(2.469, 0, .302, 0, -.307, 0, 1.916, 0, 1.809, 0, .549, 0, .645), m = 19.54, s = .8954))
pce <- function(age, tc, hdl, sbp, treated, smoker, diabetes, black, sex) {
  a <- log(age); x <- cbind(a, a^2, log(tc), a * log(tc), log(hdl), a * log(hdl), treated * log(sbp), treated * a * log(sbp),
                            (1 - treated) * log(sbp), (1 - treated) * a * log(sbp), smoker, a * smoker, diabetes)
  out <- rep(NA_real_, length(age)); k <- paste0(ifelse(black, "black_", "white_"), sex)
  for (e in names(PCE)) { i <- which(k == e); if (length(i)) out[i] <- 1 - PCE[[e]]$s^exp(x[i, , drop = FALSE] %*% PCE[[e]]$b - PCE[[e]]$m) }
  out
}
ex <- 100 * pce(rep(55, 4), rep(213, 4), rep(50, 4), rep(120, 4), rep(0, 4), rep(0, 4), rep(0, 4), c(FALSE, TRUE, FALSE, TRUE), c(2, 2, 1, 1))
stopifnot(all(abs(ex - c(2.1, 3.0, 5.3, 6.1)) < .15))   # printed examples are rounded
D <- full_design(band_frame()); v <- D$variables
D$variables$p <- pce(v$age, v$tc, v$hdl, v$sbp, v$bp_tx, v$smoking, v$diabetes, v$RIDRETH3 %in% 4, v$sex)
pop <- subset(D, score_ready %in% TRUE & age >= 40 & age <= 79 & statin %in% 0 & !is.na(p)); w <- pop$variables
B <- subset(pop, ascvd10 >= .03 & ascvd10 < .05); b <- B$variables$p
save_table(rbind(share(B, b < .05, "Below 5%"), share(B, b >= .05 & b < .075, "5% to <7.5%"), share(B, b >= .075 & b < .20, "7.5% to <20%"), share(B, b >= .20, "20% or higher")), "pooled_cohort_categories")
agree <- function(lo, hi, lab) { x <- w$p >= lo & w$p < hi; y <- w$ascvd10 >= .03 & w$ascvd10 < .05; po <- mean(x == y); pe <- mean(x) * mean(y) + mean(!x) * mean(!y)
  data.frame(band = lab, population = nrow(w), n_band = sum(x), n_both = sum(x & y), n_prevent = sum(y), agreement = 100 * po, kappa = (po - pe) / (1 - pe)) }
save_table(rbind(agree(.03, .05, "3% to <5%"), agree(.05, .075, "5% to <7.5%")), "pooled_cohort_agreement")
cat("Pooled cohort comparison written\n")
