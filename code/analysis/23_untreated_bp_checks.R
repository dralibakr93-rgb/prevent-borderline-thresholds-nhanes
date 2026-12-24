# Checks of the untreated stage 2 BP estimate (Supplementary Table S4, panels A and B): systolic BP
# defined in three other ways with every clinical candidate rescored, every individual reading in
# the stage 2 range, and a systolic-only definition; severity, awareness and diastolic-only BP by age.
# Writes: bp_value_definitions.csv, bp_checks.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
P <- band_frame(); D <- full_design(P); v <- D$variables; w <- weights(D) / 1e6
main <- v$domain_primary %in% TRUE
defs <- c(sbp = "Main analysis value", sbp_first = "First valid reading", sbp_first2 = "Mean of first two readings", sbp_every = "Mean of all readings")
out <- do.call(rbind, lapply(names(defs), function(x) {
  k <- v; k$sbp <- v[[x]]; a <- predict_base(k)[, "ascvd"]
  band <- v$clinical_candidate %in% TRUE & !is.na(a) & a >= .03 & a < .05 & v$statin %in% 0
  u <- band & v$bp_tx %in% 0 & (k$sbp >= 140 | v$dbp >= 90)
  low <- ascvd(with_input(k, "sbp")) < .03
  S <- D; S$variables$band <- band; S$variables$u <- u; S$variables$low <- low
  a1 <- share(subset(S, band), "u", "untreated stage 2 BP in band"); a2 <- share(subset(S, u), "low", "below 3% at 120 mmHg")
  data.frame(definition = defs[[x]], band_n = sum(band), band_millions = sum(w[band]), entered = sum(band & !main), left = sum(main & !band),
             changed_millions = sum(w[band != main]), untreated_percent = a1$percent, untreated_lower = a1$lower, untreated_upper = a1$upper,
             low_n = a2$n, low_N = a2$N, low_percent = a2$percent, low_lower = a2$lower, low_upper = a2$upper)
}))
stopifnot(out$band_n[1] == 1383, out$entered[1] == 0)
save_table(out, "bp_value_definitions")

d <- subset(D, domain_primary); U <- subset(d, untreated2 == 1); E <- subset(U, every_reading_stage2 == 1); S <- subset(U, sbp >= 140)
low3 <- function(Z) ascvd(with_input(Z$variables, "sbp")) < .03
block <- function(Z, z, lab) rbind(share(d, z, lab, "All adults in band"), share(Z, "below_both", "Below both thresholds", lab),
                                   share(Z, "never_told", "Never told of high BP", lab), share(Z, low3(Z), "Below 3% at 120 mmHg", lab))
chk <- rbind(by_age(U, "every_reading_stage2", "Every reading 140/90 mmHg or higher"),
             block(E, d$variables$untreated2 == 1 & d$variables$every_reading_stage2 == 1, "Every reading in the stage 2 range"),
             block(S, d$variables$untreated2 == 1 & d$variables$sbp >= 140, "Systolic BP 140 mmHg or higher"),
             by_age(U, "never_told", "Never told of high BP"),
             by_age(d, d$variables$untreated2 == 1 & d$variables$never_told == 1, "Untreated stage 2 BP and never told, all adults"),
             by_age(U, U$variables$sbp >= 160 | U$variables$dbp >= 100, "160/100 mmHg or higher"),
             by_age(U, U$variables$sbp < 140, "Diastolic BP only"),
             share(d, d$variables$untreated2 == 1 & d$variables$any_threshold, "Untreated stage 2 BP and met either threshold", "All adults in band"),
             share(d, d$variables$untreated2 == 1 & d$variables$never_told == 1, "Untreated stage 2 BP and never told", "All adults in band"),
             share(U, "below_both", "Below both thresholds", "Untreated stage 2 BP"))
save_table(chk, "bp_checks")
m <- do.call(rbind, lapply(c("sbp", "dbp"), function(x) { f <- svymean(reformulate(x), U); ci <- confint(f, df = degf(U)); data.frame(variable = x, mean = coef(f)[[1]], lower = ci[1], upper = ci[2]) }))
save_table(m, "untreated_stage2_means")
cat("BP checks written\n")
