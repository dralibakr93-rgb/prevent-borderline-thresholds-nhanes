# Reclassification with the UACR-enhanced PREVENT equations in the primary sample (Results text;
# scenario s07 of 21_sensitivity_summary.R). The population stays defined by the base PREVENT-ASCVD
# equation.
# Writes: uacr_reclassification.csv, uacr_availability.csv

source("code/00_setup.R")
source("code/helpers/domain_summaries.R")
ed <- extended_designs()

enh <- list()
pop <- "Contemporary"
Z <- ed$D; d <- Z$variables
ok <- !is.na(d$uacr) & d$uacr >= .1 & d$uacr <= 25000
av <- data.frame(population = pop, N = nrow(d), missing = sum(is.na(d$uacr)), out_of_range = sum(!is.na(d$uacr) & !ok), complete = sum(ok))
Z <- keep_rows(Z, ok); d <- Z$variables; p <- uacr_scores(d)
Z$variables$enh_either <- as.integer(p[, "total_cvd"] >= .075 | p[, "heart_failure"] >= .05)
Z$variables$enh_cvd <- as.integer(p[, "total_cvd"] >= .075); Z$variables$enh_hf <- as.integer(p[, "heart_failure"] >= .05)
Z$variables$enh_borderline <- as.integer(p[, "ascvd"] >= .03 & p[, "ascvd"] < .05)
Z$variables$changed <- as.integer(Z$variables$either != Z$variables$enh_either)
for (v in c("either", "enh_either", "enh_cvd", "enh_hf", "changed", "enh_borderline")) {
  r <- prop(Z, v); r$population <- pop; r$domain <- "Fixed base-defined borderline population"; enh[[paste(pop, v)]] <- r
}
N <- subset(Z, no_flag == 1)
for (v in c("enh_either", "enh_cvd", "enh_hf")) {
  r <- prop(N, v); r$population <- pop; r$domain <- "Base-defined no-flag population"; enh[[paste(pop, v, "no flag")]] <- r
}
save_table(av, "uacr_availability")
save_table(bind_rows(enh), "uacr_reclassification")
cat("UACR-enhanced reclassification written\n")
