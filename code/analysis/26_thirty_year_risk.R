# 30-year PREVENT-ASCVD risk in adults aged 30-59 years, at measured systolic BP and at 120 mmHg
# (Supplementary Table S5, panel D).
# Writes: thirty_year_share.csv, thirty_year_quantiles.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
err <- check_prevent_profiles(); cat("Largest difference from the check profiles:", format(err, digits = 2), "\n")
d <- subset(full_design(band_frame()), domain_primary & age <= 59); v <- d$variables; at120 <- with_input(v, "sbp")
d <- update(d, r30 = predict_base(v, "30yr")[, "ascvd"], r30_120 = ascvd(at120, "30yr"), low120 = ascvd(at120) < .03)
stopifnot(!anyNA(d$variables$r30))
d <- update(d, ge10 = as.numeric(r30 >= .10), ge10_120 = as.numeric(r30_120 >= .10))
U <- subset(d, untreated2 == 1); L <- subset(d, low120)
save_table(rbind(by_age(d, "ge10", "30-year estimate 10% or higher, measured BP")[1:3, ], share(U, "ge10", "30-year estimate 10% or higher, measured BP", "Untreated stage 2 BP"),
                 share(U, "ge10_120", "30-year estimate 10% or higher, systolic BP 120 mmHg", "Untreated stage 2 BP"),
                 by_age(L, "ge10_120", "Below 3% at 120 mmHg, 30-year estimate 10% or higher")[1:3, ],
                 share(subset(L, untreated2 == 1), "ge10_120", "Below 3% at 120 mmHg, 30-year estimate 10% or higher", "Untreated stage 2 BP")), "thirty_year_share")
q <- function(Z, x, g) { r <- 100 * svyquantile(reformulate(x), Z, c(.25, .5, .75), ci = TRUE)[[1]]
  data.frame(measure = x, group = g, N = nrow(Z$variables), median = r[2, 1], p25 = r[1, 1], p75 = r[3, 1], median_lower = r[2, 2], median_upper = r[2, 3], minimum = 100 * min(Z$variables[[x]])) }
save_table(rbind(q(d, "r30", "All aged 30-59 years"), q(U, "r30", "Untreated stage 2 BP"), q(U, "r30_120", "Untreated stage 2 BP")), "thirty_year_quantiles")
cat("30-year risk written\n")
