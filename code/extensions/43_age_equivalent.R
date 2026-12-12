# Age equivalent of untreated stage 2 BP (R8 Results and Figure 4 text): for each adult with untreated stage 2 BP,
# the age at which the same profile with systolic BP of 120 mmHg gives the same 10-year PREVENT-ASCVD estimate.
# The age term is extrapolated above 79 years where needed (the equation itself is not limited here).
source("code/00_setup.R"); options(survey.lonely.psu = "adjust")
P <- readRDS("data/derived/primary_extended_scored.rds")
D <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = P[P$analysis_weight > 0, ])
U <- subset(D, domain_primary & untreated2 == 1)
v <- U$variables
asc_free <- function(w) { sx <- if (w$sex == 1) "male" else "female"; z <- terms_matrix(w, "10yr")
  as.numeric(plogis(z %*% coefs[["10yr"]][[paste0(sx, "_ascvd")]])) }
target <- predict_base(v, "10yr")[, "ascvd"]
U$variables$age_equiv <- sapply(seq_len(nrow(v)), function(i) {
  w <- v[i, ]; w$sbp <- 120
  uniroot(function(a) { w$age <- a; asc_free(w) - target[i] }, c(v$age[i], 120), tol = 1e-8)$root - v$age[i]
})
q <- function(dd, lab) { r <- svyquantile(~age_equiv, dd, c(.25, .5, .75), ci = TRUE)$age_equiv
  data.frame(group = lab, n = nrow(dd$variables), p25 = round(r[1, 1], 1), median = round(r[2, 1], 1), p75 = round(r[3, 1], 1),
             median_lower = round(r[2, 2], 1), median_upper = round(r[2, 3], 1)) }
out <- rbind(q(U, "Untreated stage 2 BP, all ages"), q(subset(U, age_group == "30-49"), "Untreated stage 2 BP, aged 30-49"),
             q(subset(U, age_group == "50-59"), "Untreated stage 2 BP, aged 50-59"), q(subset(U, age_group == "60-79"), "Untreated stage 2 BP, aged 60-79"))
write.csv(out, "results/thirty_year_care/05_age_equivalent.csv", row.names = FALSE); print(out)
