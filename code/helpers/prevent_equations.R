# Base sex-specific PREVENT equations (Khan et al., Circulation 2024) with the
# coefficients of the preventr package, version 0.12.0, stored in data/reference.
# Sourced by code/00_setup.R.

coefs <- list(
  `10yr` = read.csv("data/reference/preventr_base_10yr_coefficients.csv"),
  `30yr` = read.csv("data/reference/preventr_base_30yr_coefficients.csv")
)

## Model terms in the order of the coefficient tables.
terms_matrix <- function(d, time = "10yr") {
  a <- (d$age - 55) / 10
  n <- (d$tc - d$hdl) * .02586 - 3.5
  h <- (d$hdl * .02586 - 1.3) / .3
  s1 <- (pmin(d$sbp, 110) - 110) / 20
  s2 <- (pmax(d$sbp, 110) - 130) / 20
  b1 <- (pmin(d$bmi, 30) - 25) / 5
  b2 <- (pmax(d$bmi, 30) - 30) / 5
  e1 <- (pmin(d$egfr, 60) - 60) / -15
  e2 <- (pmax(d$egfr, 60) - 90) / -15
  z <- cbind(age = a, age_squared = a^2, non_hdl_c = n, hdl_c = h, sbp_lt_110 = s1,
             sbp_gte_110 = s2, dm = d$diabetes, smoking = d$smoking, bmi_lt_30 = b1,
             bmi_gte_30 = b2, egfr_lt_60 = e1, egfr_gte_60 = e2, bp_tx = d$bp_tx,
             statin = d$statin, bp_tx_sbp_gte_110 = d$bp_tx * s2,
             statin_non_hdl_c = d$statin * n, age_non_hdl_c = a * n, age_hdl_c = a * h,
             age_sbp_gte_110 = a * s2, age_dm = a * d$diabetes, age_smoking = a * d$smoking,
             age_bmi_gte_30 = a * b2, age_egfr_lt_60 = a * e1, constant = 1)
  if (time == "10yr") z <- z[, colnames(z) != "age_squared", drop = FALSE]
  z
}

## Predicted risks (total CVD, ASCVD, HF); NA outside the accepted input ranges.
predict_base <- function(d, time = "10yr") {
  ok <- complete.cases(d[prevent_inputs]) & d$age >= 30 & d$age <= ifelse(time == "30yr", 59, 79) &
    d$sex %in% c(1, 2) & d$tc >= 130 & d$tc <= 320 & d$hdl >= 20 & d$hdl <= 100 &
    d$sbp >= 90 & d$sbp <= 200 & d$egfr >= 15 & d$egfr <= 140 & d$bmi >= 18.5 & d$bmi <= 39.9
  ok[is.na(ok)] <- FALSE
  ans <- matrix(NA_real_, nrow(d), 3, dimnames = list(NULL, c("total_cvd", "ascvd", "heart_failure")))
  for (sex in c(1, 2)) {
    ii <- which(ok & d$sex == sex)
    if (!length(ii)) next
    z <- terms_matrix(d[ii, ], time)
    sx <- if (sex == 1) "male" else "female"
    for (outcome in colnames(ans)) ans[ii, outcome] <- plogis(z %*% coefs[[time]][[paste0(sx, "_", outcome)]])
  }
  ans
}

## Adds the 10-year risks (total CVD, ASCVD, HF) to a cycle frame; NA unless every input is
## complete and within the accepted range.
score <- function(d) {
  r10 <- predict_base(d)
  for (o in colnames(r10)) d[[paste0(o, "10")]] <- ifelse(d$score_ready, r10[, o], NA_real_)
  stopifnot(!anyNA(d$ascvd10[d$score_ready]))
  d
}

## Recomputes eGFR, eligibility and all risks after an input has changed.
rescore <- function(d) {
  d$egfr <- egfr(d$scr, d$age, d$sex)
  d$complete_inputs <- complete.cases(d[prevent_inputs])
  d$in_input_range <- in_range(d)
  d$score_ready <- d$clinical_candidate & d$complete_inputs & d$in_input_range
  score(d)
}

## UACR-enhanced 10-year equations (base terms plus log UACR; preventr 0.12.0 coefficients).
uacr_coefs <- read.csv("data/reference/preventr_uacr_10yr_coefficients.csv")
uacr_scores <- function(d) {
  z <- cbind(terms_matrix(d, "10yr")[, 1:22], log_uacr = log(d$uacr), missing_uacr = 0, constant = 1)
  ans <- matrix(NA_real_, nrow(d), 3, dimnames = list(NULL, c("ascvd", "total_cvd", "heart_failure")))
  for (sx in c("male", "female")) for (o in colnames(ans)) {
    i <- d$sex == if (sx == "male") 1 else 2
    ans[i, o] <- plogis(z[i, , drop = FALSE] %*% uacr_coefs[[paste(sx, o, sep = "_")]])
  }
  ans
}

## Check against risks from the arithmetic of the AHA PREVENT online calculator (version 1.28.2)
## for 12 fixed profiles (data/reference/prevent_check_profiles.csv).
check_prevent_profiles <- function() {
  pr <- read.csv("data/reference/prevent_check_profiles.csv")
  ours <- numeric(nrow(pr))
  for (eq in c("base_10yr", "base_30yr", "uacr_10yr")) {
    j <- paste(pr$equation, pr$horizon, sep = "_") == eq
    r <- switch(eq, base_10yr = predict_base(pr[j, ]), base_30yr = predict_base(pr[j, ], "30yr"), uacr_10yr = uacr_scores(pr[j, ]))
    ours[j] <- r[cbind(seq_len(sum(j)), match(pr$outcome[j], colnames(r)))]
  }
  err <- max(abs(ours - pr$probability))
  stopifnot(err < 1e-10)
  err
}
