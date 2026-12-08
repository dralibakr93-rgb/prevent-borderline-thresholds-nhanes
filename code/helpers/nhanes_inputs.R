# Derivation of the PREVENT inputs from the NHANES public-use files.
# Sourced by code/00_setup.R.

## Column extractor that returns NA when a cycle does not release the variable.
getv <- function(d, n, default = NA_real_) if (n %in% names(d)) d[[n]] else rep(default, nrow(d))
num <- function(x) suppressWarnings(as.numeric(x))

## Mean blood pressure. Auscultatory cycles omit the first reading when more than one is
## available; diastolic zeros are kept only when every reading is zero.
bpmean <- function(x, omit = TRUE, diastolic = FALSE) {
  x <- x[is.finite(x) & x >= 0]
  if (!length(x)) return(NA_real_)
  if (diastolic) {
    if (all(x == 0)) return(0)
    x <- x[x > 0]
  } else {
    x <- x[x > 0]
  }
  if (!length(x)) return(NA_real_)
  if (omit && length(x) > 1) x <- x[-1]
  mean(x)
}

## 2021 CKD-EPI creatinine equation without race (sex: 1 male, 2 female).
egfr <- function(scr, age, sex) {
  k <- ifelse(sex == 2, .7, .9)
  a <- ifelse(sex == 2, -.241, -.302)
  142 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^(-1.2) * .9938^age * ifelse(sex == 2, 1.012, 1)
}

statins <- c("ATORVASTATIN", "FLUVASTATIN", "LOVASTATIN", "PITAVASTATIN", "PRAVASTATIN",
             "ROSUVASTATIN", "SIMVASTATIN", "CERIVASTATIN")
statin_pat <- paste(statins, collapse = "|")
unresolved_pat <- "^(55555|77777|99999)$|UNKNOWN|UNSPECIFIED|UNIDENTIFIED"

## Statin use from drug names in the 30-day prescription file (one row per participant).
collapse_rx <- function(d) {
  use_col <- if ("RXDUSE" %in% names(d)) "RXDUSE" else "RXD030"
  name_col <- if ("RXDDRUG" %in% names(d)) "RXDDRUG" else "RXD240B"
  x <- data.frame(SEQN = d$SEQN, use = num(d[[use_col]]), drug = toupper(trimws(d[[name_col]])))
  x$statin_hit <- !is.na(x$drug) & grepl(statin_pat, x$drug)
  x$unresolved <- is.na(x$drug) | x$drug == "" | grepl(unresolved_pat, x$drug)
  x %>%
    group_by(SEQN) %>%
    summarise(rx_records = n(),
              statin = case_when(any(statin_hit) ~ 1,
                                 all(use == 2 & !is.na(use)) ~ 0,
                                 all(use == 1 & !is.na(use)) & !any(unresolved) ~ 0,
                                 TRUE ~ NA_real_),
              rx_unresolved = any(use == 1 & unresolved, na.rm = TRUE),
              rx_conflict = any(use == 1, na.rm = TRUE) & any(use == 2, na.rm = TRUE),
              .groups = "drop")
}

## Accepted PREVENT input ranges (values outside them are excluded, not truncated).
prevent_inputs <- c("age", "sex", "tc", "hdl", "sbp", "egfr", "bmi", "diabetes", "smoking",
                    "bp_tx", "statin")
in_range <- function(d) {
  r <- with(d, tc >= 130 & tc <= 320 & hdl >= 20 & hdl <= 100 & sbp >= 90 & sbp <= 200 &
              egfr >= 15 & egfr <= 140 & bmi >= 18.5 & bmi <= 39.9)
  r[is.na(r)] <- FALSE
  r
}

## TRUE when no observed (non-missing) input lies outside the accepted ranges.
in_range_observed <- function(d) {
  out <- function(x, lo, hi) !is.na(x) & (x < lo | x > hi)
  !(out(d$tc, 130, 320) | out(d$hdl, 20, 100) | out(d$sbp, 90, 200) | out(d$egfr, 15, 140) | out(d$bmi, 18.5, 39.9))
}
