# Analysis variables and proportion helpers shared by the UACR-enhanced equations script and the
# sensitivity summary. Each design is built on the full frame before the domain is selected.

## Korn-Graubard proportion that returns a suppressed row when no design df remain.
kg_safe <- function(S, label) {
  if (degf(S) > 0 && nrow(S$variables) > 1) return(kg(S, label))
  z <- S$variables$z; N <- length(z); p <- if (N) weighted.mean(z, weights(S)) else NA_real_
  data.frame(estimate = label, N = N, n = sum(z), percent = 100 * p, lower = NA_real_, upper = NA_real_, design_df = degf(S),
             NCHS_status = "SUPPRESS: no residual design degrees of freedom", complement_status = "SUPPRESS", boundary = sum(z) %in% c(0, N))
}

decorate <- function(d) {
  d$no_flag <- as.integer(d$either == 0)
  d$stage2 <- as.integer(d$sbp >= 140 | d$dbp >= 90)
  d$bp_untreated_stage2 <- as.integer(d$bp_tx == 0 & d$stage2 == 1)
  ## Medication-inventory definition: untreated requires no reported BP treatment and no BP drug
  ## in the 30-day prescription inventory.
  d$bp_untreated_stage2_rx <- as.integer(d$bp_tx == 0 & d$bp_rx == 0 & d$stage2 == 1)
  d
}
design_on <- function(d, w) {
  j <- is.finite(d[[w]]) & d[[w]] > 0 & !is.na(d$SDMVSTRA) & !is.na(d$SDMVPSU)
  svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = as.formula(paste0("~", w)), nest = TRUE, data = d[j, ])
}
## Design for the primary period (SK) and the primary-sample domain (D).
extended_designs <- function() {
  K <- decorate(read_frame("primary_2011_2020"))
  SK <- design_on(K, "analysis_weight")
  list(K = K, SK = SK, D = subset(SK, P2))
}

keep_rows <- function(D, j) D[which(j %in% TRUE), ]
prop <- function(D, v, label = v) {
  j <- !is.na(D$variables[[v]]); Z <- keep_rows(D, j); Z$variables$z <- as.numeric(Z$variables[[v]])
  r <- kg_safe(Z, label); r$missing_N <- sum(!j); r
}
