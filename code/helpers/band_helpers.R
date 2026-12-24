# Analysis frame, rescoring and proportion helpers for the scripts 23-28 (untreated stage 2 BP,
# recalculation with inputs at reference levels, awareness and care, 30-year risk, subgroups,
# pooled cohort equations). The design is built on every examined record and each group is a domain.

AGE_GROUPS <- c("30-49", "50-59", "60-79")

## Adds one raw file set (all cycles stacked) by participant number.
read_stack <- function(files, vars) bind_rows(lapply(files, function(f) {
  x <- as.data.frame(read_xpt(file.path(paths$raw_nhanes, paste0(f, ".xpt")))); x[intersect(c("SEQN", vars), names(x))]
}))

band_frame <- function() {
  P <- prepare_primary(read_frame("primary_2011_2020"))
  P$age_group <- as.character(cut(P$age, c(29, 49, 59, 79), labels = AGE_GROUPS))
  ex <- Reduce(function(a, b) merge(a, b, by = "SEQN", all = TRUE), list(
    read_stack(c("HIQ_G", "HIQ_H", "HIQ_I", "P_HIQ"), "HIQ011"),
    read_stack(c("HUQ_G", "HUQ_H", "HUQ_I", "P_HUQ"), c("HUQ030", "HUQ050", "HUQ051"))))
  stopifnot(!anyDuplicated(ex$SEQN))
  P <- merge(P, ex, by = "SEQN", all.x = TRUE, sort = FALSE); P <- P[order(P$SEQN), ]
  yn <- function(x, yes, no) ifelse(x %in% yes, 1, ifelse(x %in% no, 0, NA))
  P$told <- yn(P$BPQ020, 1, 2); P$never_told <- 1 - P$told
  P$insured <- yn(P$HIQ011, 1, 2); P$usual_place <- yn(P$HUQ030, c(1, 3), 2)
  visits <- ifelse(is.na(P$HUQ051), P$HUQ050, P$HUQ051)
  P$visit_12m <- ifelse(visits %in% 0, 0, ifelse(!is.na(visits) & visits >= 1 & visits < 77, 1, NA))
  ## hypertension at 140/90 and at 130/80 mmHg, treatment and control
  P$htn140 <- as.numeric(P$stage2 == 1 | P$bp_tx == 1); P$htn130 <- as.numeric(P$sbp >= 130 | P$dbp >= 80 | P$bp_tx == 1)
  P$control140 <- as.numeric(P$bp_tx == 1 & P$sbp < 140 & P$dbp < 90)
  P$control130 <- as.numeric(P$bp_tx == 1 & P$sbp < 130 & P$dbp < 80)
  P$below_both <- as.numeric(!P$any_threshold)
  ## individual readings, in order; a systolic reading counts when it is above zero
  sy <- as.matrix(P[c(paste0("BPXSY", 1:4))]); di <- as.matrix(P[c(paste0("BPXDI", 1:4))])
  os <- cbind(as.matrix(P[paste0("BPXOSY", 1:3)]), NA); od <- cbind(as.matrix(P[paste0("BPXODI", 1:3)]), NA)
  k <- P$special %in% TRUE; sy[k, ] <- os[k, ]; di[k, ] <- od[k, ]
  sy[!is.finite(sy) | sy <= 0] <- NA; di[!is.finite(di)] <- NA
  P$n_readings <- rowSums(!is.na(sy))
  take <- function(m) apply(sy, 1, function(x) { x <- x[!is.na(x)]; if (length(x)) mean(x[seq_len(min(m, length(x)))]) else NA_real_ })
  P$sbp_first <- take(1); P$sbp_first2 <- take(2); P$sbp_every <- take(4)
  high <- sy >= 140 | (!is.na(di) & di >= 90); high[is.na(sy)] <- FALSE
  P$every_reading_stage2 <- as.numeric(P$n_readings >= 2 & rowSums(high) == P$n_readings)
  P
}
full_design <- function(P) svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = P[P$analysis_weight > 0, ])

## 10- or 30-year PREVENT-ASCVD without the input-range screen; used only for recalculated profiles,
## where lowering cholesterol can take total cholesterol below the accepted range.
ascvd <- function(d, time = "10yr") {
  ans <- rep(NA_real_, nrow(d))
  for (s in 1:2) { i <- which(d$sex == s); if (length(i)) ans[i] <- plogis(terms_matrix(d[i, ], time) %*% coefs[[time]][[paste0(c("male", "female")[s], "_ascvd")]]) }
  ans
}
## One input at its reference level, reported treatment unchanged.
with_input <- function(d, input, sbp = 120, nonhdl = 130) {
  if (input == "sbp") d$sbp <- pmin(d$sbp, sbp)
  if (input == "nonhdl") d$tc <- d$hdl + pmin(d$tc - d$hdl, nonhdl)
  if (input == "smoking") d$smoking <- 0
  if (input == "diabetes") d$diabetes <- 0
  if (input == "egfr") d$egfr <- pmax(d$egfr, 90)
  d
}
## Every modifiable input at its reference level and no treatment; age, sex and HDL cholesterol as measured.
reference_profile <- function(d, sbp = 120, nonhdl = 130) {
  for (i in c("smoking", "diabetes", "egfr")) d <- with_input(d, i)
  d <- with_input(with_input(d, "sbp", sbp = sbp), "nonhdl", nonhdl = nonhdl); d$bp_tx <- 0; d
}

## Korn-Graubard proportion of a 0/1 variable or logical vector in domain Z, as one row.
share <- function(Z, z, measure, group = "") {
  if (is.character(z)) z <- Z$variables[[z]]
  keep <- !is.na(z); Z$variables$z <- as.numeric(z); if (!all(keep)) Z <- Z[which(keep), ]
  r <- kg(Z, measure)
  data.frame(measure = measure, group = group, n = r$n, N = r$N, percent = r$percent, lower = r$lower, upper = r$upper,
             design_df = r$design_df, meets_nchs = startsWith(r$NCHS_status, "PRESENT"), NCHS_status = r$NCHS_status)
}
by_age <- function(Z, z, measure) do.call(rbind, c(list(share(Z, z, measure, "All ages")), lapply(AGE_GROUPS, function(g) {
  i <- which(Z$variables$age_group == g); if (length(i)) share(Z[i, ], if (is.character(z)) z else z[i], measure, g) })))
