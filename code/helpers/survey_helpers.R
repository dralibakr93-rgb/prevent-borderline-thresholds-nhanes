# Survey estimation helpers: Korn-Graubard proportions with the NCHS presentation
# standards. Sourced by code/00_setup.R.

## NCHS data presentation standards for proportions (Parker et al., 2017).
decision <- function(N, ne, p, ci, df, boundary) {
  width <- diff(ci)
  if (N < 30 || ne < 30) return("SUPPRESS: nominal or effective denominator <30")
  if (!all(is.finite(ci))) return("REVIEW: interval unavailable")
  if (width >= .30) return("SUPPRESS: absolute CI width >=0.30")
  if (width > .05 && width / p > 1.30) return("SUPPRESS: relative CI width >130% with absolute width >0.05")
  if (boundary) return("REVIEW: boundary proportion; nominal-N interval convention")
  if (df < 8) return("REVIEW: fewer than 8 design degrees of freedom")
  "PRESENT: meets numerical NCHS criteria"
}

## Korn-Graubard proportion of the 0/1 variable z in design S (finite-df effective sample
## size, capped at the nominal denominator).
kg <- function(S, label) {
  z <- S$variables$z
  stopifnot(!anyNA(z), all(z %in% 0:1))
  N <- length(z); n <- sum(z); f <- svymean(~z, S)
  p <- as.numeric(coef(f)); v <- as.numeric(vcov(f)); df <- degf(S); boundary <- n %in% c(0, N)
  raw_ne <- if (boundary) NA_real_ else p * (1 - p) / v
  ne <- if (boundary) N else min(N, raw_ne)
  adjusted_ne <- if (boundary) N else ne * (qt(.025, N - 1) / qt(.025, df))^2
  ci <- if (n == 0) c(0, qbeta(.975, 1, N)) else if (n == N) c(qbeta(.025, N, 1), 1) else
    c(qbeta(.025, adjusted_ne * p, adjusted_ne * (1 - p) + 1), qbeta(.975, adjusted_ne * p + 1, adjusted_ne * (1 - p)))
  a <- decision(N, ne, p, ci, df, boundary)
  comp <- decision(N, ne, 1 - p, 1 - rev(ci), df, boundary)
  data.frame(estimate = label, N = N, n = n, percent = 100 * p, lower = 100 * ci[1], upper = 100 * ci[2],
             variance = v, effective_N_uncapped = raw_ne, effective_N_capped = ne,
             effective_N_df_adjusted = adjusted_ne, design_df = df, absolute_CI_width = diff(ci),
             relative_CI_width = if (p > 0) diff(ci) / p else NA_real_, NCHS_status = a,
             complement_status = comp, boundary = boundary)
}

## The same Korn-Graubard proportion for a named variable of design d (missing values
## dropped), with a single reliability flag.
kg_var <- function(d, x) {
  d <- subset(d, !is.na(get(x)))
  d$variables$z <- as.numeric(d$variables[[x]])
  n <- nrow(d$variables); count <- sum(d$variables$z); f <- svymean(~z, d)
  p <- as.numeric(coef(f)); v <- as.numeric(vcov(f)); df <- degf(d); boundary <- count %in% c(0, n)
  ne <- if (boundary) n else min(n, p * (1 - p) / v)
  adj <- if (boundary) n else ne * (qt(.025, n - 1) / qt(.025, df))^2
  ci <- if (count == 0) c(0, qbeta(.975, 1, n)) else if (count == n) c(qbeta(.025, n, 1), 1) else
    c(qbeta(.025, adj * p, adj * (1 - p) + 1), qbeta(.975, adj * p + 1, adj * (1 - p)))
  width <- diff(ci)
  bad <- n < 30 || ne < 30 || width >= .30 || (width > .05 && width / p > 1.30) || boundary || df < 8
  data.frame(value = 100 * p, lower = 100 * ci[1], upper = 100 * ci[2], N = n, n = count,
             effective_n = ne, design_df = df, unreliable = bad)
}
fmt_kg <- function(z) sprintf("%.1f (%.1f-%.1f)%s", z$value, z$lower, z$upper, ifelse(z$unreliable, "*", ""))

## Kish effective sample size of a weight vector.
kish <- function(w) sum(w)^2 / sum(w^2)
