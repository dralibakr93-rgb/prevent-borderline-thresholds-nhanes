# Measured risk factors by threshold status (Table 2), BP categories by CVD threshold (Figure 4)
# and population totals (millions) of each finding.
# Writes: table2_risk_factors.csv, table2_bp_review_categories.csv (flag_* = does not meet the NCHS
#         presentation standards), bp_categories_by_cvd_threshold.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs(); d <- pd$d

## Table 2, single findings: prevalence overall, below both, either threshold, and the share of
## affected adults below both thresholds.
keys <- c("stage2", "untreated2", "above_target", "smoking", "obesity", "albuminuria", "unrecognized_dm")
t2 <- lapply(keys, function(x) {
  z <- kg_var(d, x); be <- kg_var(subset(d, !any_threshold), x); ab <- kg_var(subset(d, any_threshold), x)
  ss <- subset(d, get(x) == 1); ss$variables$below <- !ss$variables$any_threshold; sh <- kg_var(ss, "below")
  data.frame(variable = x, n = z$n, N = z$N, All = fmt_kg(z), Below = fmt_kg(be), Either = fmt_kg(ab), Share_below = fmt_kg(sh))
})
save_table(do.call(rbind, t2), "table2_risk_factors")

## Table 2, BP review categories, and population totals (millions) for every finding. Kidney
## status is indeterminate when UACR is missing and eGFR is >=60.
kg_nchs <- function(des, expr_y, domain) {
  dd <- subset(des, eval(domain, des$variables)); y <- as.numeric(eval(expr_y, dd$variables)); dd$variables$.y <- y
  m <- svymean(~.y, dd); p <- as.numeric(coef(m)); V <- as.numeric(vcov(m)); n <- sum(!is.na(y)); df <- degf(dd)
  ne <- if (V > 0) min(n, p * (1 - p) / V) else n
  ne <- ne * (qt(0.975, n - 1) / qt(0.975, df))^2; ne <- min(ne, n)
  x <- p * ne
  lo <- if (x > 0) qbeta(0.025, x, ne - x + 1) else 0
  hi <- if (x < ne) qbeta(0.975, x + 1, ne - x) else 1
  w <- hi - lo
  flag <- n < 30 || ne < 30 || w >= .30 || (w > .05 && w / p > 1.30) || df < 8
  c(est = 100 * p, lower = 100 * lo, upper = 100 * hi, n = sum(y == 1, na.rm = TRUE), N = n, df = df, nchs_flag = flag)
}
K <- read_frame("primary_2011_2020")
dp <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = K[!is.na(K$analysis_weight) & K$analysis_weight > 0, ])
v <- dp$variables
v$p2 <- v$score_ready %in% TRUE & v$ascvd10 >= 0.03 & v$ascvd10 < 0.05 & v$statin %in% 0
v$cvdf <- v$total_cvd10 >= 0.075; v$eith <- v$cvdf | v$heart_failure10 >= 0.05
st2 <- v$sbp >= 140 | v$dbp >= 90
st1 <- !st2 & ((v$sbp >= 130 & v$sbp < 140) | (v$dbp >= 80 & v$dbp < 90))
kid <- v$egfr < 60 | (!is.na(v$uacr) & v$uacr >= 30)
kid_ind <- ifelse(is.na(v$uacr) & v$egfr >= 60, NA, kid)
v$below <- !v$eith
v$u_st2 <- v$bp_tx %in% 0 & st2
v$u_st1_ind <- ifelse(v$bp_tx %in% 0 & st1, ifelse(v$diabetes %in% 1, TRUE, kid_ind), FALSE)
v$u_st1_thr <- v$bp_tx %in% 0 & st1 & v$cvdf & !(v$u_st1_ind %in% TRUE) & !is.na(v$u_st1_ind)
v$u_any <- ifelse(is.na(v$u_st1_ind), NA, v$u_st2 | v$u_st1_ind | v$u_st1_thr)
v$tx_above <- v$bp_tx %in% 1 & (v$sbp >= 130 | v$dbp >= 80)
v$bp_any <- ifelse(is.na(v$u_any), NA, v$u_any | v$tx_above)
v$smk <- v$smoking %in% 1; v$obe <- v$bmi >= 30
v$alb <- ifelse(is.na(v$uacr), NA, v$uacr >= 30)
v$dysg <- ifelse(is.na(v$hba1c), NA, v$hba1c >= 6.5 & v$diabetes %in% 0)
dp$variables <- v
needs <- c(u_st2 = "Untreated stage 2 BP", u_st1_ind = "Untreated stage 1 BP with diabetes or kidney marker",
           u_st1_thr = "Untreated stage 1 BP without diabetes or kidney marker, CVD threshold met",
           u_any = "Any untreated BP category warranting medication assessment", tx_above = "Above-target BP during reported treatment",
           bp_any = "Any defined BP review category", smk = "Current smoking", obe = "Obesity", alb = "Albuminuria",
           dysg = "HbA1c >=6.5% without reported diabetes")
rows <- lapply(names(needs), function(x) {
  X <- as.name(x)
  o <- kg_nchs(dp, X, substitute(p2 & !is.na(X), list(X = X)))
  a <- kg_nchs(dp, X, substitute(p2 & !is.na(X) & below, list(X = X)))
  f <- kg_nchs(dp, X, substitute(p2 & !is.na(X) & !below, list(X = X)))
  s <- kg_nchs(dp, quote(below), substitute(p2 & X %in% TRUE, list(X = X)))
  tt <- svytotal(as.formula(paste0("~as.numeric(p2 & ", x, " %in% TRUE)")), dp); ci <- confint(tt, df = degf(dp)) / 1e6
  data.frame(key = x, finding = needs[[x]], n = o["n"], N = o["N"], overall = o["est"], overall_lower = o["lower"], overall_upper = o["upper"],
             below = a["est"], below_lower = a["lower"], below_upper = a["upper"], below_n = a["n"], below_N = a["N"],
             either = f["est"], either_lower = f["lower"], either_upper = f["upper"], either_n = f["n"], either_N = f["N"],
             share_below = s["est"], share_lower = s["lower"], share_upper = s["upper"], cases_below = s["n"], cases = s["N"],
             millions = coef(tt) / 1e6, millions_lower = ci[1], millions_upper = ci[2],
             flag_overall = as.logical(o["nchs_flag"]), flag_below = as.logical(a["nchs_flag"]), flag_either = as.logical(f["nchs_flag"]),
             flag_share = as.logical(s["nchs_flag"]), row.names = NULL)
})
save_table(do.call(rbind, rows), "table2_bp_review_categories")

## BP categories within each CVD threshold group (Figure 4).
bp <- list()
for (g in c(FALSE, TRUE)) {
  dd <- subset(d, cvd_threshold == g)
  for (cat in unique(na.omit(d$variables$bp_category))) {
    dd$variables$z <- as.numeric(dd$variables$bp_category == cat)
    bp[[paste(g, cat)]] <- cbind(cvd_threshold = g, category = cat, kg_var(dd, "z"))
  }
}
save_table(do.call(rbind, bp), "bp_categories_by_cvd_threshold")
cat("Table 2 rows written\n")
