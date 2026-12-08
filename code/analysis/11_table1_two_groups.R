# Characteristics of the primary sample (Table 1): all adults, adults below both PREVENT
# thresholds and adults who met either threshold (PREVENT-CVD >=7.5% or PREVENT-HF >=5%), with
# the absolute standardized difference between the last two groups; weighted share of each joint
# threshold state, with and without statin users.
# Writes: table1_two_groups.csv, threshold_state_shares.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs(); d <- pd$d

## Each cell gives the printed string (Table 1 formats; * marks a proportion that does not meet the
## NCHS presentation standards) and the numeric values: mean and SD, median and quartiles, or the
## percentage with its Korn-Graubard 95% CI; analytic_n counts adults with the variable measured.
groups <- list(All = d, Below_both = subset(d, !any_threshold), Met_either = subset(d, any_threshold))
stopifnot(nrow(groups$Below_both$variables) == 1131, nrow(groups$Met_either$variables) == 252)
cell <- function(g, x, type) {
  g <- subset(g, !is.na(get(x)))
  m <- as.numeric(coef(svymean(reformulate(x), g))); v <- as.numeric(coef(svyvar(reformulate(x), g)))
  out <- list(m = m, v = v, analytic_n = nrow(g$variables), value = NA_real_, sd = NA_real_, q1 = NA_real_, q3 = NA_real_,
              lower = NA_real_, upper = NA_real_, flagged = NA)
  if (type == "prop") {
    z <- kg_var(g, x); out$display <- paste0(sprintf("%.1f", z$value), ifelse(z$unreliable, "*", ""))
    out$value <- z$value; out$lower <- z$lower; out$upper <- z$upper; out$flagged <- z$unreliable
  } else if (type == "mean") {
    out$display <- sprintf("%.1f (%.1f)", m, sqrt(v)); out$value <- m; out$sd <- sqrt(v)
  } else {
    q <- as.numeric(coef(svyquantile(reformulate(x), g, c(.25, .5, .75), ci = FALSE)))
    out$display <- sprintf(if (x == "uacr") "%.1f (%.1f-%.1f)" else "%.2f (%.2f-%.2f)", q[2], q[1], q[3])
    out$value <- q[2]; out$q1 <- q[1]; out$q3 <- q[3]
  }
  out
}
## Absolute standardized difference, met either versus below both: difference in weighted means
## (or proportions) over the square root of the mean of the two weighted variances (p(1 - p) for
## proportions).
smd <- function(a, b, type) {
  if (type == "prop") { va <- a$m * (1 - a$m); vb <- b$m * (1 - b$m) } else { va <- a$v; vb <- b$v }
  abs(a$m - b$m) / sqrt((va + vb) / 2)
}
num_cols <- c("analytic_n", "value", "sd", "q1", "q3", "lower", "upper", "flagged")
rows <- lapply(seq_len(nrow(table1_spec)), function(i) {
  x <- table1_spec$variable[i]; type <- table1_spec$type[i]
  vals <- lapply(groups, cell, x = x, type = type); s <- smd(vals$Met_either, vals$Below_both, type)
  r <- data.frame(variable = x, label = table1_spec$label[i], type = type, All = vals$All$display, Below_both = vals$Below_both$display,
                  Met_either = vals$Met_either$display, abs_SMD_printed = sprintf("%.2f", s), abs_SMD = s)
  for (g in names(groups)) for (k in num_cols) r[[paste0(g, "_", k)]] <- vals[[g]][[k]]
  r
})
t1 <- do.call(rbind, rows)
shares <- sapply(groups, function(g) 100 * sum(weights(g)) / sum(weights(d)))
counts <- sapply(groups, function(g) nrow(g$variables))
top <- data.frame(variable = c("n", "population_share"), label = c("Participants, n", "Population share, %"), type = c("count", "share"),
                  All = c(counts[["All"]], sprintf("%.1f", shares[["All"]])), Below_both = c(counts[["Below_both"]], sprintf("%.1f", shares[["Below_both"]])),
                  Met_either = c(counts[["Met_either"]], sprintf("%.1f", shares[["Met_either"]])), abs_SMD_printed = "", abs_SMD = NA_real_)
for (g in names(groups)) for (k in num_cols) top[[paste0(g, "_", k)]] <- if (k == "value") c(counts[[g]], shares[[g]]) else
  if (k == "analytic_n") counts[[g]] else NA
t1 <- rbind(top, t1)
save_table(t1, "table1_two_groups")

## Weighted share of each threshold state, with and without statin users.
K <- read_frame("primary_2011_2020")
S <- primary_design(K)
sh <- function(pop) bind_rows(lapply(c("S1", "S2", "S3", "S4"), function(s) {
  Z <- subset(S, get(pop)); Z$variables$z <- as.numeric(Z$variables$state == s); r <- kg(Z, s)
  data.frame(population = pop, group = s, N = r$N, n = r$n, percent = r$percent, lower = r$lower, upper = r$upper, NCHS = r$NCHS_status)
}))
save_table(bind_rows(sh("P2"), sh("P1")), "threshold_state_shares")
cat("Table 1 groups:", paste(counts, collapse = ", "), "\n")
