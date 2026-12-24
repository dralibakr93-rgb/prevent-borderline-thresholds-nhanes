# Recomputes the headline values from results/tables and checks them against the values reported in
# the manuscript (data/reference/headline_values.csv), after rounding to the reported precision.
# Also checks the PREVENT equations against fixed profiles and that every expected output exists.
# Writes results/verification/headline_check.csv; stops with an error on any mismatch.

source("code/00_setup.R")
ref <- read.csv(file.path(paths$reference, "headline_values.csv"))
half_up <- function(x, d) sign(x) * floor(abs(x) * 10^d + 0.5 + 1e-9) / 10^d
check <- do.call(rbind, lapply(seq_len(nrow(ref)), function(i) {
  r <- ref[i, ]
  d <- read_table(r$file)
  z <- d[with(d, eval(parse(text = r$filter))), , drop = FALSE]
  if (nrow(z) != 1) stop("Selection for '", r$item, "' returned ", nrow(z), " rows")
  value <- as.numeric(z[[r$column]]) * r$scale
  data.frame(item = r$item, reported = r$reported, regenerated = sprintf(paste0("%.", r$decimals, "f"), half_up(value, r$decimals)),
             regenerated_full = value, match = abs(half_up(value, r$decimals) - r$reported) < 1e-9,
             source = paste0("results/tables/", r$file, ".csv"))
}))
dir.create(paths$verification, showWarnings = FALSE, recursive = TRUE)
write.csv(check, file.path(paths$verification, "headline_check.csv"), row.names = FALSE)

profiles <- check_prevent_profiles()
expected_figures <- c(paste0("Figure_", 1:4), paste0("Figure_S", 1:3), "Graphical_abstract")

## The primary-analysis row of the sensitivity summary must reproduce the primary estimates.
ss <- read_table("sensitivity_summary"); s1 <- ss[ss$scenario_id == "s01", ]
tn <- read_table("thresholds_next_steps"); t2 <- read_table("table2_bp_review_categories"); u <- t2[t2$key == "u_st2", ]
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-12))
primary_consistent <- same(s1[s1$measure == "either_threshold", c("percent", "lower", "upper")], tn[tn$variable == "any_threshold", c("value", "lower", "upper")]) &&
  same(s1[s1$measure == "untreated_stage2", c("percent", "lower", "upper")], u[c("overall", "overall_lower", "overall_upper")]) &&
  same(s1[s1$measure == "share_untreated_stage2_below_both", c("percent", "lower", "upper")], u[c("share_below", "share_lower", "share_upper")])
missing_figures <- expected_figures[!file.exists(file.path(paths$figures, paste0(expected_figures, ".png")))]
cat(sprintf("Headline values: %d of %d match the manuscript\n", sum(check$match), nrow(check)))
cat("PREVENT equations, maximum difference from the check profiles:", format(profiles, digits = 3), "\n")
cat("Result tables:", length(list.files(paths$tables, pattern = "csv$")), "; missing figures:", if (length(missing_figures)) paste(missing_figures, collapse = ", ") else "none", "\n")
if (!all(check$match)) { print(check[!check$match, ]); stop("Headline values differ from the manuscript") }
if (length(missing_figures)) stop("Missing figures")
cat("Sensitivity summary, primary-analysis rows equal the primary estimates:", primary_consistent, "\n")
if (!primary_consistent) stop("Primary-analysis rows of sensitivity_summary.csv differ from the primary estimates")
