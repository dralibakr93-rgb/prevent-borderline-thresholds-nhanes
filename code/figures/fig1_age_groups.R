# Figure 1. Untreated stage 2 BP, untreated stage 2 BP in adults never told, and PREVENT thresholds by age.
# Reads results/tables/age_groups_thresholds_bp.csv and bp_checks.csv. Writes results/figures/Figure_1.*
source("code/00_setup.R"); source("code/helpers/figure_style.R")
a <- read_table("age_groups_thresholds_bp"); b <- read_table("bp_checks"); ag <- c("30-49", "50-59", "60-79")
a$star <- !startsWith(a$NCHS_status, "PRESENT"); b <- b[b$measure == "Untreated stage 2 BP and never told, all adults" & b$group %in% ag, ]
S <- c("Untreated stage 2 BP", "Untreated stage 2 BP, never told of high BP", "Met either PREVENT threshold")
k <- c("percent", "lower", "upper", "star"); g <- function(m) a[a$measure == m, ]
d <- rbind(data.frame(series = S[1], age = g("untreated_stage2")$age_group, N = g("untreated_stage2")$N, g("untreated_stage2")[k]),
           data.frame(series = S[2], age = b$group, N = b$N, percent = b$percent, lower = b$lower, upper = b$upper, star = !b$meets_nchs),
           data.frame(series = S[3], age = g("either_threshold")$age_group, N = g("either_threshold")$N, g("either_threshold")[k]))
d$series <- factor(d$series, S); d$x <- factor(sprintf("%s years\n(n = %s)", sub("-", " to ", d$age), d$N)); stopifnot(nrow(d) == 9)
p <- bars_ci(d, setNames(c(TF_NAVY, TINT, WARM), S), "Adults in the age group, %", ymax = 50, by = 10, gap = 1)
export_figure(p, "Figure_1", FIG_W, 3.5); write.csv(d, "results/figures/Figure_1_values.csv", row.names = FALSE)
