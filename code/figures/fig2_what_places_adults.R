# Figure 2. (A) Adults still in the band on age, sex and HDL cholesterol alone, by age. (B) Adults with
# untreated stage 2 BP who fell below 3% with one input at its reference level, compared in the same adults.
# Reads reference_profile_by_age.csv, untreated_stage2_systolic_levels.csv, one_input_same_adults.csv.
source("code/00_setup.R"); source("code/helpers/figure_style.R")
r <- read_table("reference_profile_by_age"); r <- r[r$sbp == 120 & r$nonhdl == 130, ]
r$x <- factor(ifelse(r$group == "All ages", sprintf("All ages\n(n = %s)", format(r$N, big.mark = ",", trim = TRUE)), sprintf("%s y\n(n = %s)", sub("-", " to ", r$group), r$N)))
r$x <- factor(r$x, levels = as.character(r$x[match(c("30-49", "50-59", "60-79", "All ages"), r$group)])); r$series <- "a"; r$star <- FALSE
r$lower[r$n == 0] <- NA; up <- r$upper; r$upper[r$n == 0] <- NA
A <- bars_ci(r, c(a = TF_NAVY), "Still in the band, %", width = 0.62) + theme(legend.position = "none") +
  geom_text(data = r[r$n == 0, ], aes(x, 2.2, label = "0"), vjust = 0, size = 8 / .pt, family = FONT, colour = INK) + labs(tag = "A")
l <- read_table("untreated_stage2_systolic_levels"); l <- l[l$measure == "Systolic BP 120 mmHg" & l$group == "All with untreated stage 2 BP", ]
s <- read_table("one_input_same_adults")[1:2, ]
X <- c(sprintf("All\n(n = %d)", l$N), sprintf("Non-HDL cholesterol\nabove 130 mg/dL\n(n = %d)", s$N[1]), sprintf("Current\nsmokers\n(n = %d)", s$N[2]))
S <- c("Systolic BP of 120 mmHg", "Non-HDL cholesterol of 130 mg/dL", "Not smoking")
b <- rbind(data.frame(x = X[1], series = S[1], percent = l$percent, lower = l$lower, upper = l$upper, star = !l$meets_nchs),
           data.frame(x = X[2:3], series = S[1], percent = s$first, lower = s$first_lower, upper = s$first_upper, star = !s$first_nchs),
           data.frame(x = X[2:3], series = S[2:3], percent = s$second, lower = s$second_lower, upper = s$second_upper, star = !s$second_nchs))
b$x <- factor(b$x, X); b$series <- factor(b$series, S)
b$pos <- c(1, 1.98, 2.98, 2.42, 3.42); b$lab <- paste0(sprintf("%.1f", b$percent), ifelse(b$star, "*", ""))
B <- ggplot(b, aes(pos, percent, fill = series)) + geom_col(width = 0.4) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.1, linewidth = 0.35, colour = INK) +
  geom_text(aes(y = upper + 2.2, label = lab), vjust = 0, size = 8 / .pt, family = FONT, colour = INK) +
  scale_fill_manual(values = setNames(c(TF_NAVY, WARM, TINT), S)) + scale_x_continuous(breaks = c(1, 2.2, 3.2), labels = X, limits = c(0.6, 3.75), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 109), breaks = seq(0, 100, 20), expand = c(0, 0)) + labs(x = NULL, y = "Fell below 3%, %", tag = "B") + theme_paper() +
  guides(fill = guide_legend(ncol = 1))
p <- (A + plot_spacer() + B + plot_layout(widths = c(1, 0.03, 1.12)))
export_figure(p, "Figure_2", FIG_W, 3.9); write.csv(rbind(cbind(panel = "A", r[c("x", "series", "percent", "lower", "upper", "star")]), cbind(panel = "B", b[c("x", "series", "percent", "lower", "upper", "star")])), "results/figures/Figure_2_values.csv", row.names = FALSE)
