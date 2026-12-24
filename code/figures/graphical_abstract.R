# Graphical abstract, 12.5 x 18.0 cm. Reads results/tables/{age_groups_thresholds_bp,one_input_same_adults,hypertension_care,
# untreated_stage2_systolic_levels,confirmation_2021_2023,not_told_below_both}.csv.
# Writes results/figures/Graphical_abstract.*
source("code/00_setup.R"); source("code/helpers/figure_style.R")
W <- 18 / 2.54; H <- 12.5 / 2.54; lab_age <- c("30-49" = "30 to 49", "50-59" = "50 to 59", "60-79" = "60 to 79")
a <- read_table("age_groups_thresholds_bp"); a <- a[a$measure == "untreated_stage2" & a$age_group %in% names(lab_age), ]
s <- read_table("one_input_same_adults"); s <- s[grepl("cholesterol above 130", s$comparison), ]
h <- read_table("hypertension_care"); h <- h[h$definition == "140/90 mmHg" & h$group %in% names(lab_age) & h$measure %in% c("Told of high BP", "Treated"), ]
u <- read_table("thresholds_next_steps"); u <- u$value[u$variable == "untreated2"]
q <- read_table("untreated_stage2_systolic_levels"); q <- q$percent[q$measure == "Systolic BP 120 mmHg" & q$group == "All with untreated stage 2 BP"]
n21 <- read_table("confirmation_2021_2023"); n21 <- n21$percent[n21$sample == "2021-2023, no cholesterol medicine (question)" & n21$measure == "Untreated stage 2 BP" & n21$group == "All ages"]
m15 <- read_table("not_told_below_both")$millions
stopifnot(round(n21, 1) == 13.3, round(m15, 2) == 1.51, nrow(a) == 3, nrow(s) == 1, nrow(h) == 6, round(u, 1) == 18.2, round(q, 1) == 77.8)
bars <- function(d, fills, ylab, ymax = 100, by = 25, legend = FALSE, w = 0.78) ggplot(d, aes(x, percent, fill = series, group = series)) +
  geom_col(position = position_dodge(width = 0.86), width = w) +
  geom_errorbar(aes(ymin = lower, ymax = upper), position = position_dodge(width = 0.86), width = 0.12, linewidth = 0.35, colour = INK) +
  geom_text(aes(y = upper + ymax * 0.025, label = sprintf("%.0f%%", percent)), position = position_dodge(width = 0.86), vjust = 0, size = 7.5 / .pt, family = FONT, colour = INK) +
  scale_fill_manual(values = fills, guide = if (legend) "legend" else "none") + scale_y_continuous(limits = c(0, ymax * 1.12), breaks = seq(0, ymax, by), expand = c(0, 0)) +
  labs(x = NULL, y = ylab) + theme_paper() + theme(axis.text = element_text(size = 8), axis.title = element_text(size = 8), legend.text = element_text(size = 8), plot.margin = margin(2, 6, 2, 4))
p1 <- bars(data.frame(x = factor(lab_age[a$age_group]), series = "u", a[c("percent", "lower", "upper")]), c(u = TF_NAVY), "Untreated stage 2 BP, %", 50, 10, w = 0.6) + labs(x = "Age, years")
d2 <- data.frame(x = factor(c("Systolic BP\n120 mmHg", "Cholesterol\n130 mg/dL"), c("Systolic BP\n120 mmHg", "Cholesterol\n130 mg/dL")), series = c("b", "c"),
                 percent = c(s$first, s$second), lower = c(s$first_lower, s$second_lower), upper = c(s$first_upper, s$second_upper))
p2 <- bars(d2, c(b = TF_NAVY, c = WARM), "Fell below 3%, %", w = 0.6)
p3 <- bars(data.frame(x = factor(lab_age[h$group]), series = factor(ifelse(h$measure == "Treated", "Treated", "Told"), c("Told", "Treated")), h[c("percent", "lower", "upper")]),
           c(Told = TINT, Treated = TF_NAVY), "Adults with hypertension, %", legend = TRUE) + labs(x = "Age, years")
tx <- function(l, x, y, size, face = "plain", col = INK, just = c(0, 1), lh = 1.08) grid.text(l, unit(x, "cm"), unit(y, "cm"), just = just, gp = gpar(fontfamily = FONT, fontsize = size, fontface = face, col = col, lineheight = lh))
draw <- function() {
  grid.newpage()
  tx("What places US adults at borderline PREVENT-ASCVD risk?", 0.5, 12.15, 13, "bold")
  tx("NHANES 2011 to March 2020: 1,383 adults aged 30 to 79 years, PREVENT-ASCVD 3% to <5%, no CVD, no statin (13.7 million US adults)", 0.5, 11.45, 7.8, col = GREY2)
  grid.lines(unit(c(0.5, 17.5), "cm"), unit(c(10.95, 10.95), "cm"), gp = gpar(col = INK, lwd = 0.8))
  X <- c(0.5, 6.35, 12.2); hd <- c("Nearly 1 in 5", "BP was often enough", "Told, often not treated")
  sb <- c("had untreated blood pressure (BP) of\n140/90 mmHg or higher: 18.2%, and\n13.3% in the 2021 to 2023 survey",
          "At 120 mmHg, 77.8% of these adults fell\nbelow 3%. Bars: the 202 who also had\nnon-HDL cholesterol above 130 mg/dL",
          "Before age 50 years, 3 in 4 adults\nwith hypertension had been told,\nbut only 2 in 5 were treated")
  P <- list(p1, p2, p3)
  for (k in 1:3) {
    tx(hd[k], X[k], 10.6, 12, "bold", TF_NAVY); tx(sb[k], X[k], 9.95, 8.3)
    pushViewport(viewport(unit(X[k] - 0.1, "cm"), unit(2.0, "cm"), unit(5.5, "cm"), unit(6.5, "cm"), just = c(0, 0))); print(P[[k]], newpage = FALSE); popViewport()
  }
  grid.rect(unit(0.5, "cm"), unit(0.35, "cm"), unit(17, "cm"), unit(1.35, "cm"), just = c(0, 0), gp = gpar(fill = "#F2F1EE", col = NA))
  tx("1.51 million adults had untreated high BP, had never been told and were below both PREVENT thresholds (CVD, HF).", 9, 1.33, 8.3, just = c(0.5, 0.5))
  tx("When BP is 140/90 mmHg or higher, confirm and treat it, whatever the predicted risk.", 9, 0.74, 9.6, "bold", just = c(0.5, 0.5))
}
export_figure(draw, "Graphical_abstract", W, H)
