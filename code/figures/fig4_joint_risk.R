# Figure 4. Joint distribution of PREVENT-CVD and PREVENT-HF risk: (A) all adults in the band, (B) adults
# with untreated stage 2 BP. Reads joint_risk_cells.csv and joint_risk_groups.csv.
source("code/00_setup.R"); source("code/helpers/figure_style.R")
cells <- read_table("joint_risk_cells"); groups <- read_table("joint_risk_groups")
panel <- function(pop, tag, yaxis) {
  g <- groups[groups$population == pop, ]; z <- cells[cells$population == pop & cells$n > 0, ]
  lab <- function(k, t) sprintf("%s\n%.1f%% (n = %s)", t, g$percent[g$group == k], format(g$n[g$group == k], big.mark = ","))
  ggplot(z, aes(x, y, fill = p)) + geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = ifelse(p >= 1, sprintf("%.1f", p), ""), colour = p >= 9), size = 8 / .pt, family = FONT) +
    scale_colour_manual(values = c("FALSE" = INK, "TRUE" = "white"), guide = "none") +
    scale_fill_gradient(low = "#EEF1F5", high = TF_NAVY, limits = c(0, 25), breaks = seq(0, 25, 5), name = "Share of the group, %") +
    annotate("segment", x = 4.5, xend = 4.5, y = 0.5, yend = 8.5, linetype = "42", linewidth = 0.45, colour = INK) +
    annotate("segment", x = 0.5, xend = 7.5, y = 5.5, yend = 5.5, linetype = "42", linewidth = 0.45, colour = INK) +
    annotate("text", x = 0.62, y = 8.3, label = lab("HF only", "HF threshold only"), hjust = 0, vjust = 1, size = 8 / .pt, lineheight = 0.95, family = FONT, colour = INK) +
    annotate("text", x = 0.62, y = 5.38, label = sprintf("Below both\n%.1f%%\n(n = %s)", g$percent[g$group == "Below both"], format(g$n[g$group == "Below both"], big.mark = ",")), hjust = 0, vjust = 1, size = 8 / .pt, lineheight = 0.95, fontface = "bold", family = FONT, colour = INK) +
    annotate("text", x = 7.4, y = 8.3, label = lab("Both", "Both"), hjust = 1, vjust = 1, size = 8 / .pt, lineheight = 0.95, family = FONT, colour = INK) +
    annotate("text", x = 7.4, y = 0.62, label = lab("CVD only", "CVD threshold only"), hjust = 1, vjust = 0, size = 8 / .pt, lineheight = 0.95, family = FONT, colour = INK) +
    scale_x_continuous(breaks = seq(0.5, 6.5, 1), labels = c("3", "4.5", "5.5", "6.5", "7.5", "8.5", "9.5"), limits = c(0.5, 7.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0.5, 7.5, 1), labels = 0:7, limits = c(0.5, 8.5), expand = c(0, 0)) +
    labs(x = "10-year PREVENT-CVD risk, %", y = if (yaxis) "10-year PREVENT-HF risk, %" else NULL, tag = tag) + theme_paper() +
    theme(axis.ticks.x = element_line(linewidth = 0.35, colour = INK), legend.position = "bottom", legend.justification = "center", legend.title = element_text(size = 8.5, vjust = 0.85),
          legend.key.width = unit(26, "pt"), legend.key.height = unit(7, "pt"))
}
p <- panel("All adults in the band", "A", TRUE) + plot_spacer() + panel("Untreated stage 2 BP", "B", FALSE) + plot_layout(widths = c(1, 0.03, 1), guides = "collect") & theme(legend.position = "bottom")
export_figure(p, "Figure_4", FIG_W, 4.1)
