# Figure 2. Joint distribution of PREVENT-CVD and PREVENT-HF risk (primary sample, n=1,383).
# Reads results/tables/joint_risk_cells.csv and joint_risk_groups.csv.
# Writes results/figures/Figure_2.{png,tiff,pdf}.

source("code/00_setup.R")
source("code/helpers/figure_style.R")
grid_cells <- read_table("joint_risk_cells")
groups <- read_table("joint_risk_groups")
navy <- "#203D63"; line_col <- "#9B4A3C"
mx <- aggregate(p ~ x, grid_cells, sum); my <- aggregate(p ~ y, grid_cells, sum)
th <- theme_classic(base_size = 10, base_family = FONT) + theme(axis.ticks = element_blank(), plot.margin = margin(3, 3, 3, 3))
label_group <- function(g, label) { z <- groups[groups$group == g, ]; sprintf("%s\n%.1f%% (n=%s)", label, z$percent, format(z$n, big.mark = ",")) }

hm <- ggplot(subset(grid_cells, n > 0), aes(x, y, fill = p)) +
  geom_tile(color = "white", linewidth = .4) +
  geom_text(aes(label = ifelse(p >= 1, sprintf("%.1f", p), ""), color = p >= 7), size = 3.3) +
  scale_color_manual(values = c("FALSE" = "#252525", "TRUE" = "white"), guide = "none") +
  scale_fill_gradient(low = "#EDF2F7", high = navy, name = "Population share, %", limits = c(0, 18), breaks = c(0, 5, 10, 15)) +
  geom_vline(xintercept = 4.5, linetype = 2, color = line_col, linewidth = .6) +
  geom_hline(yintercept = 5.5, linetype = 2, color = line_col, linewidth = .6) +
  annotate("text", x = 4.56, y = 0.56, label = "CVD 7.5%", hjust = 0, vjust = 0, size = 3.2, fontface = "bold", color = line_col) +
  annotate("text", x = 0.56, y = 5.56, label = "HF 5%", hjust = 0, vjust = 0, size = 3.2, fontface = "bold", color = line_col) +
  scale_x_continuous(breaks = 1:7, labels = c("3\u2013<4.5", "4.5\u2013<5.5", "5.5\u2013<6.5", "6.5\u2013<7.5", "7.5\u2013<8.5", "8.5\u2013<9.5", "\u22659.5"),
                     limits = c(.5, 7.5), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:8, labels = c("0\u2013<1", "1\u2013<2", "2\u2013<3", "3\u2013<4", "4\u2013<5", "5\u2013<6", "6\u2013<7", "\u22657"),
                     limits = c(.5, 8.5), expand = c(0, 0)) +
  labs(x = "10-year PREVENT-CVD risk, %", y = "10-year PREVENT-HF risk, %") + th +
  theme(legend.position = "bottom", axis.text.x = element_text(size = 8)) +
  annotate("text", x = 1.05, y = 7.75, label = label_group("HF only", "HF only"), hjust = 0, size = 3.5, fontface = "bold", color = navy) +
  annotate("text", x = 1.05, y = 5.02, label = label_group("Below both", "Below both"), hjust = 0, size = 3.5, fontface = "bold", color = navy) +
  annotate("text", x = 7.25, y = 7.75, label = label_group("Both", "Both"), hjust = 1, size = 3.5, fontface = "bold", color = navy) +
  annotate("text", x = 7.25, y = 1.2, label = label_group("CVD only", "CVD only"), hjust = 1, size = 3.5, fontface = "bold", color = navy)
mt <- ggplot(mx, aes(x, p)) + geom_col(fill = navy, width = .88) + geom_text(aes(label = sprintf("%.1f", p)), vjust = -.5, size = 3.2) +
  scale_x_continuous(limits = c(.5, 7.5), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 42), expand = c(0, 0)) +
  geom_vline(xintercept = 4.5, linetype = 2, color = line_col) + labs(y = "Population\nshare, %", x = NULL) + th +
  theme(axis.text = element_blank(), axis.line = element_blank())
mr <- ggplot(my, aes(p, y)) + geom_col(fill = navy, width = .88, orientation = "y") + geom_text(aes(label = sprintf("%.1f", p)), hjust = -.2, size = 3.2) +
  scale_y_continuous(limits = c(.5, 8.5), expand = c(0, 0)) + scale_x_continuous(limits = c(0, 45), expand = c(0, 0)) +
  geom_hline(yintercept = 5.5, linetype = 2, color = line_col) + labs(x = "Share, %", y = NULL) + th +
  theme(axis.text = element_blank(), axis.line = element_blank())
ph <- (mt + plot_spacer() + hm + mr) + plot_layout(widths = c(5, 1.2), heights = c(1.3, 4.5))
export_figure(ph, "Figure_2", 9, 7.6)
cat("Figure 2 written\n")
