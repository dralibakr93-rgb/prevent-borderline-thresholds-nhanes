# Figure 3. Awareness, treatment and control among adults in the band with hypertension (140/90 mmHg), by age.
# Reads results/tables/hypertension_care.csv. Writes results/figures/Figure_3.*
source("code/00_setup.R"); source("code/helpers/figure_style.R")
h <- read_table("hypertension_care"); ag <- c("30-49", "50-59", "60-79")
M <- c("Told of high BP" = "Told of high BP", "Treated" = "Treated", "Treated with BP below 140/90 mmHg" = "Treated, with BP\nbelow 140/90 mmHg")
h <- h[h$definition == "140/90 mmHg" & h$measure %in% names(M) & h$group %in% ag, ]; stopifnot(nrow(h) == 9)
h$series <- sprintf("%s years (n = %s)", sub("-", " to ", h$group), h$N); h$series <- factor(h$series); h$star <- !h$meets_nchs; h$x <- factor(M[h$measure], M)
p <- bars_ci(h, setNames(c(TF_NAVY, TINT, WARM), levels(h$series)), "Adults with hypertension, %")
export_figure(p, "Figure_3", FIG_W, 3.5); write.csv(h[c("measure", "group", "n", "N", "percent", "lower", "upper", "star")], "results/figures/Figure_3_values.csv", row.names = FALSE)
