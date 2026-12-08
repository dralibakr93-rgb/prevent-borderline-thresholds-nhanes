# Supplementary Figure S1. Selection of the primary sample (participant flow, NHANES 2011-March 2020).
# Reads results/tables/sample_flow.csv, exclusions.csv and population_totals.csv.
# Writes results/figures/Figure_S1.{png,tiff,pdf}.

source("code/00_setup.R")
source("code/helpers/figure_style.R")
fl <- read_table("sample_flow"); ex <- read_table("exclusions"); pt <- read_table("population_totals")
gv <- function(i) fl$n[fl$sample == "Primary 2011-March 2020" & fl$item == i]
ge <- function(i) ex$n[ex$item == i]
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
stopifnot(gv("Clinical candidates") == ge("clinical_candidates"), gv("Missing at least one input") == ge("missing_inputs"),
          gv("Input outside accepted range") == ge("outside_ranges_complete"), gv("Using statins") == ge("borderline_statin_users"))
millions <- pt$millions[pt$quantity == "Borderline, not using statins"]

main <- c(sprintf("NHANES 2011\u2013March 2020 participants\nn = %s", fmt_n(gv("Participants"))),
          sprintf("Examined participants\nn = %s", fmt_n(gv("Positive examination weight and valid design"))),
          sprintf("Aged 30\u201379 years\nn = %s", fmt_n(gv("Aged 30-79 years"))),
          sprintf("Clinical candidates\n(no reported CVD, not pregnant)\nn = %s", fmt_n(gv("Clinical candidates"))),
          sprintf("Complete PREVENT inputs within\naccepted ranges\nn = %s", fmt_n(gv("Score-ready"))),
          sprintf("Borderline PREVENT-ASCVD\n3%% to <5%%\nn = %s", fmt_n(gv("Borderline ASCVD 3% to <5%"))),
          sprintf("Primary sample: not using statins\nn = %s\n%.1f million US adults (weighted)", fmt_n(gv("Not using statins")), millions))
exc <- c(sprintf("Interviewed but not examined, n = %s", fmt_n(gv("No positive examination weight or valid design"))),
         sprintf("Younger than 30 or older than 79 years, n = %s", fmt_n(gv("Age outside 30-79 years"))),
         sprintf("Reported or unknown CVD, n = %s\nPregnant, n = %s", fmt_n(gv("Self-reported or unknown CVD")), fmt_n(gv("Pregnant"))),
         sprintf("Lacked \u22651 PREVENT input, n = %s\nComplete inputs outside accepted ranges, n = %s\n   including BMI \u226540 kg/m\u00b2, n = %s",
                 fmt_n(gv("Missing at least one input")), fmt_n(gv("Input outside accepted range")), fmt_n(ge("BMI_ge40_complete_candidates"))),
         sprintf("PREVENT-ASCVD <3%%, n = %s\nPREVENT-ASCVD \u22655%%, n = %s", fmt_n(gv("ASCVD <3%")), fmt_n(gv("ASCVD >=5%"))),
         sprintf("Using statins, n = %s", fmt_n(gv("Using statins"))))

nb <- length(main); ys <- 8 + 18 * rev(seq_len(nb) - 1); BW <- 38; BH <- 10; bx <- 4; cx <- bx + BW / 2; exx <- bx + BW + 3
top <- max(ys) + 14
mid <- (head(ys, -1) + tail(ys, -1)) / 2
p1 <- ggplot() + theme_void(base_family = FONT) +
  annotate("text", x = bx, y = top - 3, hjust = 0, family = FONT, size = 2.8, fontface = "bold", label = "Selection of the primary sample") +
  annotate("rect", xmin = bx, xmax = bx + BW, ymin = ys - BH / 2, ymax = ys + BH / 2, fill = c(rep("#F1F4F8", nb - 1), "#DCE5EF"),
           colour = c(rep("#5E7FA3", nb - 1), TF_NAVY), linewidth = c(rep(0.35, nb - 1), 0.7)) +
  annotate("text", x = cx, y = ys, family = FONT, size = 2.25, lineheight = 0.92, label = main, fontface = c(rep("plain", nb - 1), "bold")) +
  annotate("segment", x = cx, xend = cx, y = head(ys, -1) - BH / 2, yend = tail(ys, -1) + BH / 2,
           arrow = arrow(length = unit(3, "pt"), type = "closed"), linewidth = 0.35, colour = "#4D4D4D") +
  annotate("segment", x = cx, xend = exx, y = mid, yend = mid, linewidth = 0.3, colour = "#8A8A8A") +
  annotate("text", x = exx + 0.5, y = mid, hjust = 0, family = FONT, size = 2.05, colour = "#4D4D4D", lineheight = 0.92, label = exc) +
  scale_x_continuous(limits = c(0, 86), expand = c(0, 0)) + scale_y_continuous(limits = c(1, top), expand = c(0, 0)) + coord_fixed(clip = "off")
export_figure(p1, "Figure_S1", 6.0 * 86 / 100, 6.0 * (top - 1) / 100)
cat("Figure S1 written\n")
