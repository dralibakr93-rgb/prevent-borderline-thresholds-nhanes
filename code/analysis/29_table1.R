# Table 1: characteristics of the band, of adults with untreated stage 2 BP and of the rest of the band,
# with the absolute standardized difference between the last two groups.
# Writes: table1_untreated_stage2.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
d <- subset(full_design(band_frame()), domain_primary)
d <- update(d, age3049 = age_group == "30-49", age5059 = age_group == "50-59", age6079 = age_group == "60-79", cvd75 = total_cvd10 >= .075, hf5 = heart_failure10 >= .05, either = any_threshold)
spec <- rbind(
  c("age", "Age, y, mean (SD)", "mean"), c("age3049", "Age 30 to 49 years, %", "prop"), c("age5059", "Age 50 to 59 years, %", "prop"), c("age6079", "Age 60 to 79 years, %", "prop"), c("women", "Women, %", "prop"),
  c("nhwhite", "Non-Hispanic White, %", "prop"), c("nhblack", "Non-Hispanic Black, %", "prop"), c("hispanic", "Hispanic, %", "prop"), c("other_race", "Other race or ethnicity, %", "prop"),
  c("sbp", "Systolic BP, mmHg, mean (SD)", "mean"), c("dbp", "Diastolic BP, mmHg, mean (SD)", "mean"), c("told", "Ever told of high BP, %", "prop"), c("bp_tx", "Reported BP treatment, %", "prop"),
  c("nonhdl", "Non-HDL cholesterol, mg/dL, mean (SD)", "mean"), c("hdl", "HDL cholesterol, mg/dL, mean (SD)", "mean"), c("smoking", "Current smoking, %", "prop"), c("diabetes", "Reported diabetes, %", "prop"),
  c("bmi", "BMI, kg/m2, mean (SD)", "mean"), c("egfr", "eGFR, mL/min/1.73 m2, mean (SD)", "mean"), c("albuminuria", "UACR 30 mg/g or higher, %", "prop"),
  c("asc_pct", "PREVENT-ASCVD, %, median (IQR)", "quant"), c("cvd_pct", "PREVENT-CVD, %, median (IQR)", "quant"), c("hf_pct", "PREVENT-HF, %, median (IQR)", "quant"),
  c("cvd75", "PREVENT-CVD 7.5% or higher, %", "prop"), c("hf5", "PREVENT-HF 5% or higher, %", "prop"), c("either", "Met either threshold, %", "prop"))
G <- list(all = d, untreated2 = subset(d, untreated2 == 1), rest = subset(d, untreated2 == 0)); stopifnot(nrow(G[[2]]$variables) == 255, nrow(G[[3]]$variables) == 1128)
cell <- function(Z, x, type) { Z$variables$val <- as.numeric(Z$variables[[x]]); Z <- Z[which(!is.na(Z$variables$val)), ]; m <- coef(svymean(~val, Z))[[1]]; s2 <- coef(svyvar(~val, Z))[[1]]
  if (type == "prop") { r <- kg_var(Z, "val"); return(list(sprintf("%.1f%s", r$value, ifelse(r$unreliable && !r$n %in% c(0, r$N), "*", "")), m, m * (1 - m), nrow(Z$variables))) }
  if (type == "mean") return(list(sprintf("%.1f (%.1f)", m, sqrt(s2)), m, s2, nrow(Z$variables)))
  q <- coef(svyquantile(~val, Z, c(.25, .5, .75), ci = FALSE)); list(sprintf("%.2f (%.2f to %.2f)", q[2], q[1], q[3]), m, s2, nrow(Z$variables)) }
t1 <- do.call(rbind, lapply(seq_len(nrow(spec)), function(i) { c3 <- lapply(G, cell, x = spec[i, 1], type = spec[i, 3])
  data.frame(variable = spec[i, 1], label = spec[i, 2], all = c3$all[[1]], untreated2 = c3$untreated2[[1]], rest = c3$rest[[1]],
             std_difference = sprintf("%.2f", abs(c3$untreated2[[2]] - c3$rest[[2]]) / sqrt((c3$untreated2[[3]] + c3$rest[[3]]) / 2)), measured_n = c3$all[[4]]) }))
top <- data.frame(variable = c("n", "share"), label = c("Participants, n", "Population share, %"), all = c("1,383", "100.0"), untreated2 = c("255", sprintf("%.1f", 100 * sum(weights(G[[2]])) / sum(weights(d)))),
                  rest = c("1,128", sprintf("%.1f", 100 * sum(weights(G[[3]])) / sum(weights(d)))), std_difference = "", measured_n = 1383)
save_table(rbind(top, t1), "table1_untreated_stage2")
cat("Table 1 written\n")
