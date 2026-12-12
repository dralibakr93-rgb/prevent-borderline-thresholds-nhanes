# New analyses (12 Dec 2026): 30-year PREVENT risk, awareness-treatment cascade, statin step after SBP 120.
source("code/00_setup.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
out_dir <- "results/thirty_year_care"
P <- readRDS("data/derived/primary_extended.rds")
## 30-year risks (base equations, ages 30-59 only; NA outside range)
r30 <- predict_base(P, "30yr")
P$cvd30 <- r30[, "total_cvd"]; P$asc30 <- r30[, "ascvd"]; P$hf30 <- r30[, "heart_failure"]
P$asc30_ge10 <- as.numeric(P$asc30 >= .10)
## SBP 120 step (reported treatment unchanged)
v <- P; v$sbp <- pmin(v$sbp, 120); P$asc_sbp120 <- predict_base(v, "10yr")[, "ascvd"]
P$stays <- as.numeric(P$asc_sbp120 >= .03)
## hypertension cascade (140/90): hypertension = measured stage 2 or reported treatment
P$htn <- as.numeric(P$stage2 == 1 | P$bp_tx == 1)
P$controlled <- as.numeric(P$bp_tx == 1 & P$sbp < 140 & P$dbp < 90)
P$controlled_130 <- as.numeric(P$bp_tx == 1 & P$sbp < 130 & P$dbp < 80)
P$aware_untx <- as.numeric(P$told == 1)
D <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = P[P$analysis_weight > 0, ])
d <- subset(D, domain_primary)
stopifnot(nrow(d$variables) == 1383)
saveRDS(P, "data/derived/primary_extended_scored.rds")

prop <- function(dd, var, label, group = "", sub = "") {
  dd <- subset(dd, !is.na(get(var)))
  dd$variables$z <- as.numeric(dd$variables[[var]]); r <- kg(dd, label)
  data.frame(analysis = sub, group = group, measure = label, n = r$n, N = r$N, percent = round(r$percent, 1),
             lower = round(r$lower, 1), upper = round(r$upper, 1), millions = round(sum(weights(dd)[dd$variables$z == 1]) / 1e6, 2),
             NCHS = sub(":.*", "", r$NCHS_status), NCHS_detail = r$NCHS_status)
}
qrow <- function(dd, var, label, group = "", sub = "") {
  dd <- subset(dd, !is.na(get(var)))
  q <- svyquantile(reformulate(var), dd, c(.25, .5, .75), ci = TRUE, se = TRUE)
  qq <- coef(q); ci <- confint(q)
  data.frame(analysis = sub, group = group, measure = label, N = nrow(dd$variables),
             median = round(100 * qq[2], 1), median_lo = round(100 * ci[2, 1], 1), median_hi = round(100 * ci[2, 2], 1),
             p25 = round(100 * qq[1], 1), p75 = round(100 * qq[3], 1))
}
by_groups <- function(fun, dd, var, label, groups, sub) do.call(rbind, lapply(names(groups), function(g) fun(groups[[g]], var, label, g, sub)))

## ===== 1. 30-year risk, ages 30-59 =====
y <- subset(d, age <= 59)
G30 <- list("All 30-59" = y, "30-49" = subset(y, age_group == "30-49"), "50-59" = subset(y, age_group == "50-59"),
            "Untreated stage 2, 30-59" = subset(y, untreated2 == 1), "No untreated stage 2, 30-59" = subset(y, untreated2 == 0),
            "Untreated stage 2, 30-49" = subset(y, untreated2 == 1 & age_group == "30-49"),
            "No untreated stage 2, 30-49" = subset(y, untreated2 == 0 & age_group == "30-49"),
            "Untreated stage 2, 50-59" = subset(y, untreated2 == 1 & age_group == "50-59"),
            "No untreated stage 2, 50-59" = subset(y, untreated2 == 0 & age_group == "50-59"))
q30 <- rbind(by_groups(qrow, y, "asc30", "30-year ASCVD", G30, "30yr"),
             by_groups(qrow, y, "cvd30", "30-year total CVD", G30, "30yr"),
             by_groups(qrow, y, "hf30", "30-year HF", G30, "30yr"))
p30 <- by_groups(prop, y, "asc30_ge10", "30-year ASCVD >=10% (2026 dyslipidemia guideline cut point)", G30, "30yr")
## 30-year ASCVD after SBP 120 among untreated stage 2 aged 30-59
v <- y$variables; v$sbp <- pmin(v$sbp, 120); y <- update(y, asc30_sbp120 = predict_base(v, "30yr")[, "ascvd"])
y <- update(y, asc30_sbp120_ge10 = as.numeric(asc30_sbp120 >= .10))
p30b <- prop(subset(y, untreated2 == 1), "asc30_sbp120_ge10", "30-year ASCVD >=10% with SBP set to 120", "Untreated stage 2, 30-59", "30yr")
q30b <- qrow(subset(y, untreated2 == 1), "asc30_sbp120", "30-year ASCVD with SBP set to 120", "Untreated stage 2, 30-59", "30yr")
write.csv(rbind(q30, q30b), file.path(out_dir, "01_30yr_risk_medians.csv"), row.names = FALSE)
write.csv(rbind(p30, p30b), file.path(out_dir, "01_30yr_ascvd_ge10.csv"), row.names = FALSE)

## ===== 2. Cascade =====
h <- subset(d, htn == 1)
GA <- list("All ages" = h, "30-49" = subset(h, age_group == "30-49"), "50-59" = subset(h, age_group == "50-59"), "60-79" = subset(h, age_group == "60-79"))
cas <- rbind(by_groups(prop, h, "told", "Told of high BP (aware)", GA, "cascade_htn"),
             by_groups(prop, h, "bp_tx", "Treated", GA, "cascade_htn"),
             by_groups(prop, h, "controlled", "Controlled <140/90 on treatment", GA, "cascade_htn"))
U <- subset(d, untreated2 == 1)
GU <- list("All ages" = U, "30-49" = subset(U, age_group == "30-49"), "50-59" = subset(U, age_group == "50-59"), "60-79" = subset(U, age_group == "60-79"))
un <- rbind(by_groups(prop, U, "told", "Aware (told) but untreated", GU, "untreated_stage2"),
            by_groups(prop, U, "told_rx", "Told to take BP medicine, not taking", GU, "untreated_stage2"),
            by_groups(prop, U, "insured", "Health insurance", GU, "untreated_stage2"),
            by_groups(prop, U, "usual_place", "Routine place for care", GU, "untreated_stage2"),
            by_groups(prop, U, "visit_12m", "Healthcare visit in past 12 months", GU, "untreated_stage2"))
## access by awareness among untreated stage 2
GW <- list("Aware, untreated" = subset(U, told == 1), "Never told" = subset(U, told == 0))
acc <- rbind(by_groups(prop, U, "insured", "Health insurance", GW, "access_by_awareness"),
             by_groups(prop, U, "usual_place", "Routine place for care", GW, "access_by_awareness"),
             by_groups(prop, U, "visit_12m", "Healthcare visit in past 12 months", GW, "access_by_awareness"))
## same access measures in the rest of the band, for context
GR <- list("Band, no untreated stage 2" = subset(d, untreated2 == 0))
acc2 <- rbind(by_groups(prop, d, "insured", "Health insurance", GR, "access_context"),
              by_groups(prop, d, "usual_place", "Routine place for care", GR, "access_context"),
              by_groups(prop, d, "visit_12m", "Healthcare visit in past 12 months", GR, "access_context"))
## young aware untreated: visit and insurance
GY <- list("30-49, aware untreated" = subset(U, told == 1 & age_group == "30-49"), "30-49, never told" = subset(U, told == 0 & age_group == "30-49"))
acc3 <- rbind(by_groups(prop, U, "visit_12m", "Healthcare visit in past 12 months", GY, "access_young"),
              by_groups(prop, U, "insured", "Health insurance", GY, "access_young"))
write.csv(rbind(cas, un, acc, acc2, acc3), file.path(out_dir, "02_cascade_access.csv"), row.names = FALSE)

## ===== 3. Statin step =====
GS <- list("All ages" = d, "30-49" = subset(d, age_group == "30-49"), "50-59" = subset(d, age_group == "50-59"), "60-79" = subset(d, age_group == "60-79"),
           "Untreated stage 2" = subset(d, untreated2 == 1))
st <- by_groups(prop, d, "stays", "Still borderline with SBP 120 (treatment unchanged)", GS, "statin_step")
## composition of stayers by age
S <- subset(d, stays == 1); L <- subset(d, stays == 0)
S <- update(S, age60 = as.numeric(age >= 60), age3049 = as.numeric(age < 50))
comp <- rbind(prop(S, "age60", "Aged 60-79", "Stayers", "statin_step_composition"), prop(S, "age3049", "Aged 30-49", "Stayers", "statin_step_composition"))
enh <- c(uacr_ge30 = "Albuminuria (UACR >=30 mg/g)", egfr_lt60 = "eGFR <60", nonhdl_ge190 = "Non-HDL cholesterol >=190 mg/dL",
         fam_hx = "Family history of premature MI or angina (<50 y)", waist_high = "High waist circumference",
         low_hdl = "Low HDL cholesterol", hba1c_pre = "HbA1c 5.7-6.4% without diabetes", hscrp_ge2 = "hsCRP >=2 mg/L (2015-March 2020)")
d <- update(d, uacr_ge30 = as.numeric(uacr >= 30), egfr_lt60 = as.numeric(egfr < 60))
d <- update(d, any_enh4 = ifelse(is.na(uacr_ge30) | is.na(fam_hx), NA, as.numeric(uacr_ge30 == 1 | egfr_lt60 == 1 | nonhdl_ge190 == 1 | fam_hx == 1)))
enh <- c(enh, any_enh4 = "Any of albuminuria, eGFR <60, non-HDL >=190, family history")
GE <- list("Stay borderline" = subset(d, stays == 1), "Leave band" = subset(d, stays == 0),
           "Stay, 30-59" = subset(d, stays == 1 & age < 60), "Stay, 60-79" = subset(d, stays == 1 & age >= 60))
en <- do.call(rbind, lapply(names(enh), function(x) by_groups(prop, d, x, enh[[x]], GE, "enhancers")))
write.csv(rbind(st, comp, en), file.path(out_dir, "03_statin_step.csv"), row.names = FALSE)
## metabolic syndrome in fasting subsample (fasting weights), stayers vs leavers
P2 <- P; P2$fw <- P2$fast_weight
F <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~fw, nest = TRUE, data = P2[!is.na(P2$fw) & P2$fw > 0, ])
F <- update(F, tg150 = as.numeric(tg >= 150), glu100 = as.numeric(LBXGLU >= 100 | diabetes == 1),
            bp130 = as.numeric(sbp >= 130 | dbp >= 85 | bp_tx == 1))
F <- update(F, mets = ifelse(is.na(waist_high) | is.na(tg150) | is.na(glu100), NA, as.numeric(waist_high + tg150 + glu100 + bp130 + low_hdl >= 3)),
            tg175 = as.numeric(tg >= 175))
f <- subset(F, domain_primary)
GF <- list("Stay borderline" = subset(f, stays == 1), "Leave band" = subset(f, stays == 0))
mf <- rbind(by_groups(prop, f, "mets", "Metabolic syndrome (>=3 of 5; fasting subsample)", GF, "enhancers_fasting"),
            by_groups(prop, f, "tg175", "Fasting triglycerides >=175 mg/dL", GF, "enhancers_fasting"))
write.csv(mf, file.path(out_dir, "03_statin_step_fasting.csv"), row.names = FALSE)
print(rbind(p30, p30b)[, c(2, 3, 4, 5, 6, 7, 8, 10)], right = FALSE)
print(q30[q30$measure == "30-year ASCVD", ], right = FALSE); print(q30b)
print(rbind(cas, un, acc, acc2, acc3)[, c(2, 3, 4, 5, 6, 7, 8, 10)], right = FALSE)
print(rbind(st, comp, en, mf)[, c(2, 3, 4, 5, 6, 7, 8, 10)], right = FALSE)
