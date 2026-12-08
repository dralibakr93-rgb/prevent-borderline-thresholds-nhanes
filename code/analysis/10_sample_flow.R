# Participant flow of the primary sample, exclusions, survey-design summary and weighted
# population totals (Results, study population; Methods; Supplementary Figure S1).
# Writes: sample_flow.csv, exclusions.csv, survey_designs.csv, population_totals.csv

source("code/00_setup.R")
K <- read_frame("primary_2011_2020")
scored <- readRDS(file.path(paths$derived, "nhanes_scored.rds"))

## Flow from all participants to the primary sample. Each step is checked for additivity.
flow <- function(d, w, sample) {
  pw <- is.finite(w) & w > 0 & !is.na(d$SDMVSTRA) & !is.na(d$SDMVPSU)
  age <- pw & d$age >= 30 & d$age <= 79
  cvd <- age & !(d$cvd_negative %in% TRUE)                          # reported or unknown CVD
  preg <- age & (d$cvd_negative %in% TRUE) & (d$pregnant_known %in% TRUE)
  cand <- age & (d$cvd_negative %in% TRUE) & !(d$pregnant_known %in% TRUE)
  stopifnot(all(cand == (pw & d$clinical_candidate %in% TRUE)))
  miss <- cand & !(d$complete_inputs %in% TRUE); oor <- cand & (d$complete_inputs %in% TRUE) & !(d$score_ready %in% TRUE)
  sr <- cand & (d$score_ready %in% TRUE)
  lo <- sr & d$ascvd10 < THR$asc_lo; bl <- sr & d$ascvd10 >= THR$asc_lo & d$ascvd10 < THR$asc_hi; hi <- sr & d$ascvd10 >= THR$asc_hi
  stopifnot(!anyNA(d$statin[bl])); st <- bl & d$statin %in% 1; p2 <- bl & d$statin %in% 0
  data.frame(sample = sample,
             item = c("Participants", "Positive examination weight and valid design", "No positive examination weight or valid design",
                      "Aged 30-79 years", "Age outside 30-79 years", "Self-reported or unknown CVD", "Pregnant", "Clinical candidates",
                      "Missing at least one input", "Input outside accepted range", "Score-ready", "ASCVD <3%",
                      "Borderline ASCVD 3% to <5%", "ASCVD >=5%", "Using statins", "Not using statins"),
             n = c(nrow(d), sum(pw), sum(!pw), sum(age), sum(pw & !age), sum(cvd), sum(preg), sum(cand), sum(miss), sum(oor),
                   sum(sr), sum(lo), sum(bl), sum(hi), sum(st), sum(p2)))
}
a <- scored$cycles_2011_2016; b <- scored$prepandemic_2017_2020
P <- rbind(flow(a, a$WTMEC2YR * 2 / 9.2, "2011-2016"), flow(b, b$WTMECPRP * 3.2 / 9.2, "2017-March 2020"))
Pr <- aggregate(n ~ item, P, sum); Pr <- Pr[match(unique(P$item), Pr$item), ]; Pr$sample <- "Primary 2011-March 2020"
g <- function(D, i) D$n[D$item == i]
stopifnot(g(Pr, "Participants") == g(Pr, "Positive examination weight and valid design") + g(Pr, "No positive examination weight or valid design"),
          g(Pr, "Positive examination weight and valid design") == g(Pr, "Aged 30-79 years") + g(Pr, "Age outside 30-79 years"),
          g(Pr, "Aged 30-79 years") == g(Pr, "Clinical candidates") + g(Pr, "Self-reported or unknown CVD") + g(Pr, "Pregnant"),
          g(Pr, "Clinical candidates") == g(Pr, "Score-ready") + g(Pr, "Missing at least one input") + g(Pr, "Input outside accepted range"),
          g(Pr, "Score-ready") == g(Pr, "ASCVD <3%") + g(Pr, "Borderline ASCVD 3% to <5%") + g(Pr, "ASCVD >=5%"),
          g(Pr, "Borderline ASCVD 3% to <5%") == g(Pr, "Using statins") + g(Pr, "Not using statins"),
          g(Pr, "Not using statins") == sum(K$domain_primary))
save_table(Pr[c("sample", "item", "n")], "sample_flow")

## Exclusions in the primary period (Results, study population; Supplementary Figure S1).
save_table(data.frame(
  item = c("clinical_candidates", "missing_inputs", "outside_ranges_complete", "BMI_ge40_complete_candidates",
           "BMI_ge40_all_candidates", "borderline_statin_users", "missing_and_out_of_range_observed",
           "any_observed_out_of_range"),
  n = c(sum(K$clinical_candidate %in% TRUE), sum(K$clinical_candidate %in% TRUE & !K$complete_inputs),
        sum(K$clinical_candidate %in% TRUE & K$complete_inputs & !K$in_input_range),
        sum(K$clinical_candidate %in% TRUE & K$complete_inputs & K$bmi >= 40, na.rm = TRUE),
        sum(K$clinical_candidate %in% TRUE & K$bmi >= 40, na.rm = TRUE),
        sum(K$score_ready %in% TRUE & K$ascvd10 >= .03 & K$ascvd10 < .05 & K$statin == 1, na.rm = TRUE),
        sum(K$clinical_candidate %in% TRUE & !K$complete_inputs & !in_range_observed(K)),
        sum(K$clinical_candidate %in% TRUE & !in_range_observed(K)))), "exclusions")

## Survey design (Methods).
SK <- primary_design(K); Z <- subset(SK, P2)
save_table(data.frame(design = "NHANES 2011-March 2020 examination", records = nrow(SK$variables),
                      strata = length(unique(SK$strata[, 1])), PSUs = nrow(unique(SK$cluster)), design_df = degf(SK),
                      domain = "P2", domain_n = nrow(Z$variables), domain_df = degf(Z),
                      weighted_domain_total_millions = sum(weights(Z)) / 1e6,
                      records_2011_2016 = sum(K$year <= 2015), records_2017_2020 = sum(K$cycle == "2017_March2020")),
           "survey_designs")

## Weighted population totals, primary period (millions).
tot <- function(sel) sum(weights(SK)[sel]) / 1e6
v <- SK$variables
save_table(data.frame(period = "2011-March 2020",
                      quantity = c("Score-ready adults", "Borderline, all", "Borderline, not using statins", "Borderline, not using statins, no diabetes at 40-75"),
                      millions = c(tot(v$score_ready %in% TRUE), tot(v$P1), tot(v$P2), tot(v$P3))), "population_totals")
cat("Primary sample:", g(Pr, "Not using statins"), "\n")
