# Among band adults aged 30-59 who fall below 3% when SBP is set to 120: share whose 30-year ASCVD stays >=10%
source("code/00_setup.R"); options(survey.lonely.psu = "adjust")
P <- readRDS("data/derived/primary_extended_scored.rds")
v <- P; v$sbp <- pmin(v$sbp, 120)
P$asc30_sbp120 <- predict_base(v, "30yr")[, "ascvd"]
P$asc30_120_ge10 <- as.numeric(P$asc30_sbp120 >= .10)
D <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = P[P$analysis_weight > 0, ])
d <- subset(D, domain_primary & age <= 59 & stays == 0)
f <- function(dd, lab) { dd$variables$z <- dd$variables$asc30_120_ge10; r <- kg(dd, lab)
  data.frame(group = lab, n = r$n, N = r$N, percent = round(r$percent, 1), lower = round(r$lower, 1), upper = round(r$upper, 1), NCHS = r$NCHS_status) }
out <- rbind(f(d, "Leave band at SBP 120, aged 30-59"),
             f(subset(d, age_group == "30-49"), "Leave band at SBP 120, aged 30-49"),
             f(subset(d, age_group == "50-59"), "Leave band at SBP 120, aged 50-59"),
             f(subset(d, untreated2 == 1), "Untreated stage 2 who leave band at SBP 120, aged 30-59"))
write.csv(out, "results/thirty_year_care/04_leavers_30yr_ge10.csv", row.names = FALSE); print(out)
