# Joint distribution of PREVENT-CVD and PREVENT-HF risk in the primary sample (Figure 2).
# Writes: joint_risk_cells.csv, joint_risk_groups.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs()

## Weighted share of all adults in each PREVENT-CVD x PREVENT-HF cell. CVD bins have an edge
## at 7.5% and HF bins an edge at 5%; the top bins are open.
d <- pd$d$variables; w <- weights(pd$d)
xb <- cut(d$total_cvd10 * 100, c(3, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, Inf), right = FALSE, labels = FALSE)
yb <- cut(d$heart_failure10 * 100, c(0:7, Inf), right = FALSE, labels = FALSE)
stopifnot(!anyNA(xb), !anyNA(yb))
grid <- expand.grid(x = 1:7, y = 1:8)
grid$p <- mapply(function(x, y) 100 * sum(w[xb == x & yb == y]) / sum(w), grid$x, grid$y)
grid$n <- mapply(function(x, y) sum(xb == x & yb == y), grid$x, grid$y)
grid$cvd_bin <- c("3-<4.5", "4.5-<5.5", "5.5-<6.5", "6.5-<7.5", "7.5-<8.5", "8.5-<9.5", ">=9.5")[grid$x]
grid$hf_bin <- c("0-<1", "1-<2", "2-<3", "3-<4", "4-<5", "5-<6", "6-<7", ">=7")[grid$y]
save_table(grid, "joint_risk_cells")
cv <- d$total_cvd10 >= .075; hf <- d$heart_failure10 >= .05
grp <- list(`Below both` = !cv & !hf, `HF only` = !cv & hf, `CVD only` = cv & !hf, Both = cv & hf)
save_table(data.frame(group = names(grp), n = sapply(grp, sum), percent = sapply(grp, function(g) 100 * sum(w[g]) / sum(w))), "joint_risk_groups")

cat("Joint distribution written\n")
