# Joint distribution of PREVENT-CVD and PREVENT-HF risk in the band and in adults with untreated
# stage 2 BP (Figure 4).
# Writes: joint_risk_cells.csv, joint_risk_groups.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs()

## Weighted share of all adults in each PREVENT-CVD x PREVENT-HF cell. CVD bins have an edge
## at 7.5% and HF bins an edge at 5%; the top bins are open.
joint <- function(Z, pop) {
  d <- Z$variables; w <- weights(Z)
  xb <- cut(d$total_cvd10 * 100, c(3, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, Inf), right = FALSE, labels = FALSE)
  yb <- cut(d$heart_failure10 * 100, c(0:7, Inf), right = FALSE, labels = FALSE)
  stopifnot(!anyNA(xb), !anyNA(yb))
  grid <- expand.grid(x = 1:7, y = 1:8)
  grid$p <- mapply(function(x, y) 100 * sum(w[xb == x & yb == y]) / sum(w), grid$x, grid$y)
  grid$n <- mapply(function(x, y) sum(xb == x & yb == y), grid$x, grid$y)
  cv <- d$total_cvd10 >= .075; hf <- d$heart_failure10 >= .05
  grp <- list(`Below both` = !cv & !hf, `HF only` = !cv & hf, `CVD only` = cv & !hf, Both = cv & hf)
  list(cells = cbind(population = pop, grid), groups = data.frame(population = pop, group = names(grp), n = sapply(grp, sum), percent = sapply(grp, function(g) 100 * sum(w[g]) / sum(w)),
    predicted_cvd_events_percent = sapply(grp, function(g) 100 * sum(w[g] * d$total_cvd10[g]) / sum(w * d$total_cvd10))))
}
J <- list(joint(pd$d, "All adults in the band"), joint(subset(pd$d, untreated2 == 1), "Untreated stage 2 BP"))
save_table(do.call(rbind, lapply(J, `[[`, "cells")), "joint_risk_cells")
save_table(do.call(rbind, lapply(J, `[[`, "groups")), "joint_risk_groups")
cat("Joint distribution written\n")
