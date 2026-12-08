# Age- and sex-standardized prevalence of stage 2 BP by threshold status (Results text).
# Survey-weighted logistic predictive margins standardized to the primary sample; each of the
# 140 full-design jackknife replicates refits the model and repeats the standardization.
# Writes: standardized_bp_prevalence.csv

source("code/00_setup.R")
source("code/helpers/primary_sample.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
pd <- primary_designs(); D <- pd$D

rp <- subset(as.svrepdesign(D, type = "JKn", mse = TRUE), domain_primary)
standardize <- function(w, data, x) {
  keep <- data$domain_primary %in% TRUE & w > 0; data <- data[keep, ]; w <- w[keep]; data$w <- w / mean(w)
  f <- glm(reformulate(c("any_threshold", "std_age1", "std_age2", "std_age3", "female"), response = x), data = data,
           weights = w, family = quasibinomial())
  p <- sapply(c(FALSE, TRUE), function(g) { nd <- data; nd$any_threshold <- g; weighted.mean(predict(f, nd, type = "response"), w) })
  c(below = p[1], either = p[2], difference = p[2] - p[1])
}
std <- list()
for (x in c("stage2", "untreated2")) {
  res <- withReplicates(rp, function(w, data) standardize(w, data, x))
  b <- coef(res); se <- SE(res)
  ci <- cbind(b - qt(.975, degf(rp)) * se, b + qt(.975, degf(rp)) * se)
  std[[x]] <- data.frame(outcome = x, estimand = names(b), estimate = 100 * b, lower = 100 * ci[, 1], upper = 100 * ci[, 2],
                         replicates = ncol(rp$repweights), df = degf(rp))
}
save_table(do.call(rbind, std), "standardized_bp_prevalence")
cat("Standardized BP prevalence written\n")
