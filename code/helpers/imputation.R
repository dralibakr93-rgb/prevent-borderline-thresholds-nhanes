# Predictive mean matching with primary sampling units (nested in strata) absorbed as fixed
# effects, used as a custom mice method ("pmm_fe"). Sourced by the imputation scripts.

## Within-cluster least squares with a small ridge penalty.
fe_fit <- function(y, x, g, ridge = 1e-5) {
  g <- as.integer(factor(g)); ng <- tabulate(g); G <- length(ng)
  xb <- rowsum(x, g, reorder = TRUE) / ng; yb <- as.numeric(rowsum(y, g, reorder = TRUE) / ng)
  xc <- x - xb[g, , drop = FALSE]; yc <- y - yb[g]; S <- crossprod(xc); p <- ncol(x)
  R <- chol(S + diag(pmax(diag(S), 1e-8) * ridge, p)); V <- chol2inv(R)
  beta <- as.vector(V %*% crossprod(xc, yc)); alpha <- yb - as.vector(xb %*% beta)
  residual <- y - alpha[g] - as.vector(x %*% beta)
  list(beta = beta, alpha = alpha, R = R, V = V, xb = xb, yb = yb, n = ng, g = g, df = length(y) - G - p, rss = sum(residual^2))
}

## Imputation predictors: natural age spline, age and sex interactions with the risk inputs, and
## nonlinear systolic BP, BMI and creatinine terms; columns scaled to unit variance.
expand_predictors <- function(x) {
  a <- (x[, "age"] - 55) / 10; sx <- x[, "sex"] - 1
  nsage <- splines::ns(x[, "age"], knots = c(43, 59), Boundary.knots = c(30, 79)); colnames(nsage) <- paste0("age_s", 1:3)
  ans <- cbind(x[, setdiff(colnames(x), "age"), drop = FALSE], nsage)
  for (v in intersect(c("tc", "hdl", "sbp", "bmi", "log_scr", "diabetes", "smoking", "bp_tx", "statin"), colnames(x))) {
    ans <- cbind(ans, age_interaction = x[, v] * a, sex_interaction = x[, v] * sx)
  }
  if ("sbp" %in% colnames(x)) ans <- cbind(ans, sbp110 = pmax(x[, "sbp"] - 110, 0))
  if ("bmi" %in% colnames(x)) ans <- cbind(ans, bmi30 = pmax(x[, "bmi"] - 30, 0))
  if ("log_scr" %in% colnames(x)) ans <- cbind(ans, log_scr_squared = x[, "log_scr"]^2)
  sc <- apply(ans, 2, sd); stopifnot(all(sc > 0))
  sweep(ans, 2, sc, "/")
}

## mice method: draws slopes and cluster intercepts, then matches to 5 observed donors.
mice.impute.pmm_fe <- function(y, ry, x, wy = NULL, donors = 5, ...) {
  if (is.null(wy)) wy <- !ry
  group <- x[, "cluster_id"]; lev <- sort(unique(group[ry])); stopifnot(all(group[wy] %in% lev))
  x <- expand_predictors(x[, setdiff(colnames(x), "cluster_id"), drop = FALSE]); yn <- as.numeric(y)
  fit <- fe_fit(yn[ry], x[ry, , drop = FALSE], group[ry]); stopifnot(fit$df > 0)
  sigma <- sqrt(fit$rss / rchisq(1, fit$df)); bd <- fit$beta + sigma * backsolve(fit$R, rnorm(ncol(x)))
  ad <- fit$yb - as.vector(fit$xb %*% bd) + rnorm(length(fit$n), sd = sigma / sqrt(fit$n))
  go <- match(group[ry], lev); gm <- match(group[wy], lev)
  po <- as.vector(x[ry, , drop = FALSE] %*% fit$beta) + fit$alpha[go]
  pm <- as.vector(x[wy, , drop = FALSE] %*% bd) + ad[gm]
  y[ry][mice::matchindex(po, pm, donors)]
}

## Imputation data: PREVENT inputs, auxiliary variables and the design cluster.
imputation_data <- function(a, weight) {
  z <- a[c("age", "sex", "tc", "hdl", "sbp", "bmi", "diabetes", "smoking", "bp_tx", "statin", "hba1c", "dbp")]
  z$log_scr <- log(a$scr); z$log_uacr <- log(a$uacr); z$pir <- a$INDFMPIR
  z$education <- factor(ifelse(a$DMDEDUC2 %in% 1:5, a$DMDEDUC2, NA), levels = 1:5); z$race <- factor(a$RIDRETH1)
  z$log_weight <- log(a[[weight]]); z$cluster_id <- as.integer(interaction(a$SDMVSTRA, a$SDMVPSU, drop = TRUE))
  stopifnot(all(tapply(a$year, z$cluster_id, function(y) length(unique(y))) == 1))
  z
}
imputation_methods <- function(z) {
  meth <- setNames(rep("", ncol(z)), names(z)); meth[colSums(is.na(z)) > 0] <- "pmm_fe"
  pred <- matrix(1L, ncol(z), ncol(z), dimnames = list(names(z), names(z))); diag(pred) <- 0; pred[meth == "", ] <- 0
  list(method = meth, predictorMatrix = pred)
}

## Fills the PREVENT inputs of the primary-period frame K from completed dataset i (rows j are the
## clinical candidates in the imputation data) and recomputes eGFR and the three base risks.
## Candidates with an observed out-of-range input (orig_oor) stay excluded.
complete_primary <- function(K, imp, i, j, orig_oor) {
  zz <- mice::complete(imp, i); d <- K
  for (v in c("tc", "hdl", "sbp", "bmi", "diabetes", "smoking", "bp_tx", "statin", "hba1c", "dbp")) d[[v]][j] <- zz[[v]]
  d$scr[j] <- exp(zz$log_scr); d$uacr[j] <- exp(zz$log_uacr); d$egfr[j] <- egfr(d$scr[j], d$age[j], d$sex[j])
  pr <- predict_base(d); d$ascvd10 <- pr[, "ascvd"]; d$total_cvd10 <- pr[, "total_cvd"]; d$heart_failure10 <- pr[, "heart_failure"]
  d$score_ready <- d$clinical_candidate %in% TRUE & !is.na(d$ascvd10) & !orig_oor
  d
}
