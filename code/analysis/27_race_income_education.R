# Untreated stage 2 BP by race and ethnicity, family income and education, crude and standardized to
# the age distribution of the band (Supplementary Table S7).
# Writes: untreated_stage2_by_group.csv

source("code/00_setup.R"); source("code/helpers/primary_sample.R"); source("code/helpers/band_helpers.R")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = FALSE)
d <- subset(full_design(band_frame()), domain_primary); v <- d$variables
map <- function(x, key) { y <- unname(key[as.character(x)]); ifelse(is.na(y), "Missing", y) }
groups <- list(
  "Race and ethnicity" = map(v$RIDRETH3, c("3" = "Non-Hispanic White", "4" = "Non-Hispanic Black", "1" = "Mexican American", "2" = "Other Hispanic", "6" = "Non-Hispanic Asian", "7" = "Other or multiracial")),
  "Ratio of family income to poverty" = ifelse(is.na(v$INDFMPIR), "Missing", as.character(cut(v$INDFMPIR, c(-Inf, 1.3, 3.5, Inf), right = FALSE, labels = c("Below 1.3", "1.3 to <3.5", "3.5 or higher")))),
  "Education" = map(v$DMDEDUC2, c("1" = "Less than high school", "2" = "Less than high school", "3" = "High school or GED", "4" = "Some college", "5" = "College graduate")))
levels_of <- list(c("Non-Hispanic White", "Non-Hispanic Black", "Mexican American", "Other Hispanic", "Non-Hispanic Asian", "Other or multiracial"),
                  c("Below 1.3", "1.3 to <3.5", "3.5 or higher", "Missing"), c("Less than high school", "High school or GED", "Some college", "College graduate"))
d <- update(d, std = cut(age, c(29, 49, 64, 79), labels = c("30-49", "50-64", "65-79")), both = as.numeric(untreated2 == 1 & never_told == 1))
target <- coef(svymean(~std, d))
standardized <- function(Z) {
  ## directly standardized proportion: linear combination of the age-specific means, joint design-based covariance
  m <- svyby(~untreated2, ~std, Z, svymean, covmat = TRUE); s <- svycontrast(m, setNames(as.numeric(target), names(coef(m))))
  h <- qt(.975, degf(Z)) * SE(s); 100 * c(coef(s), coef(s) - h, coef(s) + h)
}
out <- do.call(rbind, lapply(seq_along(groups), function(i) { d$variables$g <- groups[[i]]
  do.call(rbind, lapply(levels_of[[i]], function(k) { Z <- subset(d, g == k); a <- share(Z, "untreated2", names(groups)[i], k); b <- share(Z, "both", names(groups)[i], k)
    s <- if (nrow(Z$variables) >= 30 && a$meets_nchs) standardized(Z) else rep(NA, 3)
    cbind(a[c("measure", "group", "N", "n", "percent", "lower", "upper", "meets_nchs")], std_percent = s[1], std_lower = s[2], std_upper = s[3],
          never_n = b$n, never_percent = b$percent, never_lower = b$lower, never_upper = b$upper, never_nchs = b$meets_nchs) })) }))
save_table(out, "untreated_stage2_by_group")
cat("Subgroups written\n")
