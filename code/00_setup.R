# Shared setup: packages, paths, thresholds, survey designs and helpers.
# Sourced by every script. Run all scripts from the repository root.

required_packages <- c("survey", "mice", "dplyr", "haven", "ggplot2", "patchwork", "ragg", "svglite", "rsvg", "qpdf")
missing_packages <- setdiff(required_packages, rownames(installed.packages()))
if (length(missing_packages)) stop("Missing R packages: ", paste(missing_packages, collapse = ", "))

suppressPackageStartupMessages({
  library(survey)
  library(splines)
  library(dplyr)
  library(haven)
})
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
options(survey.lonely.psu = "fail", survey.adjust.domain.lonely = FALSE, stringsAsFactors = FALSE,
        dplyr.summarise.inform = FALSE, width = 200)

paths <- list(
  raw_nhanes    = "data/raw/nhanes",
  reference     = "data/reference",
  derived       = "data/derived",
  analytic      = "data/analytic",
  dictionary    = "data/dictionary",
  tables        = "results/tables",
  figures       = "results/figures",
  verification  = "results/verification"
)
invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))

## Thresholds fixed before any analysis.
THR <- list(asc_lo = .03, asc_hi = .05, cvd = .075, hf = .05)

source("code/helpers/nhanes_inputs.R")
source("code/helpers/prevent_equations.R")
source("code/helpers/survey_helpers.R")

## Four joint threshold states.
state_of <- function(cvd, hf) {
  factor(ifelse(cvd < THR$cvd & hf < THR$hf, "S1", ifelse(cvd < THR$cvd, "S2", ifelse(hf < THR$hf, "S3", "S4"))),
         levels = c("S1", "S2", "S3", "S4"))
}

## Survey design of the primary frame (every positive-weight record; the sample is a domain).
primary_design <- function(K) svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = K)

## Analysis frames written by the code/03_* scripts.
read_frame <- function(name) readRDS(file.path(paths$analytic, paste0(name, ".rds")))
save_table <- function(x, name) write.csv(x, file.path(paths$tables, paste0(name, ".csv")), row.names = FALSE, na = "")
read_table <- function(name) read.csv(file.path(paths$tables, paste0(name, ".csv")), check.names = FALSE)
