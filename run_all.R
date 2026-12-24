# Runs the complete analysis from the raw NHANES files to every table and figure.
# Usage, from the repository root:  Rscript run_all.R
# Stages: download raw files (skipped when present) -> read -> score and derive the primary frame ->
# analytic extract -> analyses -> figures -> verification. The multiple-imputation script reuses its
# completed imputations from data/derived when present; delete that file to rerun the imputations.

invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # figure labels use UTF-8 symbols
run <- function(path) {
  cat("\n>>", path, "\n")
  started <- Sys.time()
  sys.source(path, envir = new.env(parent = globalenv()))
  cat(sprintf("   done in %.0f s\n", as.numeric(difftime(Sys.time(), started, units = "secs"))))
}
started_all <- Sys.time()
run("code/01_download_nhanes.R")
run("code/02_read_nhanes.R")
run("code/03_derive_nhanes.R")
run("code/03_derive_samples.R")
run("code/04_export_primary_sample.R")
run("code/05_derive_2021_2023.R")
for (f in sort(list.files("code/analysis", pattern = "[.]R$", full.names = TRUE))) run(f)
for (f in sort(list.files("code/figures", pattern = "[.]R$", full.names = TRUE))) run(f)
run("code/99_verify_outputs.R")

dir.create("environment", showWarnings = FALSE)
## Session record without machine-specific library paths or time zone.
si <- capture.output(sessionInfo())
writeLines(si[!grepl("^(BLAS|LAPACK):|^time zone|^tzcode", si)], "environment/sessionInfo.txt")
cat(sprintf("\nAll stages complete in %.1f minutes.\n", as.numeric(difftime(Sys.time(), started_all, units = "mins"))))
