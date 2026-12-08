# Provenance of data/reference/preventr_*_coefficients.csv (not run by run_all.R).
# The three files are the internal coefficient tables base_10yr, base_30yr and uacr_10yr of the
# preventr R package, version 0.12.0 (CRAN archive). This script installs that version into a
# temporary library and checks that the stored files are identical; with write = TRUE it rewrites them.
# Usage, from the repository root:  Rscript code/helpers/export_preventr_coefficients.R

write <- FALSE
lib <- file.path(tempdir(), "preventr_lib"); dir.create(lib, showWarnings = FALSE)
src <- file.path(tempdir(), "preventr_0.12.0.tar.gz")
download.file("https://cran.r-project.org/src/contrib/Archive/preventr/preventr_0.12.0.tar.gz", src, mode = "wb", quiet = TRUE)
install.packages(src, lib = lib, repos = NULL, type = "source", quiet = TRUE)
ns <- asNamespace(loadNamespace("preventr", lib.loc = lib))
stopifnot(as.character(packageVersion("preventr", lib.loc = lib)) == "0.12.0")
for (k in c("base_10yr", "base_30yr", "uacr_10yr")) {
  f <- file.path("data/reference", paste0("preventr_", k, "_coefficients.csv"))
  x <- as.data.frame(get(k, ns))
  if (write) write.csv(x, f, row.names = FALSE)
  r <- read.csv(f); num <- names(r)[vapply(r, is.numeric, logical(1))]
  cat(k, ": maximum difference from the stored file", max(abs(as.matrix(x[, num]) - as.matrix(r[, num]))), "\n")
}
