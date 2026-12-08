# Read the raw NHANES SAS transport files of the primary period (2011-2012, 2013-2014, 2015-2016
# and the 2017-March 2020 prepandemic release) and the prescription drug dictionary into one R list,
# data/derived/nhanes_raw.rds, without changing any value.

source("code/00_setup.R")

## Survey cycles: folder year, file suffix and whether the file is the 2017-March 2020
## prepandemic release (P_ prefix). The 2017-2018 cycle enters only through the prepandemic file.
cycles <- data.frame(cycle = c("2011", "2013", "2015", "2017_March2020"),
                     year = c(2011, 2013, 2015, 2017),
                     suffix = c("_G", "_H", "_I", ""),
                     special = c(FALSE, FALSE, FALSE, TRUE))
## Components read by the cohort derivation.
core_components <- c("DEMO", "BMX", "BPX", "BPQ", "SMQ", "DIQ", "MCQ", "RXQ_RX")
lab_components <- c("TCHOL", "HDL", "BIOPRO", "ALB_CR", "GHB", "TRIGLY")
component_files <- function(i) {
  cy <- cycles[i, ]
  if (cy$special) return(paste0("P_", c(sub("^BPX$", "BPXO", core_components), lab_components)))
  paste0(c(core_components, lab_components), cy$suffix)
}

read_xpt_file <- function(stem) {
  f <- file.path(paths$raw_nhanes, paste0(stem, ".xpt"))
  if (!file.exists(f)) stop("Missing raw file ", f, "; run code/01_download_nhanes.R")
  d <- as.data.frame(read_xpt(f))
  stopifnot("SEQN" %in% names(d) || stem == "RXQ_DRUG")
  d
}

raw <- list(cycles = cycles, components = list(), files = list())
for (i in seq_len(nrow(cycles))) {
  stems <- component_files(i)
  raw$components[[cycles$cycle[i]]] <- setNames(lapply(stems, read_xpt_file), stems)
}
## Prescription drug dictionary (Multum therapeutic classes).
raw$files <- list(RXQ_DRUG = read_xpt_file("RXQ_DRUG"))

saveRDS(raw, file.path(paths$derived, "nhanes_raw.rds"), compress = FALSE)
cat("Read", sum(lengths(raw$components)) + length(raw$files), "NHANES files\n")
