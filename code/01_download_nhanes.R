# Download the 81 public NHANES files used by the analysis (2011-2012, 2013-2014 and 2015-2016
# cycles, the 2017-March 2020 prepandemic files, the prescription drug dictionary and ten files of the
# August 2021-August 2023 release), as listed in
# data/reference/raw_file_inventory.csv. Files already present in data/raw/nhanes are skipped;
# every file is checked against the MD5 checksum in the inventory (the SHA-256 checksum is listed
# as well).

source("code/00_setup.R")

inventory <- read.csv(file.path(paths$reference, "raw_file_inventory.csv"))
options(timeout = 900)
for (i in seq_len(nrow(inventory))) {
  f <- inventory[i, ]
  dest <- file.path("data/raw", f$folder, f$file)
  if (!file.exists(dest)) {
    cat("Downloading", f$source_url, "\n")
    download.file(f$source_url, dest, mode = "wb", quiet = TRUE)
  }
}
checksum <- unname(tools::md5sum(file.path("data/raw", inventory$folder, inventory$file)))
bad <- inventory$file[is.na(checksum) | checksum != inventory$md5]
if (length(bad)) {
  warning("Checksum differs from the inventory (the CDC may have re-released the file): ",
          paste(bad, collapse = ", "))
}
cat("Raw files present:", sum(file.exists(file.path("data/raw", inventory$folder, inventory$file))),
    "of", nrow(inventory), "; checksum matches:", sum(checksum == inventory$md5, na.rm = TRUE), "\n")
