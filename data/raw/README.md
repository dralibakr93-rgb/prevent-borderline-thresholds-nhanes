# Raw data

`data/raw/nhanes/` holds the 57 public NHANES SAS transport (`.xpt`) files used by the analysis, exactly as
downloaded from the National Center for Health Statistics: 14 components for each of the 2011-2012 (`_G`),
2013-2014 (`_H`) and 2015-2016 (`_I`) cycles and the 2017-March 2020 prepandemic release (`P_`), plus the
prescription drug dictionary (`RXQ_DRUG`).

`data/reference/raw_file_inventory.csv` lists each file with its source address, size, SHA-256 and MD5.
`code/01_download_nhanes.R` checks every file against its MD5 checksum and downloads any file that is missing.
The raw files are not tracked in Git.
