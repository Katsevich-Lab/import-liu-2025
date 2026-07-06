#!/usr/bin/env Rscript
# import-liu-2025 -- step 1: download raw data.
# Liu et al. 2025 (CLEANSER paper), species-mixing "barnyard" screens, GEO GSE272457. 4 mix samples,
# each a 10x feature-barcode mtx triplet (human + mouse genes + 200 NT gRNAs).
options(timeout = 2 * 60 * 60)
raw <- paste0(.get_config_path("LOCAL_LIU_2025_DATA_DIR"), "raw/")
dir.create(raw, recursive = TRUE, showWarnings = FALSE)
base <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272457/suppl/"
stubs <- c(
  "GSE272457_293T_LRB100_NTlib1-NIH3T3_LRB100_NTlib2_0hr_mix",
  "GSE272457_293T_LRB100_NTlib1-NIH3T3_LRB100_NTlib2_72hr_mix",
  "GSE272457_293T_MCH2_NTlib1-NIH3T3_MCH2_NTlib2_0hr_mix",
  "GSE272457_293T_MCH2_NTlib1-NIH3T3_MCH2_NTlib2_72hr_mix")
for (st in stubs) for (t in c("barcodes.tsv.gz","features.tsv.gz","matrix.mtx.gz")) {
  f <- paste0(st, "_", t)
  download.file(paste0(base, URLencode(f)), file.path(raw, f), mode = "wb")
}
cat("downloaded 4 mix samples ->", raw, "\n")
