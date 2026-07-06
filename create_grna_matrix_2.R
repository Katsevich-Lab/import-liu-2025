#!/usr/bin/env Rscript
# import-liu-2025 -- step 2: extract the CRISPR Guide Capture modality into a RAW guides x cells
# gRNA-count matrix per sample -- ALL cells, NO QC/species filter (that is a downstream project step;
# see sceptre3-project-v2 data-preprocessing/make_barnyard.R). Also writes cell_species.csv (annotation:
# frac_homo from the human/mouse GENE rows) so the downstream QC can apply the species-purity gate.
suppressMessages(library(Matrix))
base <- .get_config_path("LOCAL_LIU_2025_DATA_DIR")
raw  <- paste0(base, "raw/"); out <- paste0(base, "processed/")
samples <- c(barnyard_lrb100_0hr  = "GSE272457_293T_LRB100_NTlib1-NIH3T3_LRB100_NTlib2_0hr_mix",
             barnyard_lrb100_72hr = "GSE272457_293T_LRB100_NTlib1-NIH3T3_LRB100_NTlib2_72hr_mix",
             barnyard_mch2_0hr    = "GSE272457_293T_MCH2_NTlib1-NIH3T3_MCH2_NTlib2_0hr_mix",
             barnyard_mch2_72hr   = "GSE272457_293T_MCH2_NTlib1-NIH3T3_MCH2_NTlib2_72hr_mix")
for (key in names(samples)) {
  st <- samples[[key]]
  feat <- read.delim(gzfile(paste0(raw, st, "_features.tsv.gz")), header = FALSE)
  bc   <- readLines(gzfile(paste0(raw, st, "_barcodes.tsv.gz")))
  m    <- as(readMM(gzfile(paste0(raw, st, "_matrix.mtx.gz"))), "CsparseMatrix")
  is_guide <- feat$V3 == "CRISPR Guide Capture"
  hg <- feat$V3 == "Gene Expression" & grepl("^GRCh38_", feat$V1)
  mg <- feat$V3 == "Gene Expression" & grepl("^mm10_",   feat$V1)
  h  <- Matrix::colSums(m[hg, , drop = FALSE]); mo <- Matrix::colSums(m[mg, , drop = FALSE])
  fh <- h / (h + mo)
  grna <- as(m[is_guide, , drop = FALSE], "CsparseMatrix")           # ALL cells, no filter
  rownames(grna) <- feat$V1[is_guide]; colnames(grna) <- bc; storage.mode(grna@x) <- "double"
  od <- paste0(out, key, "/"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
  saveRDS(grna, paste0(od, "grna_matrix.rds"))
  write.csv(data.frame(barcode = bc, frac_homo = fh,
                       species = ifelse(fh > 0.9, "human", ifelse(fh < 0.1, "mouse", NA_character_))),
            paste0(od, "cell_species.csv"), row.names = FALSE)
  cat(sprintf("%s: %d guides x %d cells (raw, all cells)\n", key, nrow(grna), ncol(grna)))
}
