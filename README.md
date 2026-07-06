# import-liu-2025

Import the **Liu et al. 2025** (CLEANSER paper) species-mixing "barnyard" CRISPR screens (GEO GSE272457)
and produce **raw** guides × cells gRNA-count matrices — one per mix sample, **all cells, no QC**.
Cell filtering (the species-purity gate) is a downstream step in the analysis project, not here.

- **Study:** Liu et al. 2025, "Characterization and bioinformatic filtering of ambient gRNAs in single-cell
  CRISPR screens using CLEANSER", *Cell Genomics* 5(2).
- **Accession:** [GSE272457](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE272457) — 4 mix samples
  (293T human + NIH3T3 mouse), each a 10x feature-barcode mtx triplet (human + mouse genes + 200 NT gRNAs).

## Pipeline
```sh
./run_all.sh   # download 4 mtx triplets -> raw/ ; extract guides (all cells) -> processed/<sample>/
```
Per sample `processed/<key>/`: `grna_matrix.rds` (200 gRNAs × all cells, **unfiltered**) and
`cell_species.csv` (per-cell `frac_homo` + species annotation, from the human/mouse GENE rows — provided so
downstream QC can apply the species-purity gate). Keys: `barnyard_{lrb100,mch2}_{0hr,72hr}`.

Paths via `~/.research_config` (`LOCAL_LIU_2025_DATA_DIR=$LOCAL_EXTERNAL_DATA_DIR"liu-2025/"`).

## Downstream QC (not here)
The sceptre3 benchmarking filters these to species-pure cells (`frac_homo > 0.9 | < 0.1`) via
`sceptre3-project-v2:benchmarking/guide-assignment/data-preprocessing/make_barnyard.R`, reproducing the
`input_data/barnyard_*/sceptre/grna_matrix.rds` matrices byte-identically.
