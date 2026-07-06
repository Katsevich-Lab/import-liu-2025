#!/bin/bash
set -euo pipefail
Rscript download_raw_1.R
Rscript create_grna_matrix_2.R
