#!/usr/bin/env bash
## Runs fig3/fig3.R inside the R container (called by analysis/launcher.sh).
##   -> new folder <data_root>/analysis/fig3/<date>_<time>[_<note>]/ (fig3.pdf, fig3.png, fig3_inputs.tsv)
## Needs a tem run with the step 05 / 06 plot objects (<tem run>/objects/*.rds) and the TEM detail images.
## env:   FIG3_TEM_RUN, FIG3_IMAGE_DIR, FIG3_RUN_NOTE, TREC_DATA_ROOT, R_SIF, BINDS (see analysis/launcher.sh)
set -euo pipefail
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
R_SIF=${R_SIF:-/mnt/c/container/r_analysis.sif}
BINDS=${BINDS:-/mnt/c,/tmp}
echo "== fig3.R"
(cd "$script_dir" && apptainer exec -B "$BINDS" "$R_SIF" Rscript fig3.R)
