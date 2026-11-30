#!/bin/bash
# Step 14d - turn the CoverM per-sample tables from 14_gvmag_abundance.slurm into the
# tidy abundance tables, the vOTU summary tables and every figure that depends on them.
#
# WHY THIS IS A FILE AND NOT AN INLINE `sbatch --wrap` STRING (created 2026-11-30, prompt 81)
# ------------------------------------------------------------------------------------------
# These commands used to live as one long quoted string inside run_pipeline.sh and inside
# ad-hoc `sbatch --wrap` submissions. The `eval "$(conda shell.bash hook)"` line has to
# survive two levels of shell quoting there, and on 2026-11-30 it did not: job 84043 died
# in one second with `export: '#': not a valid identifier`, because the conda hook had been
# mangled into arguments to `export`. A file has no such quoting problem, can be checked
# with `bash -n`, and can be run by hand exactly as the pipeline runs it.
#
# WHAT IT PRODUCES
#   output/abundance/gvmag_abundance_long.tsv    one row per GVMAG per sample, every metric
#   output/abundance/gvmag_abundance.csv         the same, trimmed to the figure columns
#   output/abundance/gvmag_abundance_matrix.tsv  genome x sample relative abundance
#   output/abundance/votu_rollup.tsv             per vOTU per sample, members summed
#   output/votu_sample_table.csv / _matrix.csv   which vOTU appeared in which sample
#   output/votu_sample_matrix.{pdf,png}          the matrix figure
#   output/abundance/incubation_votu_abundance.csv  exactly what the Fig. 4 figure draws
#   output/abundance/incubation_votu_timeseries.{pdf,png}
#   output/abundance/votu_vs_karenia_cells.{pdf,png}  (skipped while the cell-count
#                                                      template is blank)
#   output/key_figures/{votu_abundance,cell_counts,votu_cells}.png, output/my_plots.html
#                                                from knitting scripts/my_plots.Rmd
#
# Run it on a compute node (it is light - 2 cores, 8 GB, a few minutes - but it runs R and
# conda solves, which do not belong on dev; AGENTS.md section 1):
#   ( module purge; module load slurm/astral; sbatch -p batch --exclude=as01 -c 2 --mem=8G \
#       -t 1:00:00 -o <repo>/logs/14d_abundance_tables_figures_%j.out \
#       -e <repo>/logs/14d_abundance_tables_figures_%j.err \
#       --wrap "bash <repo>/scripts/14d_abundance_tables_figures.sh" )
#
# Needs: 14_gvmag_abundance.slurm finished for all 11 environmental samples.

set -euo pipefail

REPO="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"

DATA="$HOME/scr10/data/kbrevis"
COVERM_DIR="$DATA/abundance/per_gvmag"
MANIFEST="$DATA/abundance/gvmag_reference_manifest.tsv"
MIN_BREADTH="${ABUNDANCE_MIN_BREADTH:-0.75}"
# The 9 CH1/CH2 incubation runs; must match INCUBATION_SAMPLES in pipeline.conf.
INCUBATION="SRR28004137,SRR28004138,SRR28004139,SRR28004140,SRR28004141,SRR28004142,SRR28004143,SRR28004144,SRR28004154"

[[ -d "$COVERM_DIR/paper" ]] || {
    echo "No CoverM output in $COVERM_DIR/paper - run 14_gvmag_abundance.slurm first." >&2
    exit 1; }
[[ -s "$MANIFEST" ]] || {
    echo "No reference manifest ($MANIFEST) - run 14_gvmag_reference.sh first." >&2
    exit 1; }

mkdir -p output/abundance output/key_figures

# ---- 1. tidy tables from the CoverM output -------------------------------------------
echo "[14d] merging CoverM tables"
python3 -I scripts/merge_gvmag_abundance.py \
    --coverm-dir "$COVERM_DIR" \
    --manifest   "$MANIFEST" \
    --sra-table  metadata/SraRunTable.csv \
    --min-covered-fraction "$MIN_BREADTH" \
    --out-dir    output/abundance

# ---- 2. which vOTU appeared in which sample ------------------------------------------
echo "[14d] building the vOTU x sample table"
python3 -I scripts/votu_sample_table.py \
    --votus      output/votus/gvmags_votus.tsv \
    --coverm-dir "$COVERM_DIR/paper" \
    --sra-table  metadata/SraRunTable.csv \
    --incubation "$INCUBATION" \
    --min-breadth "$MIN_BREADTH" \
    --out-long   output/votu_sample_table.csv \
    --out-matrix output/votu_sample_matrix.csv

# ---- 3. figures -----------------------------------------------------------------------
module load "${CONDA_MODULE:-miniforge3}"
eval "$(conda shell.bash hook)"
conda activate r-plot-env

echo "[14d] vOTU x sample matrix figure"
Rscript scripts/plot_votu_sample_matrix.R output/votu_sample_table.csv output

# The Fig. 4 equivalent. Also writes incubation_votu_abundance.csv, which my_plots.Rmd
# reads, so it MUST run before the knit below.
echo "[14d] incubation vOTU time series (the Fig. 4 equivalent)"
Rscript scripts/plot_incubation_votu_timeseries.R \
    output/abundance/votu_rollup.tsv output/abundance paper

# Exits 0 with a message while output/abundance/karenia_cell_counts.csv is still the blank
# template, so a missing cell count cannot fail this script.
echo "[14d] vOTU abundance vs K. brevis cell counts"
Rscript scripts/plot_votu_vs_cells.R \
    output/abundance/votu_rollup.tsv \
    output/abundance/karenia_cell_counts.csv \
    output/abundance paper

# ---- 4. the user's own notebook --------------------------------------------------------
# Knitted last: it reads incubation_votu_abundance.csv written in step 3, and writes
# votu_abundance.png, cell_counts.png and votu_cells.png into output/key_figures/.
echo "[14d] knitting scripts/my_plots.Rmd"
Rscript -e 'rmarkdown::render("scripts/my_plots.Rmd", output_dir = "output")'

conda deactivate
echo "[14d] done"
