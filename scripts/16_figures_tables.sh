#!/bin/bash
# Step 16 - the figures and small tables that are not tied to one earlier step.
#
# WHY THIS IS A FILE AND NOT AN INLINE `sbatch --wrap` STRING (created 2026-11-30, prompt 81)
# ------------------------------------------------------------------------------------------
# `sbatch --wrap` writes its string into a script that runs under **/bin/sh**, not bash.
# `conda shell.bash hook` emits bash-only syntax (a shell function, `export -f`), so under
# /bin/sh it is parsed as arguments to `export` and the job dies in one second with
#     export: `(i.e.': not a valid identifier
#     export: `"${PS1+x}"': not a valid identifier
# That is exactly how job 84045 failed on 2026-11-30, after the same mistake had killed
# job 84043 in stage 14. A file with a `#!/bin/bash` shebang has no such problem, can be
# checked with `bash -n`, and can be run by hand exactly as the pipeline runs it.
#
# WHAT IT PRODUCES
#   output/votu_origin.csv                 one row per vOTU: sample(s) and origin
#   output/votus/votu_marker_genes.csv     which of the 7 marker genes each vOTU carries
#   output/Kbrevis_virome_tree.{png,pdf}   the phylogeny figure (vOTUs coloured by origin,
#                                          stars for Booker et al. 2026 matches)
#   output/pipeline_overview.{png,pdf}     the method flowchart
#   output/key_figures/                    copies of the three figures above plus the
#                                          vOTU x sample matrix
#
# NOT here: the abundance tables and figures, and the scripts/my_plots.Rmd knit. Those read
# tables that step 14 writes, so they live in scripts/14d_abundance_tables_figures.sh.
#
# Run it on a compute node (matplotlib and R do not belong on dev; AGENTS.md section 1):
#   ( module purge; module load slurm/astral; sbatch -p batch --exclude=as01 -c 2 --mem=8G \
#       -t 1:00:00 -o <repo>/logs/16_figures_tables_%j.out \
#       -e <repo>/logs/16_figures_tables_%j.err \
#       --wrap "bash <repo>/scripts/16_figures_tables.sh" )
#
# Needs: steps 12 and 13 finished (the tree files and iTOL annotations in output/tree/),
# and step 15 for output/booker_gvmag_ani_by_votu.csv, which the tree figure stars from.

set -euo pipefail

REPO="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"

[[ -s output/tree/kbrevis_gvmags.treefile ]] || {
    echo "No tree (output/tree/kbrevis_gvmags.treefile) - run steps 11 and 12 first." >&2
    exit 1; }

mkdir -p output/key_figures

# ---- 1. small tables (pure Python, no environment needed) -----------------------------
echo "[16] vOTU origin table"
python3 -I scripts/votu_origin_table.py

echo "[16] per-vOTU marker-gene table"
python3 -I scripts/votu_marker_table.py

# ---- 2. figures (matplotlib lives in aniclustermap-env) -------------------------------
module load "${CONDA_MODULE:-miniforge3}"
eval "$(conda shell.bash hook)"
conda activate aniclustermap-env

echo "[16] phylogeny figure"
python3 -I scripts/plot_tree_figure.py --dpi 300

echo "[16] pipeline overview figure"
python3 -I scripts/plot_pipeline_figure.py --out-dir output

conda deactivate

# ---- 3. collect the headline figures ---------------------------------------------------
# Only figures this script or step 14 just rebuilt. The three my_plots.Rmd figures are
# already written straight into key_figures/ by 14d, so they are not copied again here.
echo "[16] copying headline figures into output/key_figures/"
for f in Kbrevis_virome_tree.png pipeline_overview.png votu_sample_matrix.png; do
    [[ -s "output/$f" ]] && cp "output/$f" output/key_figures/ && echo "  $f"
done

echo "[16] done"
