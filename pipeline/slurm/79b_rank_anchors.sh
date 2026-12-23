#!/bin/bash
# Build the explicit anchor list stage 80 can pass to insitutype(), chosen by RANK.
#
# insitutype() takes an `anchors` argument; leaving it NULL makes updateReferenceProfiles()
# derive its own through find_anchor_cells(), on an absolute cosine bar plus a likelihood
# ratio against the runner-up. On the retina refit that left 16 of 36 types uncalibrated, and
# 77b showed no threshold fixes it: at cosine 0.30 only 5.6% of cells reach their own best
# type, and at 0.10 77.9% do but HRCA_astrocyte is the argmax for 22 of the 36 types. The bar
# that discriminates admits nothing; the bar that admits cells does not discriminate.
#
# So this picks no bar. Per reference type it takes the cells that type wins outright -- where
# it is the argmax over all reference profiles, so pools are disjoint -- and keeps the top
# --n-cells by cosine. Both arms of a collinear pair get calibrated from their own best
# evidence instead of one taking all.
#
# COSTS, before you run it: insitutype()'s last line overwrites every anchor cell's label with
# its anchor type, ignoring the likelihoods. Every cell in the list is a guaranteed call. The
# job prints the total and refuses any type whose pool is under MIN_ANCHORS rather than
# declaring a profile calibrated on a handful of cells.
#
# Minutes on ckpt. Feeds 80 via ANCHORS=<key>; see RETINA_TYPING.md.
#
# Submit (retina refit):
#   STAGE4_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv \
#     INPUT_KEY=stage4_refit/insitutype_input.h5 \
#     KEEP_GENES_KEY=stage4_refit/gene_selection/kept_genes.txt \
#     sbatch pipeline/slurm/79b_rank_anchors.sh
#
# Env knobs (KOPAH_*, APPTAINER_INSITUTYPE from pipeline/.env):
#   STAGE4_DIR          Kopah sub-dir for the outputs (default stage4)
#   INPUT_KEY           counts HDF5 under ${KOPAH_PREFIX}/ (default ${STAGE4}/anchor/anchor_input.h5)
#   REFERENCE_BASENAME  reference under ${KOPAH_PREFIX}/reference/
#   KEEP_GENES_KEY      73's gene list (default ${STAGE4}/gene_selection/kept_genes.txt);
#                       EMPTY = full shared panel. Must match what 80 will use.
#   N_ANCHOR_CELLS      per type, top N by cosine (default 500; InSituType's own derived
#                       path uses n_anchor_cells=2000, but that is a cap on a pool it
#                       filtered hard first -- 500 of a type's best is the comparable ask)
#   MIN_COSINE          floor before ranking (default 0.1)
#   DEPTH_FLOOR         minimum total counts for an anchor cell (default 100; below that a
#                       cell's direction is mostly sampling noise)
#   MIN_ANCHORS         refuse a type with a thinner pool (default 25; InSituType's own
#                       insufficient_anchors_thresh is 20)
#   OUT_SUBDIR          sub-dir under STAGE4_DIR (default anchors)

#SBATCH --job-name=cosmx-rank-anchors
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --output=pipeline/logs/rank_anchors_%j.out
#SBATCH --error=pipeline/logs/rank_anchors_%j.err

set -euo pipefail

if ! command -v module >/dev/null 2>&1; then
    source /etc/profile.d/lmod.sh 2>/dev/null \
        || source /usr/share/lmod/lmod/init/bash 2>/dev/null || true
fi
module load apptainer
export PATH="${HOME}/bin:${PATH}"

if [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    PIPELINE_DIR="${SLURM_SUBMIT_DIR}/pipeline"
else
    PIPELINE_DIR="$(cd "$(dirname "$0")/.." && pwd)"
fi

# Loads .env WITHOUT letting the ambient shell override the study's identity; see
# slurm/_load_env.sh.
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/slurm/_load_env.sh"

STAGE4="${STAGE4_DIR:-stage4}"
INPUT_KEY="${INPUT_KEY:-${STAGE4}/anchor/anchor_input.h5}"
REFERENCE_BASENAME="${REFERENCE_BASENAME:-gbmap_level4_panel.csv}"
# `-` not `:-`: an explicitly EMPTY value means "no gene list", i.e. the full shared panel.
KEEP_GENES_KEY="${KEEP_GENES_KEY-${STAGE4}/gene_selection/kept_genes.txt}"
OUT_SUBDIR="${OUT_SUBDIR:-anchors}"

: "${APPTAINER_INSITUTYPE:?must be set in pipeline/.env}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_rank_anchors_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging counts (${INPUT_KEY}) and reference ${REFERENCE_BASENAME}..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${INPUT_KEY}" "$WORK/input.h5"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/reference/${REFERENCE_BASENAME}" \
    "$WORK/reference.csv"

KEEP_ARG=()
if [[ -n "$KEEP_GENES_KEY" ]]; then
    echo "Staging kept genes (${KEEP_GENES_KEY})..."
    s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${KEEP_GENES_KEY}" "$WORK/kept_genes.txt"
    KEEP_ARG=(--keep-genes "$WORK/kept_genes.txt")
else
    echo "No KEEP_GENES_KEY: ranking on the full shared panel."
fi

apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" --bind "${WORK}:${WORK}" \
    "$APPTAINER_INSITUTYPE" \
    Rscript "${PIPELINE_DIR}/R/rank_anchors.R" \
        --input "$WORK/input.h5" \
        --reference "$WORK/reference.csv" \
        --n-cells "${N_ANCHOR_CELLS:-500}" \
        --min-cosine "${MIN_COSINE:-0.1}" \
        --depth-floor "${DEPTH_FLOOR:-100}" \
        --min-anchors "${MIN_ANCHORS:-25}" \
        --output-csv "$WORK/anchors.csv" \
        --report-csv "$WORK/anchor_report.csv" \
        ${KEEP_ARG[@]+"${KEEP_ARG[@]}"}

echo "Uploading to Kopah (${STAGE4}/${OUT_SUBDIR})..."
s5cmd cp "$WORK/anchors.csv" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${OUT_SUBDIR}/anchors.csv"
s5cmd cp "$WORK/anchor_report.csv" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${OUT_SUBDIR}/anchor_report.csv"

echo "Done: rank anchors. Pass it to 80 with ANCHORS=${STAGE4}/${OUT_SUBDIR}/anchors.csv"
