#!/bin/bash
# Reference triage 4 of 4: for the types 77 found uncalibrated, is the problem SUPPLY or
# COMPETITION?
#
# 77 lists the reference types that received no pinned cells. 78 shows they all sit within
# cosine ~0.967 of a neighbour. That pairing has two readings with opposite fixes, and this
# job separates them by counting, per reference type:
#
#   n_candidates  cells above a cosine and a depth floor for THIS profile, counted on their
#                 own -- the pool an explicit `anchors` argument could draw on.
#   n_exclusive   of those, the ones where this type is also the argmax -- the pool that
#                 survives updateReferenceProfiles()'s per-cell winner-take-all.
#
# Large n_candidates with n_exclusive ~ 0 means the cells are there and a neighbour takes
# them: insitutype() accepts `anchors` and we pass NULL, so supplying a per-type list is the
# untried lever. Both ~ 0 means nothing in the tissue resembles the profile, and no anchor
# scheme will help -- merge the type or drop it.
#
# The same run prints median counts per assigned cluster. A de novo cluster sitting under
# ~100 counts is depth-limited, not evidence the reference failed.
#
# Reads the stage-4a counts HDF5, the reference, 73's kept-gene list (so the cosine is
# measured in the gene space the fit used) and, optionally, 80's .rds. No re-fit; minutes.
#
# Submit (retina refit; .env supplies REFERENCE_BASENAME):
#   STAGE4_DIR=stage4 INPUT_KEY=stage4/insitutype_input.h5 \
#     sbatch pipeline/slurm/77b_anchor_supply.sh
#
# Env knobs (KOPAH_*, APPTAINER_INSITUTYPE from pipeline/.env):
#   STAGE4_DIR          Kopah sub-dir holding the fit (default stage4)
#   INPUT_KEY           counts HDF5 under ${KOPAH_PREFIX}/ (default ${STAGE4}/anchor/anchor_input.h5)
#   REFERENCE_BASENAME  reference under ${KOPAH_PREFIX}/reference/
#   KEEP_GENES_KEY      73's gene list (default ${STAGE4}/gene_selection/kept_genes.txt).
#                       Set it EMPTY to measure on the full shared panel instead.
#   RESULT_RDS_BASENAME fit to read for pinned counts + the depth table (default
#                       insitutype_result.rds). Set EMPTY to run without a fit.
#   COSINE_FLOORS       comma-separated (default 0.1,0.2,0.3,0.5). 0.3 is InSituType's own
#                       min_anchor_cosine default, so that block is the as-run condition;
#                       0.1 is what AtoMx uses. Measured on the retina refit, 0.3 is the
#                       BINDING bar -- only 5.6% of cells reach it for any type -- so the
#                       floors must bracket it from below or the table says nothing.
#   DEPTH_FLOORS        comma-separated total counts (default 0,100,200)
#   SUPPLY_MAX_CELLS    subsample for speed; empty = every cell (default empty)
#   OUT_SUBDIR          sub-dir under STAGE4_DIR (default reference_triage)

#SBATCH --job-name=cosmx-anchor-supply
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --output=pipeline/logs/anchor_supply_%j.out
#SBATCH --error=pipeline/logs/anchor_supply_%j.err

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
# `-` not `:-`: an explicitly EMPTY value means "skip this input", which is how the job is
# run without a gene list or without a fit.
KEEP_GENES_KEY="${KEEP_GENES_KEY-${STAGE4}/gene_selection/kept_genes.txt}"
RESULT_RDS_BASENAME="${RESULT_RDS_BASENAME-insitutype_result.rds}"
OUT_SUBDIR="${OUT_SUBDIR:-reference_triage}"

: "${APPTAINER_INSITUTYPE:?must be set in pipeline/.env}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_anchor_supply_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging counts (${INPUT_KEY}) and reference ${REFERENCE_BASENAME}..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${INPUT_KEY}" "$WORK/input.h5"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/reference/${REFERENCE_BASENAME}" \
    "$WORK/reference.csv"

EXTRA=()
if [[ -n "$KEEP_GENES_KEY" ]]; then
    echo "Staging kept genes (${KEEP_GENES_KEY})..."
    s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${KEEP_GENES_KEY}" "$WORK/kept_genes.txt"
    EXTRA+=(--keep-genes "$WORK/kept_genes.txt")
else
    echo "No KEEP_GENES_KEY: measuring on the full shared panel."
fi
if [[ -n "$RESULT_RDS_BASENAME" ]]; then
    echo "Staging fit (${STAGE4}/${RESULT_RDS_BASENAME})..."
    s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${RESULT_RDS_BASENAME}" \
        "$WORK/fit.rds"
    EXTRA+=(--result-rds "$WORK/fit.rds")
else
    echo "No RESULT_RDS_BASENAME: supply only, no pinned counts and no depth table."
fi
if [[ -n "${SUPPLY_MAX_CELLS:-}" ]]; then
    EXTRA+=(--max-cells "$SUPPLY_MAX_CELLS")
fi

apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" --bind "${WORK}:${WORK}" \
    "$APPTAINER_INSITUTYPE" \
    Rscript "${PIPELINE_DIR}/R/anchor_supply.R" \
        --input "$WORK/input.h5" \
        --reference "$WORK/reference.csv" \
        --cosine-floors "${COSINE_FLOORS:-0.1,0.2,0.3,0.5}" \
        --depth-floors "${DEPTH_FLOORS:-0,100,200}" \
        --output-csv "$WORK/anchor_supply.csv" \
        --depth-csv "$WORK/cluster_depth.csv" \
        ${EXTRA[@]+"${EXTRA[@]}"}

echo "Uploading to Kopah (${STAGE4}/${OUT_SUBDIR})..."
s5cmd cp "$WORK/anchor_supply.csv" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${OUT_SUBDIR}/anchor_supply.csv"
if [[ -f "$WORK/cluster_depth.csv" ]]; then
    s5cmd cp "$WORK/cluster_depth.csv" \
        "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${OUT_SUBDIR}/cluster_depth.csv"
fi

echo "Done: anchor supply. The tables are printed above, so the log alone answers it."
