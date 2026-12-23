#!/bin/bash
# Compare two stage-80 fits cell by cell: who took whose cells, and in which Region.
#
# A per-type count says a type LOST cells; it cannot say to whom, or whether the move was
# right. Built for the retina refit, where anchoring raised earned calls overall (unanchored
# 76,059 -> 79b 86,059 -> union 80,676) but Oligodendrocyte's earned calls fell from 2,130 to
# ~220 and did not come back when its native anchors were restored. White matter plus optic
# nerve is 44.6% of that cohort, so where those cells went decides whether an anchored fit can
# be adopted at all.
#
# Every count is split PINNED vs EARNED in BOTH fits. insitutype() overwrites the label of
# every anchor cell, including those it derives itself under anchors = NULL, so the unanchored
# baseline has pinned cells too. Forgetting that once inverted a verdict on this project.
#
# Two containers, as 79c: the fits are R lists (APPTAINER_INSITUTYPE exports them to CSV),
# Region needs anndata (APPTAINER_RSC). Minutes on ckpt.
#
# Submit (retina refit, unanchored vs 79b):
#   STAGE3_DIR=stage3_refit FIT_A=stage4_refit/insitutype_result.rds LABEL_A=unanchored \
#     FIT_B=stage4_refit_anchored/insitutype_result.rds LABEL_B=79b \
#     sbatch pipeline/slurm/80b_compare_fits.sh
#
# Env knobs (KOPAH_*, APPTAINER_INSITUTYPE, APPTAINER_RSC from pipeline/.env):
#   STAGE3_DIR    where combined_qc.h5ad lives, for Region (default stage3)
#   FIT_A, FIT_B  the two insitutype_result.rds keys under ${KOPAH_PREFIX}/ (required)
#   LABEL_A/B     short names for the report (default A / B)
#   FOCUS         types to trace, separated by `|` because type names contain spaces
#                 (default "Oligodendrocyte|OPC")
#   OUT_KEY       Kopah key for the outputs (default <dir of FIT_B>/fit_compare_<A>_vs_<B>)
#   REGION_COL    obs column for Region (default Region)

#SBATCH --job-name=cosmx-compare-fits
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=pipeline/logs/compare_fits_%j.out
#SBATCH --error=pipeline/logs/compare_fits_%j.err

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

STAGE3="${STAGE3_DIR:-stage3}"
: "${FIT_A:?set FIT_A to the baseline fit's insitutype_result.rds key}"
: "${FIT_B:?set FIT_B to the comparison fit's insitutype_result.rds key}"
LABEL_A="${LABEL_A:-A}"
LABEL_B="${LABEL_B:-B}"
FOCUS="${FOCUS:-Oligodendrocyte|OPC}"
OUT_KEY="${OUT_KEY:-$(dirname "$FIT_B")/fit_compare_${LABEL_A}_vs_${LABEL_B}}"

: "${APPTAINER_INSITUTYPE:?must be set in pipeline/.env}"
: "${APPTAINER_RSC:?must be set in pipeline/.env}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_compare_fits_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK/out"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging ${LABEL_A} (${FIT_A}), ${LABEL_B} (${FIT_B}) and combined_qc.h5ad (${STAGE3})..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${FIT_A}" "$WORK/fit_a.rds"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${FIT_B}" "$WORK/fit_b.rds"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE3}/combined_qc.h5ad" \
    "$WORK/combined_qc.h5ad"

for side in a b; do
    apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" --bind "${WORK}:${WORK}" \
        "$APPTAINER_INSITUTYPE" \
        Rscript "${PIPELINE_DIR}/R/export_fit_labels.R" \
            --rds "$WORK/fit_${side}.rds" --out "$WORK/labels_${side}.csv"
done

FOCUS_ARGS=()
IFS='|' read -r -a FOCUS_TYPES <<< "$FOCUS"
for t in "${FOCUS_TYPES[@]}"; do
    [[ -n "$t" ]] && FOCUS_ARGS+=(--focus "$t")
done

apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python -u "${PIPELINE_DIR}/python/compare_fits.py" \
        --a "$WORK/labels_a.csv" --label-a "$LABEL_A" \
        --b "$WORK/labels_b.csv" --label-b "$LABEL_B" \
        --h5ad "$WORK/combined_qc.h5ad" --region-col "${REGION_COL:-Region}" \
        --output-dir "$WORK/out" \
        ${FOCUS_ARGS[@]+"${FOCUS_ARGS[@]}"}

echo "Uploading to Kopah (${OUT_KEY})..."
for f in "$WORK"/out/*.csv; do
    s5cmd cp "$f" "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${OUT_KEY}/$(basename "$f")"
done
for side in a b; do
    s5cmd cp "$WORK/labels_${side}.csv" \
        "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${OUT_KEY}/labels_${side}.csv"
done

echo "Done: compare fits. The report is printed above, so the log alone answers it."
