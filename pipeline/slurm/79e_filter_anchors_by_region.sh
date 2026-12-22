#!/bin/bash
# Restrict named types' pinned cells to the Regions where those types can exist.
#
# WHY. With REFIT=true, InSituType rebuilds each named profile as the mean of its pinned
# cells, so a pool drawn partly from the wrong tissue becomes a profile of the wrong tissue.
# On the retina refit (job 44496459) 79b's 500 Mona_myelinating Schwann cell pinned cells were
# 47% adjacent soft tissue but 39% white matter and optic nerve, and the refit turned them into
# a myelin profile that took 95,402 cells, 92% of them in brain and optic nerve. See
# RETINA_TYPING.md.
#
# Only the RESTRICT_TYPES rows are filtered; every other pinned cell passes through unchanged,
# so a fit on the output differs from one on the input only in those types' pinned cells. The
# job refuses a type or Region spelled differently from the data, a restricted pinned cell
# missing from the AnnData, and a restricted type left with 20 or fewer pinned cells (where
# InSituType drops a type itself).
#
# Minutes on ckpt; it reads the AnnData's obs only. Feeds 80 via ANCHORS=<printed key>.
#
# Submit (retina refit, the two Schwann types kept to soft tissue and choroid):
#   STAGE3_DIR=stage3_refit ANCHORS=stage4_refit/anchors/union_anchors.csv \
#     RESTRICT_TYPES="Mona_Schwann cell|Mona_myelinating Schwann cell" \
#     ALLOWED_REGIONS="Adjacent soft tissue|Choroid" \
#     OUT_BASENAME=union_anchors_schwann_soft_tissue.csv \
#     sbatch pipeline/slurm/79e_filter_anchors_by_region.sh
#
# Env knobs (KOPAH_*, APPTAINER_RSC from pipeline/.env):
#   STAGE3_DIR       where combined_qc.h5ad lives, for Region (default stage3)
#   ANCHORS          the pinned-cell list to filter, a key under ${KOPAH_PREFIX}/ (required)
#   RESTRICT_TYPES   types to restrict, separated by `|` because names contain spaces (required)
#   ALLOWED_REGIONS  Regions those types may keep, separated by `|` (required)
#   OUT_BASENAME     written beside ANCHORS (default <ANCHORS stem>_by_region.csv)
#   REGION_COL       obs column for Region (default Region)

#SBATCH --job-name=cosmx-filter-anchors
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=pipeline/logs/filter_anchors_%j.out
#SBATCH --error=pipeline/logs/filter_anchors_%j.err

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
: "${ANCHORS:?set ANCHORS to the pinned-cell list key, e.g. stage4_refit/anchors/union_anchors.csv}"
: "${RESTRICT_TYPES:?set RESTRICT_TYPES to the types to restrict, separated by |}"
: "${ALLOWED_REGIONS:?set ALLOWED_REGIONS to the Regions they may keep, separated by |}"
ANCHORS_DIR="$(dirname "$ANCHORS")"
ANCHORS_STEM="$(basename "$ANCHORS" .csv)"
OUT_BASENAME="${OUT_BASENAME:-${ANCHORS_STEM}_by_region.csv}"
REPORT_BASENAME="$(basename "$OUT_BASENAME" .csv)_report.csv"

: "${APPTAINER_RSC:?must be set in pipeline/.env}"

FILTER_ARGS=()
IFS='|' read -r -a TYPE_LIST <<< "$RESTRICT_TYPES"
for type_name in "${TYPE_LIST[@]}"; do
    [[ -n "$type_name" ]] && FILTER_ARGS+=(--type "$type_name")
done
IFS='|' read -r -a REGION_LIST <<< "$ALLOWED_REGIONS"
for region in "${REGION_LIST[@]}"; do
    [[ -n "$region" ]] && FILTER_ARGS+=(--allowed-region "$region")
done

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_filter_anchors_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging combined_qc.h5ad (${STAGE3}) and the pinned-cell list (${ANCHORS})..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE3}/combined_qc.h5ad" \
    "$WORK/combined_qc.h5ad"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${ANCHORS}" "$WORK/anchors.csv"

apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python -u "${PIPELINE_DIR}/python/filter_anchors_by_region.py" \
        --anchors "$WORK/anchors.csv" \
        --h5ad "$WORK/combined_qc.h5ad" \
        --region-col "${REGION_COL:-Region}" \
        "${FILTER_ARGS[@]}" \
        --output "$WORK/${OUT_BASENAME}" \
        --report "$WORK/${REPORT_BASENAME}"

echo "Uploading to Kopah (${ANCHORS_DIR})..."
for f in "$OUT_BASENAME" "$REPORT_BASENAME"; do
    s5cmd cp "$WORK/$f" "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${ANCHORS_DIR}/$f"
done

echo "Done: filter pinned cells by Region."
echo "Pass it to 80 with ANCHORS=${ANCHORS_DIR}/${OUT_BASENAME}"
