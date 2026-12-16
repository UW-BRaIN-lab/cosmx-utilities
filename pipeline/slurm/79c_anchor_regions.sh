#!/bin/bash
# Where in the tissue did 79b's anchor cells land?
#
# 79b flags a type whose anchors neither match the reference (`med_cos`) nor each other
# (`coherence`). On the retina refit four came back low on both, and all four are Mona types:
# Mona_Schwann 0.14/0.32, Mona_VSMC 0.15/0.35, Mona_myelinating Schwann 0.20/0.46,
# Mona_pigmented epithelial 0.19/0.46. The obvious reading is "drop them", but Schwann cells
# belong in optic nerve and the pigmented types in RPE/choroid, so a type genuinely confined
# to a minority region can look incoherent across a cohort dominated by retina.
#
# This separates the two readings by asking where the anchors are. A type really present only
# in one region has its anchors CONCENTRATED there; a type that is only ever the least-bad
# match for noise has them spread like the cohort. The statistic is the cohort-normalised
# concentration 79 uses -- (share - baseline) / (1 - baseline) -- because raw percentages put
# nearly every type's modal region in whichever region is largest.
#
# Reads obs of the QC'd AnnData the fit was built from, backed; the matrix is never touched.
# Minutes on ckpt.
#
# Submit (retina refit, after 79b):
#   STAGE3_DIR=stage3_refit STAGE4_DIR=stage4_refit sbatch pipeline/slurm/79c_anchor_regions.sh
#
# Env knobs (KOPAH_*, APPTAINER_RSC from pipeline/.env):
#   STAGE3_DIR      Kopah sub-dir holding combined_qc.h5ad (default stage3)
#   STAGE4_DIR      Kopah sub-dir holding the anchors (default stage4)
#   ANCHORS_SUBDIR  sub-dir under STAGE4_DIR with 79b's output (default anchors)
#   REGION_COL      obs column with the region (default Region -- the FOV annotations are
#                   already applied in combined_qc.h5ad, so the sheet is not re-read here)
#   OUT_SUBDIR      sub-dir under STAGE4_DIR for the tables (default anchor_regions)

#SBATCH --job-name=cosmx-anchor-regions
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=pipeline/logs/anchor_regions_%j.out
#SBATCH --error=pipeline/logs/anchor_regions_%j.err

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
STAGE4="${STAGE4_DIR:-stage4}"
ANCHORS_SUBDIR="${ANCHORS_SUBDIR:-anchors}"
OUT_SUBDIR="${OUT_SUBDIR:-anchor_regions}"

: "${APPTAINER_RSC:?must be set in pipeline/.env}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_anchor_regions_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK/out"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging combined_qc.h5ad (${STAGE3}) and the anchors (${STAGE4}/${ANCHORS_SUBDIR})..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE3}/combined_qc.h5ad" \
    "$WORK/combined_qc.h5ad"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${ANCHORS_SUBDIR}/anchors.csv" \
    "$WORK/anchors.csv"
# 79b's per-type report carries med_cos and coherence, and the verdict needs both. Fetched
# unconditionally rather than behind a suppressed-error existence test: 79b always writes it,
# and a `cp ... 2>/dev/null` would report a CREDENTIALS failure as a missing file and then
# print a verdict-free table as though that were the normal case.
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${ANCHORS_SUBDIR}/anchor_report.csv" \
    "$WORK/anchor_report.csv"

apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python -u "${PIPELINE_DIR}/python/anchor_regions.py" \
        --anchors "$WORK/anchors.csv" \
        --h5ad "$WORK/combined_qc.h5ad" \
        --region-col "${REGION_COL:-Region}" \
        --anchor-report "$WORK/anchor_report.csv" \
        --output-dir "$WORK/out"

echo "Uploading to Kopah (${STAGE4}/${OUT_SUBDIR})..."
for f in anchor_regions.csv anchor_region_summary.csv; do
    s5cmd cp "$WORK/out/$f" \
        "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${OUT_SUBDIR}/$f"
done

echo "Done: anchor regions. The tables are printed above, so the log alone answers it."
