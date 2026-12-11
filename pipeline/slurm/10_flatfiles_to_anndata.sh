#!/bin/bash
# Stage 1: Convert per-slide CosMx flat files into per-slide .h5ad.
# Runs as a Slurm job array (one task per slide).
#
# Submit (after editing --array=1-N to match manifest length):
#   sbatch pipeline/slurm/10_flatfiles_to_anndata.sh
#
# Required env (from pipeline/.env):
#   KOPAH_ENDPOINT_URL, KOPAH_BUCKET, KOPAH_PREFIX,
#   KOPAH_ACCESS_KEY_ID, KOPAH_SECRET_ACCESS_KEY,
#   APPTAINER_RSC (path to Python+scanpy+rapids-singlecell container image)

#SBATCH --job-name=cosmx-flatfiles-to-anndata
# glioblastoma has no dedicated CPU node, so CPU stages run on the free,
# preemptible ckpt partition (account glioblastoma-ckpt, qos ckpt). --requeue
# lets a preempted task restart; this stage is idempotent (re-uploads per slide).
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --array=1-57
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=01:00:00
# 64G headroom: the dual-tissue slides peak near 32G during the exprMat read +
# AnnData build, so 32G left no margin for the largest (tumor-bulk) slides.
#SBATCH --output=pipeline/logs/flatfiles_to_anndata_%A_%a.out
#SBATCH --error=pipeline/logs/flatfiles_to_anndata_%A_%a.err

set -euo pipefail

# Compute nodes don't expose apptainer/s5cmd on PATH by default. Initialise Lmod
# (a batch shell isn't a login shell, so the module function may be undefined),
# load apptainer, and add ~/bin where the s5cmd binary lives — compute nodes do
# not share the login node's /usr/bin/s5cmd, but home (/mmfs1/home) is shared.
if ! command -v module >/dev/null 2>&1; then
    source /etc/profile.d/lmod.sh 2>/dev/null \
        || source /usr/share/lmod/lmod/init/bash 2>/dev/null || true
fi
module load apptainer
export PATH="${HOME}/bin:${PATH}"

# Slurm copies the batch script to a spool dir, so "$0" no longer points into the
# repo. Derive the repo from SLURM_SUBMIT_DIR (where sbatch was invoked — submit
# from the repo root); fall back to "$0" for direct, non-Slurm execution.
if [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    PIPELINE_DIR="${SLURM_SUBMIT_DIR}/pipeline"
else
    PIPELINE_DIR="$(cd "$(dirname "$0")/.." && pwd)"
fi

# Loads .env WITHOUT letting the ambient shell override the study's identity; see
# slurm/_load_env.sh.
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/slurm/_load_env.sh"

# AFTER the guard, never before it. _load_env.sh keeps any knob that is already set, taking
# it for a caller override -- so a default assigned above it would mask .env's value and
# could never be overridden by the file. Set here, `${MANIFEST:-...}` fills in only when
# neither the caller nor .env supplied one.
MANIFEST="${MANIFEST:-${PIPELINE_DIR}/manifest.csv}"

# Say which it is. `${FOV_ANNOTATIONS:+...}` expands to nothing when the knob is unset, so an
# unannotated run and an annotated one produce identical logs, and the only trace is a line
# that did NOT appear. On 2026-12-11 that cost a full 12-slide rebuild: .env defined no
# FOV_ANNOTATIONS, every slide kept the stale AtoMx Region, and the output looked like success.
if [[ -n "${FOV_ANNOTATIONS:-}" ]]; then
    FOV_CSV="${PIPELINE_DIR}/${FOV_ANNOTATIONS}"
    [[ -f "$FOV_CSV" ]] || { echo "ERROR: FOV_ANNOTATIONS set but no such file: $FOV_CSV" >&2; exit 1; }
    echo "FOV annotations: applying ${FOV_ANNOTATIONS}"
else
    echo "FOV annotations: NONE set -- Region stays as the flat files exported it"
fi

# Manifest columns (kept in sync with SlideManifestRow in build_manifest.py):
#   1 export_batch
#   2 slide_id
#   3 run_uuid
#   4 run_date
#   5 run_time
#   6 instrument_id
#   7 slot
#   8 flat_files_prefix    (path within SOURCE bucket; we use it for Kopah too)
#   9 decoded_prefix
ROW=$(( SLURM_ARRAY_TASK_ID + 1 ))
SLIDE_ID=$(awk -F, -v r="$ROW" 'NR==r {print $2}' "$MANIFEST")
FLAT_PREFIX=$(awk -F, -v r="$ROW" 'NR==r {print $8}' "$MANIFEST")

if [[ -z "${SLIDE_ID:-}" ]]; then
    echo "ERROR: no slide_id at manifest row $ROW" >&2
    exit 1
fi

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_flat_${SLURM_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-0}"
mkdir -p "$WORK/flat"
trap 'rm -rf "$WORK"' EXIT

# s5cmd reads AWS_ACCESS_KEY_ID / AWS_SECRET_ACCESS_KEY / S3_ENDPOINT_URL from env.
export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging flat files for $SLIDE_ID from Kopah..."
S3_FLAT="s3://${KOPAH_BUCKET}/${FLAT_PREFIX}"
for f in "${SLIDE_ID}_exprMat_file.csv.gz" \
         "${SLIDE_ID}_metadata_file.csv.gz" \
         "${SLIDE_ID}_fov_positions_file.csv.gz"; do
    s5cmd cp "${S3_FLAT}${f}" "$WORK/flat/"
done

OUTPUT_H5AD="$WORK/${SLIDE_ID}.h5ad"

apptainer exec \
    --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
    --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python "${PIPELINE_DIR}/python/flatfiles_to_anndata.py" \
        --flatfiles-dir "$WORK/flat" \
        --slide-id "$SLIDE_ID" \
        --manifest "$MANIFEST" \
        ${FOV_ANNOTATIONS:+--fov-annotations "${PIPELINE_DIR}/${FOV_ANNOTATIONS}"} \
        --output "$OUTPUT_H5AD"

echo "Uploading $OUTPUT_H5AD to Kopah..."
s5cmd cp "$OUTPUT_H5AD" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/anndata/${SLIDE_ID}.h5ad"

echo "Done: $SLIDE_ID"
