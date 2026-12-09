#!/bin/bash
# Match a test anchor fit's de-novo clusters to the fit the current InSituTree reference was built
# from (match_denovo_profiles.py): a refit on another anchor cohort, another seed, or another arm. Matched clusters inherit the PI's
# names from the annotation table; only "new" clusters need the PI. Reads two anchor_typing.h5 files
# (profiles + per-cell calls). CPU only, minutes.
#
# Submit (after the test fit's 72 run has written ${STAGE4_DIR}/anchor/anchor_typing.h5):
#   STAGE4_DIR=stage4_anchor_seed2 sbatch pipeline/slurm/72b_match_denovo_profiles.sh
#
# Env knobs (KOPAH_*, APPTAINER_RSC from pipeline/.env):
#   REFERENCE_FIT_DIR  stage dir of the fit behind the current reference (default stage4_anchor_pruned)
#   STAGE4_DIR         stage dir of the fit under test (required)
#   ANNOTATIONS        PI annotation table in the repo
#                      (default pipeline/reference/denovo_annotations/fullcohort_pruned_k27.csv)
#   MATCH_THRESHOLD    centred-profile r for a match (default 0.7; read the full matrix too)
# Results go to ${STAGE4_DIR}/anchor/match/ on Kopah and are left in $HOME/match_denovo/${STAGE4_DIR}/.

#SBATCH --job-name=cosmx-match-denovo
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=2
# Two anchor fits' per-cell calls (~2.5M ids each) plus their profile matrices.
#SBATCH --mem=48G
#SBATCH --time=00:30:00
#SBATCH --output=pipeline/logs/match_denovo_%j.out
#SBATCH --error=pipeline/logs/match_denovo_%j.err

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

# shellcheck disable=SC1091
source "${PIPELINE_DIR}/slurm/_load_env.sh"

REFERENCE_FIT="${REFERENCE_FIT_DIR:-stage4_anchor_pruned}"
STAGE4="${STAGE4_DIR:?set STAGE4_DIR to the stage dir of the fit under test}"
ANNOTATIONS="${ANNOTATIONS:-${PIPELINE_DIR}/reference/denovo_annotations/fullcohort_pruned_k27.csv}"
OUT_HOME="${HOME}/match_denovo/${STAGE4}"

: "${APPTAINER_RSC:?must be set in pipeline/.env}"
if [[ "$REFERENCE_FIT" == "$STAGE4" ]]; then
    echo "ERROR: REFERENCE_FIT_DIR and STAGE4_DIR are both ${STAGE4}; nothing to compare" >&2
    exit 1
fi

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_match_denovo_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging the reference fit (${REFERENCE_FIT}) and the test fit (${STAGE4})..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${REFERENCE_FIT}/anchor/anchor_typing.h5" \
    "$WORK/reference_typing.h5"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/anchor/anchor_typing.h5" \
    "$WORK/test_typing.h5"

apptainer exec \
    --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
    --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python -u "${PIPELINE_DIR}/python/match_denovo_profiles.py" \
        --reference-h5 "$WORK/reference_typing.h5" \
        --test-h5 "$WORK/test_typing.h5" \
        --annotations "$ANNOTATIONS" \
        --match-threshold "${MATCH_THRESHOLD:-0.7}" \
        --output-dir "$WORK/match"

s5cmd cp "$WORK/match/*" "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/anchor/match/"
mkdir -p "$OUT_HOME"
cp "$WORK"/match/* "$OUT_HOME/"
echo "Done: match tables in ${STAGE4}/anchor/match/ and ${OUT_HOME}/"
