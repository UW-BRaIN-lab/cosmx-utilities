#!/bin/bash
# Typing confidence at matched depth for two typed cohorts (typing_confidence_by_depth.py):
# separates "fewer Low_signal cells because there is more signal" from "the classifier types
# weak cells anyway". Reads obs of each cohort's cosmx_typed.h5ad (90) and its per-slide
# InSituTree summaries (85b's per_slide_summaries/, which hold the level-1 posterior). CPU only.
#
# The cohorts can live under different KOPAH_PREFIXes, so each is named by its full key under
# the bucket; .env supplies only the credentials, the container and where the outputs go.
#
# Submit (surgical k27 typing vs the postmortem k27 run's tumour regions):
#   TYPED="surgical=<surgical prefix>/stage4_surgical_k27/cosmx_typed.h5ad \
#          postmortem=<postmortem prefix>/stage4_insitutree_k27/cosmx_typed.h5ad" \
#   SUMMARIES="surgical=<surgical prefix>/stage4_surgical_k27/per_slide_summaries \
#              postmortem=<postmortem prefix>/stage4_insitutree_k27/per_slide_summaries" \
#   PAIR=surgical:postmortem sbatch pipeline/slurm/85g_typing_confidence_by_depth.sh
#
# Env knobs (KOPAH_*, APPTAINER_RSC from pipeline/.env):
#   TYPED       space-separated COHORT=<key of cosmx_typed.h5ad under KOPAH_BUCKET> (required)
#   SUMMARIES   space-separated COHORT=<key of the per_slide_summaries dir> (required)
#   PAIR        A:B — cohort A whole vs cohort B's tumour regions (required)
#   OUT_SUBDIR  sub-dir under ${KOPAH_PREFIX} for the outputs (default typing_confidence)
# Outputs go to ${KOPAH_PREFIX}/${OUT_SUBDIR}/ and are left in $HOME/${OUT_SUBDIR}/.

#SBATCH --job-name=cosmx-confidence
# glioblastoma has no dedicated CPU node -> ckpt (free, preemptible). --requeue restarts on
# preemption; the job is idempotent (re-writes its CSVs).
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=2
# Obs of a ~7.5M-cell cohort plus 3 columns of its summaries, joined; X is never loaded.
#SBATCH --mem=96G
#SBATCH --time=01:30:00
#SBATCH --output=pipeline/logs/confidence_%j.out
#SBATCH --error=pipeline/logs/confidence_%j.err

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

: "${TYPED:?set TYPED to space-separated COHORT=<key of cosmx_typed.h5ad>}"
: "${SUMMARIES:?set SUMMARIES to space-separated COHORT=<key of per_slide_summaries>}"
: "${PAIR:?set PAIR=A:B}"
: "${APPTAINER_RSC:?must be set in pipeline/.env}"
OUT_SUBDIR="${OUT_SUBDIR:-typing_confidence}"
OUT_HOME="${HOME}/${OUT_SUBDIR}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_confidence_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK/out"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

split_spec() {  # COHORT=KEY -> sets cohort, key; exits on a malformed entry
    cohort="${1%%=*}"
    key="${1#*=}"
    if [[ "$cohort" == "$1" || -z "$cohort" || -z "$key" ]]; then
        echo "ERROR: entry '$1' is not COHORT=<key>" >&2
        exit 1
    fi
}

ARGS=()
for spec in ${TYPED}; do
    split_spec "$spec"
    echo "Staging ${cohort} typed AnnData: s3://${KOPAH_BUCKET}/${key}"
    s5cmd cp "s3://${KOPAH_BUCKET}/${key}" "$WORK/${cohort}_typed.h5ad"
    ARGS+=(--typed "${cohort}=$WORK/${cohort}_typed.h5ad")
done
for spec in ${SUMMARIES}; do
    split_spec "$spec"
    echo "Staging ${cohort} per-slide summaries: s3://${KOPAH_BUCKET}/${key%/}/"
    mkdir -p "$WORK/${cohort}_summaries"
    s5cmd cp "s3://${KOPAH_BUCKET}/${key%/}/*.csv" "$WORK/${cohort}_summaries/"
    ARGS+=(--summaries "${cohort}=$WORK/${cohort}_summaries")
done

apptainer exec \
    --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
    --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python -u "${PIPELINE_DIR}/python/typing_confidence_by_depth.py" \
        "${ARGS[@]}" --pair "$PAIR" \
        --output "$WORK/out/confidence_by_depth.csv"

echo "Uploading to Kopah (${OUT_SUBDIR})..."
s5cmd cp "$WORK/out/*" "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${OUT_SUBDIR}/"
mkdir -p "$OUT_HOME"
cp "$WORK"/out/* "$OUT_HOME/"
echo "Done: typing confidence by depth in ${OUT_SUBDIR}/ and ${OUT_HOME}/"
