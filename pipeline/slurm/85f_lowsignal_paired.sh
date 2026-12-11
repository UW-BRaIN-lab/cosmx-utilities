#!/bin/bash
# Low_signal per donor x region for two (or more) typed cohorts, read from obs only, with the
# same donors paired across two of them (lowsignal_by_donor_region.py). Separates a handling
# effect (e.g. surgical resection vs postmortem) from a patient effect, with median depth
# alongside. Runs after 90 has written each cohort's cosmx_typed.h5ad. CPU only.
#
# The cohorts can live under different KOPAH_PREFIXes, so each is named by its full key under
# the bucket; .env supplies only the credentials, the container and where the outputs go.
#
# Submit (surgical k27 typing vs the postmortem k27 run, same donors):
#   TYPED="surgical=<surgical prefix>/stage4_surgical_k27/cosmx_typed.h5ad \
#          postmortem=<postmortem prefix>/stage4_insitutree_k27/cosmx_typed.h5ad" \
#   PAIR=surgical:postmortem sbatch pipeline/slurm/85f_lowsignal_paired.sh
#
# Env knobs (KOPAH_*, APPTAINER_RSC from pipeline/.env):
#   TYPED       space-separated COHORT=<key under KOPAH_BUCKET> (required)
#   PAIR        A:B — pair cohort A's donors (pooled) with cohort B's tumour regions (optional)
#   OUT_SUBDIR  sub-dir under ${KOPAH_PREFIX} for the outputs (default lowsignal_paired)
# Outputs go to ${KOPAH_PREFIX}/${OUT_SUBDIR}/ and are left in $HOME/${OUT_SUBDIR}/.

#SBATCH --job-name=cosmx-ls-paired
# glioblastoma has no dedicated CPU node -> ckpt (free, preemptible). --requeue restarts on
# preemption; the job is idempotent (re-writes its CSVs).
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=2
# Backed read: obs of a ~7.5M-cell cohort materialises fully; X is never loaded.
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=pipeline/logs/ls_paired_%j.out
#SBATCH --error=pipeline/logs/ls_paired_%j.err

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

: "${TYPED:?set TYPED to space-separated COHORT=<key under the bucket> pairs}"
: "${APPTAINER_RSC:?must be set in pipeline/.env}"
OUT_SUBDIR="${OUT_SUBDIR:-lowsignal_paired}"
OUT_HOME="${HOME}/${OUT_SUBDIR}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_ls_paired_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK/out"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

TYPED_ARGS=()
for spec in ${TYPED}; do
    cohort="${spec%%=*}"
    key="${spec#*=}"
    if [[ "$cohort" == "$spec" || -z "$cohort" || -z "$key" ]]; then
        echo "ERROR: TYPED entry '${spec}' is not COHORT=<key>" >&2
        exit 1
    fi
    echo "Staging ${cohort}: s3://${KOPAH_BUCKET}/${key}"
    s5cmd cp "s3://${KOPAH_BUCKET}/${key}" "$WORK/${cohort}_typed.h5ad"
    TYPED_ARGS+=(--typed "${cohort}=$WORK/${cohort}_typed.h5ad")
done
PAIR_ARGS=()
[[ -n "${PAIR:-}" ]] && PAIR_ARGS=(--pair "$PAIR")

apptainer exec \
    --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
    --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python -u "${PIPELINE_DIR}/python/lowsignal_by_donor_region.py" \
        "${TYPED_ARGS[@]}" "${PAIR_ARGS[@]}" \
        --output "$WORK/out/lowsignal_by_donor_region.csv"

echo "Uploading to Kopah (${OUT_SUBDIR})..."
s5cmd cp "$WORK/out/*" "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${OUT_SUBDIR}/"
mkdir -p "$OUT_HOME"
cp "$WORK"/out/* "$OUT_HOME/"
echo "Done: Low_signal by donor x region in ${OUT_SUBDIR}/ and ${OUT_HOME}/"
