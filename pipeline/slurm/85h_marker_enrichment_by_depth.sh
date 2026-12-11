#!/bin/bash
# Do shallow typed cells express their type's markers? (marker_enrichment_by_depth.py)
# Marker enrichment per cell type x depth bin for two typed cohorts, with Low_signal cells as
# the null — the expression-level companion to 85g's posterior check, since InSituType
# posteriors saturate near 1. Reads each cohort's cosmx_typed.h5ad (90) in row chunks; X is
# never loaded whole. CPU only.
#
# The cohorts can live under different KOPAH_PREFIXes, so each is named by its full key under
# the bucket; .env supplies only the credentials, the container and where the outputs go.
#
# Submit (surgical k27 typing vs the postmortem k27 run's tumour regions):
#   TYPED="surgical=<surgical prefix>/stage4_surgical_k27/cosmx_typed.h5ad \
#          postmortem=<postmortem prefix>/stage4_insitutree_k27/cosmx_typed.h5ad" \
#   PAIR=surgical:postmortem sbatch pipeline/slurm/85h_marker_enrichment_by_depth.sh
#
# Env knobs (KOPAH_*, APPTAINER_RSC from pipeline/.env):
#   TYPED       space-separated COHORT=<key of cosmx_typed.h5ad under KOPAH_BUCKET> (required)
#   PAIR        A:B — cohort A whole vs cohort B's tumour regions (required)
#   PROFILES    repo path of the reference profile CSV
#               (default pipeline/reference/insitutree_profiles_k27.csv)
#   SPLIT_SUFFIX  also summarise types ending in this suffix separately (default _denovo: the
#               k27 de-novo leaves, fitted on postmortem cells, vs the GBmap types; "" = no split)
#   OUT_SUBDIR  sub-dir under ${KOPAH_PREFIX} for the outputs (default marker_enrichment)
# Outputs go to ${KOPAH_PREFIX}/${OUT_SUBDIR}/ and are left in $HOME/${OUT_SUBDIR}/.

#SBATCH --job-name=cosmx-marker-depth
# glioblastoma has no dedicated CPU node -> ckpt (free, preemptible). --requeue restarts on
# preemption; the job is idempotent (re-writes its CSVs).
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=2
# obs of a ~7.5M-cell cohort plus one 200k-cell chunk of X at a time.
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --output=pipeline/logs/marker_depth_%j.out
#SBATCH --error=pipeline/logs/marker_depth_%j.err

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
REPO_DIR="$(dirname "$PIPELINE_DIR")"

# shellcheck disable=SC1091
source "${PIPELINE_DIR}/slurm/_load_env.sh"

: "${TYPED:?set TYPED to space-separated COHORT=<key of cosmx_typed.h5ad>}"
: "${PAIR:?set PAIR=A:B}"
: "${APPTAINER_RSC:?must be set in pipeline/.env}"
PROFILES="${REPO_DIR}/${PROFILES:-pipeline/reference/insitutree_profiles_k27.csv}"
[[ -f "$PROFILES" ]] || { echo "ERROR: no profile CSV at ${PROFILES}" >&2; exit 1; }
SPLIT_SUFFIX="${SPLIT_SUFFIX-_denovo}"
OUT_SUBDIR="${OUT_SUBDIR:-marker_enrichment}"
OUT_HOME="${HOME}/${OUT_SUBDIR}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_marker_depth_${SLURM_JOB_ID:-local}"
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

apptainer exec \
    --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
    --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python -u "${PIPELINE_DIR}/python/marker_enrichment_by_depth.py" \
        "${TYPED_ARGS[@]}" --pair "$PAIR" --profiles "$PROFILES" \
        --split-suffix "$SPLIT_SUFFIX" \
        --output "$WORK/out/marker_enrichment_by_depth.csv"

echo "Uploading to Kopah (${OUT_SUBDIR})..."
s5cmd cp "$WORK/out/*" "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${OUT_SUBDIR}/"
mkdir -p "$OUT_HOME"
cp "$WORK"/out/* "$OUT_HOME/"
echo "Done: marker enrichment by depth in ${OUT_SUBDIR}/ and ${OUT_HOME}/"
