#!/bin/bash
# Union InSituType's OWN pinned cells with 79b's rank-based list, for the types it starved.
#
# WHY. Passing `anchors` to insitutype() REPLACES its selection, it does not add to it:
# updateReferenceProfiles() calls find_anchor_cells() only when anchors is NULL. So 79b's
# list, which names all 36 types, discarded InSituType's own cells for the 20 it was already
# calibrating and capped each at 500. Measured on the retina refit (job 44200798 vs 44104719):
#
#                     unanchored      79b-anchored
#   named calls          88,823    103,699  (17,640 of them the pinning, which is automatic)
#   named ON MERIT       88,823     86,059  -- 2,764 FEWER
#
# with the losses in exactly the types we cut back, each of which had held over a thousand:
#   Oligodendrocyte 4,130 -> 211 | HRCA_astrocyte 2,789 -> 654 | Excitatory neuron 2,003 -> 6
#   Allen_Astrocyte 1,653 -> 137 | Midget ganglion 1,772 -> 136
#
# This job keeps InSituType's choice wherever it made one and falls back to 79b's only for the
# types it dropped, so the re-fit asks "does calibrating the remaining types help" instead of
# "is our anchor rule better than InSituType's" -- the question 44200798 asked by accident,
# and lost.
#
# The native anchors are READ OFF the unanchored fit's $anchors, not recomputed: that vector
# is the selection insitutype() actually made, under the real thresholds on the real gene
# space. Point NATIVE_RDS at the UNANCHORED fit -- an anchored one carries the list it was
# given, and the job refuses it by name rather than quietly unioning a list with itself.
#
# Seconds on ckpt; it reads one RDS and one CSV. Feeds 80 via ANCHORS=<key>.
#
# Submit (retina refit):
#   STAGE4_DIR=stage4_refit NATIVE_RDS=stage4_refit/insitutype_result.rds \
#     sbatch pipeline/slurm/79d_union_anchors.sh
#
# Env knobs (KOPAH_*, APPTAINER_INSITUTYPE from pipeline/.env):
#   STAGE4_DIR      Kopah sub-dir for the outputs (default stage4)
#   NATIVE_RDS      the UNANCHORED fit, under ${KOPAH_PREFIX}/
#                   (default ${STAGE4}/insitutype_result.rds)
#   ANCHORS_SUBDIR  where 79b's anchors.csv and anchor_report.csv live (default anchors)
#   OUT_BASENAME    written beside them (default union_anchors.csv)

#SBATCH --job-name=cosmx-union-anchors
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --output=pipeline/logs/union_anchors_%j.out
#SBATCH --error=pipeline/logs/union_anchors_%j.err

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
NATIVE_RDS="${NATIVE_RDS:-${STAGE4}/insitutype_result.rds}"
ANCHORS_SUBDIR="${ANCHORS_SUBDIR:-anchors}"
OUT_BASENAME="${OUT_BASENAME:-union_anchors.csv}"

: "${APPTAINER_INSITUTYPE:?must be set in pipeline/.env}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_union_anchors_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging the unanchored fit (${NATIVE_RDS}) and 79b's list (${STAGE4}/${ANCHORS_SUBDIR})..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${NATIVE_RDS}" "$WORK/native.rds"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${ANCHORS_SUBDIR}/anchors.csv" \
    "$WORK/anchors.csv"
# Fetched unconditionally: 79b always writes it, and a suppressed-error existence test would
# report a CREDENTIALS failure as a missing file and then skip the coherence warning silently.
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${ANCHORS_SUBDIR}/anchor_report.csv" \
    "$WORK/anchor_report.csv"

apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" --bind "${WORK}:${WORK}" \
    "$APPTAINER_INSITUTYPE" \
    Rscript "${PIPELINE_DIR}/R/union_anchors.R" \
        --native-rds "$WORK/native.rds" \
        --fallback "$WORK/anchors.csv" \
        --fallback-report "$WORK/anchor_report.csv" \
        --out "$WORK/${OUT_BASENAME}"

echo "Uploading to Kopah (${STAGE4}/${ANCHORS_SUBDIR})..."
s5cmd cp "$WORK/${OUT_BASENAME}" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${ANCHORS_SUBDIR}/${OUT_BASENAME}"

echo "Done: union anchors."
echo "Pass it to 80 with ANCHORS=${STAGE4}/${ANCHORS_SUBDIR}/${OUT_BASENAME}"
