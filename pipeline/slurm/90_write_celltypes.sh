#!/bin/bash
# Stage 4c: write InSituType cell types back into the clustered cohort AnnData.
# CPU only; the rapids-singlecell SIF already carries anndata/scipy/h5py/scanpy.
#
# Submit:
#   sbatch pipeline/slurm/90_write_celltypes.sh
#
# Produces stage4/cosmx_typed.h5ad (cosmx_clustered + obs cell_type/insitutype_prob)
#
# Also writes back an InSituTree typing -- concat_typing_results.py emits the same
# /cell_id,/cell_type,/prob schema, so no code change is needed, only names that do not
# collide with the InSituType run's:
#   RESULT_BASENAME=insitutree_result.h5 TYPED_BASENAME=cosmx_typed_tree.h5ad \
#       QC_SUBDIR=qc_plots_tree sbatch pipeline/slurm/90_write_celltypes.sh
# and a UMAP-by-cell_type QC plot. To render the marker heatmap BY CELL TYPE afterwards:
#   STAGE3_DIR=stage4 GROUP_KEY=cell_type CLUSTERED_BASENAME=cosmx_typed.h5ad \
#       sbatch pipeline/slurm/50_marker_heatmap.sh
#
# A slide typed on its own, without stage 3b/3c, writes back onto its stage-3a file instead
# (no leiden or UMAP; OPC_LABELS is refused):
#   STAGE3_DIR=stage3_7706a7 CLUSTERED_BASENAME=combined_qc.h5ad sbatch pipeline/slurm/90_write_celltypes.sh
#
# Optional env, for a typed AnnData that can be handed to someone else (see write_celltypes.py):
#   LABEL_MAPS   space-separated NAME=repo-relative-CSV; adds obs cell_type_<NAME> (e.g. v5=...rename.csv)
#   ANNOTATIONS  repo-relative FOV table; adds case_broad, case_group, sorl1_mutation to obs
#   OPC_LABELS   comma-separated OPC label(s); adds obs opc_confident
#
# Required env (from pipeline/.env):
#   KOPAH_ENDPOINT_URL, KOPAH_BUCKET, KOPAH_PREFIX,
#   KOPAH_ACCESS_KEY_ID, KOPAH_SECRET_ACCESS_KEY,
#   APPTAINER_RSC (the rapids-singlecell SIF; CPU use, no --nv).

#SBATCH --job-name=cosmx-write-celltypes
# glioblastoma has no dedicated CPU node -> ckpt (free, preemptible). --requeue
# restarts on preemption; the stage is idempotent (re-writes cosmx_typed.h5ad).
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --output=pipeline/logs/write_celltypes_%j.out
#SBATCH --error=pipeline/logs/write_celltypes_%j.err

set -euo pipefail

# Compute nodes don't expose apptainer/s5cmd on PATH by default (see stage scripts).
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

# Read the clustered (or, for an unclustered slide, the 3a) AnnData from the stage-3 dir;
# write the typed AnnData under the stage-4 dir.
STAGE3="${STAGE3_DIR:-stage3}"
STAGE4="${STAGE4_DIR:-stage4}"
# Which typing result to write back. Defaults to the InSituType result; an InSituTree run
# (STAGE4_DIR=stage4_insitutree) overrides RESULT_BASENAME=insitutree_result.h5. Both h5s
# carry the same /cell_id, /cell_type, /prob datasets write_celltypes.py expects.
RESULT_BASENAME="${RESULT_BASENAME:-insitutype_result.h5}"
# The InSituTree calls are a SECOND typing of the same cells, so they must not land on
# the InSituType run's file. Name the output and the QC sub-dir per typing.
TYPED_BASENAME="${TYPED_BASENAME:-cosmx_typed.h5ad}"
CLUSTERED_BASENAME="${CLUSTERED_BASENAME:-cosmx_clustered.h5ad}"
QC_SUBDIR="${QC_SUBDIR:-qc_plots}"

: "${APPTAINER_RSC:?must be set in pipeline/.env}"

REPO_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
EXTRA_ARGS=()
for spec in ${LABEL_MAPS:-}; do
    EXTRA_ARGS+=(--label-map "${spec%%=*}=${REPO_DIR}/${spec#*=}")
done
[[ -n "${ANNOTATIONS:-}" ]] && EXTRA_ARGS+=(--annotations "${REPO_DIR}/${ANNOTATIONS}")
[[ -n "${OPC_LABELS:-}" ]] && EXTRA_ARGS+=(--opc-labels "${OPC_LABELS}")

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_write_celltypes_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK/qc_plots"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging ${STAGE3}/${CLUSTERED_BASENAME} + typing result (${RESULT_BASENAME}) from Kopah..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE3}/${CLUSTERED_BASENAME}" \
    "$WORK/cosmx_clustered.h5ad"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${RESULT_BASENAME}" \
    "$WORK/typing_result.h5"

apptainer exec \
    --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
    --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python -u "${PIPELINE_DIR}/python/write_celltypes.py" \
        --clustered-h5ad "$WORK/cosmx_clustered.h5ad" \
        --insitutype-h5 "$WORK/typing_result.h5" \
        --output "$WORK/${TYPED_BASENAME}" \
        --qc-plots-dir "$WORK/qc_plots" \
        "${EXTRA_ARGS[@]}"

echo "Uploading typed AnnData + QC plot to s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/ ..."
s5cmd cp "$WORK/${TYPED_BASENAME}" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${TYPED_BASENAME}"
s5cmd cp "$WORK/qc_plots/*" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${QC_SUBDIR}/" \
    || echo "WARN: no QC plots to upload"

echo "Done: stage 4c"
