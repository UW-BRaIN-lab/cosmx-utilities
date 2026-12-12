#!/bin/bash
# Stage 3a: concatenate per-slide .h5ad, apply per-cell QC, emit the scPearsonPCA
# input (combined_qc.h5ad + cells.csv). Single big-memory CPU job.
#
# Submit:
#   sbatch pipeline/slurm/20_concat_qc.sh
# Chains into stage 3b:
#   jid=$(sbatch --parsable pipeline/slurm/20_concat_qc.sh)
#   sbatch --dependency=afterok:$jid pipeline/slurm/30_pearson_pca.sh
#
# Required env (from pipeline/.env):
#   KOPAH_ENDPOINT_URL, KOPAH_BUCKET, KOPAH_PREFIX,
#   KOPAH_ACCESS_KEY_ID, KOPAH_SECRET_ACCESS_KEY,
#   APPTAINER_RSC (the rapids-singlecell SIF also carries anndata/scipy for this
#                  CPU-only step).

#SBATCH --job-name=cosmx-concat-qc
# glioblastoma has no dedicated CPU node → ckpt (free, preemptible). --requeue
# restarts on preemption; the stage is idempotent (re-writes its outputs).
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=300G
#SBATCH --time=04:00:00
#SBATCH --output=pipeline/logs/concat_qc_%j.out
#SBATCH --error=pipeline/logs/concat_qc_%j.err

# --mem is generous: concatenating the all-probe cohort holds it in RAM. ckpt
# pools cluster-wide nodes including large-memory ones, so 300G is schedulable
# (it may queue for a big node). Lower it if the cohort is small and you want a
# faster start.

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

# Kopah sub-prefix for Stage 3 outputs. Override (e.g. STAGE3_DIR=stage3_q100)
# to write a parallel run without clobbering the default `stage3/` results.
STAGE3="${STAGE3_DIR:-stage3}"

: "${APPTAINER_RSC:?must be set in pipeline/.env}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_concat_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK/anndata" "$WORK/out"
trap 'rm -rf "$WORK"' EXIT

# s5cmd reads AWS_ACCESS_KEY_ID / AWS_SECRET_ACCESS_KEY / S3_ENDPOINT_URL from env.
export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging per-slide AnnDatas from Kopah..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/anndata/*.h5ad" "$WORK/anndata/"

OUT_PREFIX="$WORK/out/combined_qc"

# Cohort filter. Defaults to the Wenyu (Donor,Block) table; set COHORT= empty in
# .env to disable it and keep ALL co-mounted donors (the full-cohort run). Use
# ${COHORT-...} (single dash) so an explicit empty value is preserved rather than
# replaced by the default, then omit the flag entirely — concat_qc_anndata.py only
# filters when --cohort is given (passing --cohort "" would parse to Path('.')).
COHORT_PATH="${COHORT-${PIPELINE_DIR}/cohort_wenyu.csv}"
COHORT_ARG=()
if [[ -n "$COHORT_PATH" ]]; then
    COHORT_ARG=(--cohort "$COHORT_PATH")
else
    echo "Cohort filter DISABLED (COHORT empty): keeping all co-mounted donors."
fi

# PCA batch split. Surgical specimens are the same patients as some postmortem tissue
# but carry their own batch effect, so their cells get '<Case>_Surgical' rather than
# sharing the patient's batch. On by default; a study with no such Region is unaffected.
# Set SPLIT_BATCH_REGIONS= empty to turn it off.
apptainer exec \
    --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
    --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python "${PIPELINE_DIR}/python/concat_qc_anndata.py" \
        --anndata-dir "$WORK/anndata" \
        --output "$OUT_PREFIX" \
        --batch-col "${BATCH_COL:-Case}" \
        "${COHORT_ARG[@]}" \
        --n-hvg "${N_HVG:-2000}" \
        --min-gene-counts "${MIN_GENE_COUNTS:-50}" \
        --max-area "${MAX_AREA:-30000}" \
        --max-negprobe-prop "${MAX_NEGPROBE_PROP:-0.1}" \
        --exclude-regions "${EXCLUDE_REGIONS-}" \
        ${DROP_EXCLUDED_FOVS:+--drop-excluded-fovs} \
        --split-batch-regions "${SPLIT_BATCH_REGIONS-Surgical}"

echo "Uploading combined_qc artifacts to Kopah..."
# .h5ad: full all-probe record for stage 3c + downstream.
# .pca_input.h5: compact HVG counts + tc + per-batch gene frequency for stage 3b.
s5cmd cp "${OUT_PREFIX}.h5ad" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE3}/combined_qc.h5ad"
s5cmd cp "${OUT_PREFIX}.pca_input.h5" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE3}/combined_qc.pca_input.h5"

echo "Done: stage 3a"
