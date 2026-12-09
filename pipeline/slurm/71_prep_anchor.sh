#!/bin/bash
# Two-pass PASS 1 (4a-anchor): build the stratified anchor input from the clustered
# cohort AnnData. Needs a GPU: the anchor is stratified on PER-SLIDE Leiden clusters
# computed on the scPearsonPCA embedding via rapids-singlecell (same idiom as stage 3c
# 40_cluster.sh). Single L40S is sufficient — each slide's embedding is small.
#
# Submit:  sbatch pipeline/slurm/71_prep_anchor.sh
# Chain:   jid=$(sbatch --parsable pipeline/slurm/71_prep_anchor.sh)
#          sbatch --dependency=afterok:$jid pipeline/slurm/72_anchor_typing.sh
#
# Tune the anchor size with CAP_PER_STRATUM (cells per slide x cluster stratum); tune
# the per-slide clustering with RESOLUTION / N_NEIGHBORS.
#
# GEOSKETCH TEST (SAMPLE_MODE=geosketch): draw the anchor with InSituType's own geometric
# sketch instead, the way insitutype() draws its phase subsets:
#   1. export_embedding.py      the first N_PCS (default 20) scPearsonPCA PCs  -> embedding.h5
#   2. geosketch_plaids.R       InSituType::geoSketch_get_plaid, target N_PLAIDS (default 10000,
#                               insitutype()'s n_benchmark_cells) -> plaids.csv (cell_id, plaid)
#   3. prep_insitutype_anchor   draw N_CELLS with probability 1 / plaid size
# N_CELLS defaults to the size of the current anchor (${REFERENCE_ANCHOR_DIR}/anchor/
# anchor_cells.csv). Output goes to its own stage dir (default stage4_anchor_geosketch; the job
# refuses to write over the reference anchor), and is compared with the reference anchor cluster
# by cluster (compare_anchor_cohorts.py -> ${STAGE4}/anchor/compare/). The log's "cells per
# plaid" line says how coarse the plaids came out (1 cell per plaid = a random draw). Fit it with
# 72 and match it with 72b:
#   jid=$(SAMPLE_MODE=geosketch sbatch --parsable pipeline/slurm/71_prep_anchor.sh)
# Required env (pipeline/.env): KOPAH_*, APPTAINER_RSC (run with --nv); geosketch also needs
# APPTAINER_INSITUTYPE.

#SBATCH --job-name=cosmx-prep-anchor
#SBATCH --account=glioblastoma
#SBATCH --partition=gpu-l40s
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --gpus-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --time=06:00:00
#SBATCH --output=pipeline/logs/prep_anchor_%j.out
#SBATCH --error=pipeline/logs/prep_anchor_%j.err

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
SAMPLE_MODE="${SAMPLE_MODE:-stratified}"
# The anchor the current reference was fitted on; a geosketch test is sized and compared to it.
REFERENCE_ANCHOR_DIR="${REFERENCE_ANCHOR_DIR:-stage4_anchor}"
# Isolate the reference-rebuild outputs under their own stage dir (anchor input + fit).
if [[ "$SAMPLE_MODE" == "geosketch" ]]; then
    STAGE4="${STAGE4_DIR:-stage4_anchor_geosketch}"
    if [[ "$STAGE4" == "$REFERENCE_ANCHOR_DIR" ]]; then
        echo "ERROR: STAGE4_DIR=${STAGE4} would overwrite the reference anchor" >&2
        exit 1
    fi
else
    STAGE4="${STAGE4_DIR:-stage4_anchor}"
fi
CLUSTERED="${CLUSTERED_BASENAME:-cosmx_clustered.h5ad}"

: "${APPTAINER_RSC:?must be set in pipeline/.env}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_prep_anchor_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging ${CLUSTERED} from Kopah..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE3}/${CLUSTERED}" \
    "$WORK/${CLUSTERED}"

SAMPLE_ARGS=(--sample-mode "$SAMPLE_MODE")
if [[ "$SAMPLE_MODE" == "geosketch" ]]; then
    s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${REFERENCE_ANCHOR_DIR}/anchor/anchor_cells.csv" \
        "$WORK/reference_anchor_cells.csv"
    N_CELLS="${N_CELLS:-$(( $(wc -l < "$WORK/reference_anchor_cells.csv") - 1 ))}"
    echo "Geosketch anchor of ${N_CELLS} cells (reference anchor: ${REFERENCE_ANCHOR_DIR})"
    : "${APPTAINER_INSITUTYPE:?must be set in pipeline/.env for SAMPLE_MODE=geosketch}"

    apptainer exec \
        --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
        --bind "${WORK}:${WORK}" \
        "$APPTAINER_RSC" \
        python -u "${PIPELINE_DIR}/python/export_embedding.py" \
            --h5ad "$WORK/${CLUSTERED}" \
            --output "$WORK/embedding.h5" \
            --n-pcs "${N_PCS:-20}"
    apptainer exec \
        --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
        --bind "${WORK}:${WORK}" \
        "$APPTAINER_INSITUTYPE" \
        Rscript "${PIPELINE_DIR}/R/geosketch_plaids.R" \
            "$WORK/embedding.h5" "$WORK/plaids.csv" "${N_PLAIDS:-10000}" "${N_PCS:-20}"
    s5cmd cp "$WORK/plaids.csv" \
        "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/anchor/plaids.csv"
    SAMPLE_ARGS+=(--n-cells "$N_CELLS" --plaids-csv "$WORK/plaids.csv")
fi

apptainer exec --nv \
    --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
    --bind "${WORK}:${WORK}" \
    "$APPTAINER_RSC" \
    python -u "${PIPELINE_DIR}/python/prep_insitutype_anchor.py" \
        "${SAMPLE_ARGS[@]}" \
        --clustered-h5ad "$WORK/${CLUSTERED}" \
        --output "$WORK/anchor_input.h5" \
        --cluster-mode "${CLUSTER_MODE:-per-slide}" \
        --resolution "${RESOLUTION:-1.2}" \
        --n-neighbors "${N_NEIGHBORS:-15}" \
        --cluster-key "${CLUSTER_KEY:-leiden}" \
        --slide-key "${SLIDE_KEY:-slide_id}" \
        --cap-per-stratum "${CAP_PER_STRATUM:-2000}" \
        --seed "${SEED:-0}"

echo "Uploading anchor input to Kopah..."
s5cmd cp "$WORK/anchor_input.h5" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/anchor/anchor_input.h5"
s5cmd cp "$WORK/anchor_cells.csv" \
    "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/anchor/anchor_cells.csv"

if [[ "$SAMPLE_MODE" == "geosketch" ]]; then
    apptainer exec \
        --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
        --bind "${WORK}:${WORK}" \
        "$APPTAINER_RSC" \
        python -u "${PIPELINE_DIR}/python/compare_anchor_cohorts.py" \
            --clustered-h5ad "$WORK/${CLUSTERED}" \
            --reference-anchor-cells "$WORK/reference_anchor_cells.csv" \
            --test-anchor-cells "$WORK/anchor_cells.csv" \
            --output-dir "$WORK/compare"
    s5cmd cp "$WORK/compare/*" \
        "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/anchor/compare/"
fi

echo "Done: PASS 1 anchor input (${SAMPLE_MODE}) -> ${STAGE4}."
