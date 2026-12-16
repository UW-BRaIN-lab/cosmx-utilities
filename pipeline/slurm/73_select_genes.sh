#!/bin/bash
# InSituType 6k-panel gene selection (FAQ union) — the CHEAP tuning step before the anchor
# re-fit. Computes per-gene means over the stage-4a anchor + the reference, retains genes
# that are above background OR moderate-to-high in >=1 profile, and writes kept_genes.txt.
# Sweep BG_MULT / REF_QUANTILE until the union lands in the 3000-5000 band (see summary).
#
# GENE_SELECT_SUBDIR (default gene_selection) is where the four outputs land under
# STAGE4_DIR. Stage 73 overwrites kept_genes.txt unconditionally, which is fine when there
# is one gene set in play and a trap once you are sweeping: a MIN_DETECTION run destroyed
# the canonical 3436-gene list of the retina refit. Give every sweep its own subdir and
# leave the canonical one alone.
#
# MIN_DETECTION (default 0 = off, the original union) additionally requires a criterion-2
# gene to be seen in THIS tissue, as a multiple of the same background rate BG_MULT uses.
# Band membership is not the only thing that matters: the retina refit kept 3436 genes, in
# band, and 2151 of them were reference-informative but background-dominated here, which
# deflated every cosine enough that 16 of 36 types won too few pinned cells and were dropped
# from the platform-effect estimation. Set MIN_DETECTION BELOW BG_MULT; at or above it the
# union collapses to criterion 1 and the script warns.
#
# Submit (reads the same anchor_input.h5 as 72):  sbatch pipeline/slurm/73_select_genes.sh
# Then feed kept_genes.txt to 74_choose_k.sh (K-sweep) and the anchor re-fit.
#
# Required env (pipeline/.env): KOPAH_*, APPTAINER_INSITUTYPE.

#SBATCH --job-name=cosmx-gene-select
# Pure column-means over the anchor — CPU-only, small and fast. ckpt is fine (short job).
#SBATCH --account=glioblastoma
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=pipeline/logs/gene_select_%j.out
#SBATCH --error=pipeline/logs/gene_select_%j.err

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

STAGE4="${STAGE4_DIR:-stage4_anchor}"
REFERENCE_BASENAME="${REFERENCE_BASENAME:-gbmap_level4_panel.csv}"
# Kopah key (under ${KOPAH_PREFIX}/) of the counts HDF5 to read. Defaults to the
# full-cohort anchor. A study with no anchor stage points it at the plain stage-4a
# input instead — same schema, so read_anchor_h5() handles both:
#   INPUT_KEY=stage4/insitutype_input.h5
INPUT_KEY="${INPUT_KEY:-${STAGE4}/anchor/anchor_input.h5}"
: "${APPTAINER_INSITUTYPE:?must be set in pipeline/.env}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_gene_select_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Staging counts input (${INPUT_KEY}) + reference from Kopah..."
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${INPUT_KEY}" \
    "$WORK/anchor_input.h5"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/reference/${REFERENCE_BASENAME}" \
    "$WORK/reference.csv"

apptainer exec \
    --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" \
    --bind "${WORK}:${WORK}" \
    "$APPTAINER_INSITUTYPE" \
    Rscript "${PIPELINE_DIR}/R/select_informative_genes.R" \
        --input "$WORK/anchor_input.h5" \
        --reference "$WORK/reference.csv" \
        --out-dir "$WORK/${GENE_SELECT_SUBDIR:-gene_selection}" \
        --bg-mult "${BG_MULT:-3}" \
        --ref-quantile "${REF_QUANTILE:-0.5}" \
        --min-detection "${MIN_DETECTION:-0}" \
        --target-min "${TARGET_MIN:-3000}" \
        --target-max "${TARGET_MAX:-5000}" \
        --max-cells "${GENE_SELECT_MAX_CELLS:-500000}"

echo "Uploading gene-selection outputs to Kopah (${STAGE4}/${GENE_SELECT_SUBDIR:-gene_selection})..."
for f in kept_genes.txt excluded_genes.csv gene_selection.csv gene_selection_summary.txt; do
    s5cmd cp "$WORK/${GENE_SELECT_SUBDIR:-gene_selection}/$f" \
        "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${STAGE4}/${GENE_SELECT_SUBDIR:-gene_selection}/$f"
done

echo "=== gene selection summary ==="
cat "$WORK/gene_selection/gene_selection_summary.txt"
echo "Done: gene selection."
