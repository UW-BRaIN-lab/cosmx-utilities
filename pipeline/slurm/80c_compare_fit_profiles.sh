#!/bin/bash
# Compare the PROFILES of several stage-80 fits. Four questions:
#   1. how each fit rescaled the reference;
#   2. what its de novo clusters are;
#   3. whether pinned cells would pick their pinned type on likelihood alone;
#   4. (with COUNTS_KEY) whether one platform correction per gene can serve a reference
#      merged from several atlases.
# See R/compare_fit_profiles.R.
#
# Built for the retina refit. 80b showed the oligodendrocytes the unanchored fit earned going
# to one de novo cluster in both anchored fits. Both clusters are mostly the unanchored fit's
# own `w`. This job asks:
#   - is `w` the cohort's oligodendrocytes?
#   - did the Oligodendrocyte profile lose its own programme between fits?
#   - is the pooled correction a compromise between atlases?
#
# Reads the full fit .rds files (each holds logliks) and, with COUNTS_KEY, the counts input.
# Expected to take under an hour.
#
# Submit (retina refit, three fits, with the per-atlas test). Pass REFERENCE_BASENAME
# explicitly: the retina .env names a different panel, and the tool refuses a reference
# that does not match the fits.
#   REFERENCE_BASENAME=retina_refit_panel.csv \
#     FITS="unanchored=stage4_refit/insitutype_result.rds|79b=stage4_refit_anchored/insitutype_result.rds|union=stage4_refit_union/insitutype_result.rds" \
#     COUNTS_KEY=stage4_refit/insitutype_input.h5 sbatch pipeline/slurm/80c_compare_fit_profiles.sh
#
# Env knobs (KOPAH_*, APPTAINER_INSITUTYPE from pipeline/.env):
#   FITS                label=key pairs separated by `|`; the first is the baseline (required)
#   REFERENCE_BASENAME  the panel the fits used, under ${KOPAH_PREFIX}/reference/ (required)
#   FOCUS               the named type to trace (default Oligodendrocyte)
#   COUNTS_KEY          counts HDF5 the fits read; enables section 4 (default: skip it)
#   ANCHORS_FROM        whose pinned cells section 4 measures (default: the last fit)
#   OUT_KEY             Kopah key for the outputs (default <dir of first fit>/fit_profiles_<labels>)

#SBATCH --job-name=cosmx-fit-profiles
#SBATCH --account=glioblastoma-ckpt
#SBATCH --partition=ckpt
#SBATCH --qos=ckpt
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=128G
#SBATCH --time=03:00:00
#SBATCH --output=pipeline/logs/fit_profiles_%j.out
#SBATCH --error=pipeline/logs/fit_profiles_%j.err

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

: "${FITS:?set FITS to label=key pairs separated by |, baseline first}"
: "${REFERENCE_BASENAME:?set REFERENCE_BASENAME to the panel the fits used}"
FOCUS="${FOCUS:-Oligodendrocyte}"
: "${APPTAINER_INSITUTYPE:?must be set in pipeline/.env}"

IFS='|' read -r -a FIT_SPECS <<< "$FITS"
FIT_LABELS=()
for spec in "${FIT_SPECS[@]}"; do
    [[ "$spec" == *=* ]] || { echo "ERROR: FITS entry is not label=key: $spec" >&2; exit 1; }
    FIT_LABELS+=("${spec%%=*}")
done
FIRST_KEY="${FIT_SPECS[0]#*=}"
OUT_KEY="${OUT_KEY:-$(dirname "$FIRST_KEY")/fit_profiles_$(IFS=_; echo "${FIT_LABELS[*]}")}"

WORK="${SLURM_TMPDIR:-/tmp}/cosmx_fit_profiles_${SLURM_JOB_ID:-local}"
mkdir -p "$WORK/out"
trap 'rm -rf "$WORK"' EXIT

export AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID"
export AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY"
export S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL"

echo "Using reference ${REFERENCE_BASENAME}; focus ${FOCUS}"
s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/reference/${REFERENCE_BASENAME}" \
    "$WORK/reference.csv"

FIT_ARGS=()
for spec in "${FIT_SPECS[@]}"; do
    label="${spec%%=*}"
    key="${spec#*=}"
    echo "Staging fit ${label} (${key})..."
    s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${key}" "$WORK/fit_${label}.rds"
    FIT_ARGS+=(--fit "${label}=$WORK/fit_${label}.rds")
done

COUNTS_ARGS=()
if [[ -n "${COUNTS_KEY:-}" ]]; then
    echo "Staging counts (${COUNTS_KEY}) for the per-atlas test..."
    s5cmd cp "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${COUNTS_KEY}" "$WORK/counts.h5"
    COUNTS_ARGS+=(--counts-h5 "$WORK/counts.h5")
    if [[ -n "${ANCHORS_FROM:-}" ]]; then
        COUNTS_ARGS+=(--anchors-from "$ANCHORS_FROM")
    fi
fi

apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" --bind "${WORK}:${WORK}" \
    "$APPTAINER_INSITUTYPE" \
    Rscript "${PIPELINE_DIR}/R/compare_fit_profiles.R" \
        "${FIT_ARGS[@]}" \
        --reference "$WORK/reference.csv" --focus "$FOCUS" \
        --output-dir "$WORK/out" \
        ${COUNTS_ARGS[@]+"${COUNTS_ARGS[@]}"}

echo "Uploading to Kopah (${OUT_KEY})..."
for f in "$WORK"/out/*.csv; do
    s5cmd cp "$f" "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/${OUT_KEY}/$(basename "$f")"
done

echo "Done: compare fit profiles. The report is printed above, so the log alone answers it."
