#!/bin/bash
# Tests for slurm/_load_env.sh. Run directly:
#     bash pipeline/slurm/tests/test_load_env.sh
#
# The two behaviours under test are the two ways the loader has gone wrong in production,
# so each has a named case: a protected name must not be overridable from the ambient
# shell (the retina worktree ran against the GBM prefix), and no VALUE may ever be printed
# (job logs on a shared filesystem carried live secret keys).
#
# Neither protection exists in a stage that loads .env itself, so the last case fails if
# any stage does. 75q, 82 and 83 kept a bare `set -a; source .env; set +a` until
# 2026-12-21, long after every other stage had moved to the loader.

set -uo pipefail

SLURM_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LOADER="${SLURM_DIR}/_load_env.sh"
FAILURES=0

# A line that turns on allexport, or that sources a .env file directly. Either one means a
# stage is loading .env without the loader's protections.
BARE_LOADER_PATTERN='(^|[;&|[:space:]])set[[:space:]]+(-a|-o[[:space:]]+allexport)([;[:space:]]|$)|(^|[;&|[:space:]])(source|\.)[[:space:]]+[^;]*\.env([^A-Za-z0-9_]|$)'

# Each case gets its own PIPELINE_DIR so one case's .env cannot leak into another.
make_pipeline_dir() {
    local dir
    dir="$(mktemp -d)"
    mkdir -p "${dir}/slurm"
    cp "$LOADER" "${dir}/slurm/_load_env.sh"
    cat > "${dir}/.env" <<'ENV'
KOPAH_PREFIX=cosmx-retina
KOPAH_SECRET_ACCESS_KEY=env-file-secret
KEEP_GENES=3390
REFERENCE_BASENAME=from_env.csv
ENV
    echo "$dir"
}

# Runs the loader with the given `NAME=value` assignments exported first, as sbatch's
# --export=ALL does, and echoes the resulting values of the names asked for.
run_loader() {
    local pipeline_dir="$1"; shift
    local assignments="$1"; shift
    env -i PATH="$PATH" HOME="$HOME" bash -c "
        ${assignments}
        PIPELINE_DIR='${pipeline_dir}'
        source '${pipeline_dir}/slurm/_load_env.sh'
        for name in $*; do printf '%s=%s\n' \"\$name\" \"\${!name-<unset>}\"; done
    " 2>&1
}

check() {
    local name="$1" expected="$2" actual="$3"
    if [[ "$actual" == *"$expected"* ]]; then
        echo "  PASS  ${name}"
    else
        echo "  FAIL  ${name}"
        echo "        expected to find: ${expected}"
        echo "        in output:"
        sed 's/^/          /' <<< "$actual"
        FAILURES=$((FAILURES + 1))
    fi
}

refute() {
    local name="$1" forbidden="$2" actual="$3"
    if [[ "$actual" != *"$forbidden"* ]]; then
        echo "  PASS  ${name}"
    else
        echo "  FAIL  ${name}"
        echo "        output must NOT contain: ${forbidden}"
        echo "        in output:"
        sed 's/^/          /' <<< "$actual"
        FAILURES=$((FAILURES + 1))
    fi
}

# Prints `stage.sh:line:text` for each line, in the given directory's stages, that loads
# .env without the loader. Comment lines are skipped: the loader's own header quotes the
# bare form, and a stage may say why it does not use it.
find_bare_loaders() {
    local slurm_dir="$1" stage
    for stage in "$slurm_dir"/*.sh; do
        [[ "$(basename "$stage")" == "_load_env.sh" ]] && continue
        grep -nE "$BARE_LOADER_PATTERN" "$stage" \
            | grep -vE '^[0-9]+:[[:space:]]*#' \
            | sed "s|^|$(basename "$stage"):|"
    done
}

echo "An inherited KOPAH_PREFIX must lose to .env"
DIR="$(make_pipeline_dir)"
OUT="$(run_loader "$DIR" "export KOPAH_PREFIX=cosmx-gbm" KOPAH_PREFIX)"
check "the study's own prefix wins" "KOPAH_PREFIX=cosmx-retina" "$OUT"
check "and the override is announced" "ignoring inherited KOPAH_PREFIX" "$OUT"
check "every run records the prefix it used" "Using KOPAH_PREFIX=cosmx-retina" "$OUT"
rm -rf "$DIR"

echo "A per-run knob must still override .env"
DIR="$(make_pipeline_dir)"
OUT="$(run_loader "$DIR" "export KEEP_GENES=1200; export REFERENCE_BASENAME=tree.csv" \
    KEEP_GENES REFERENCE_BASENAME)"
check "KEEP_GENES overrides" "KEEP_GENES=1200" "$OUT"
check "REFERENCE_BASENAME overrides" "REFERENCE_BASENAME=tree.csv" "$OUT"
check "the names are listed" "Overrides kept over .env:" "$OUT"
rm -rf "$DIR"

echo "An override to EMPTY is deliberate and must not be refilled"
DIR="$(make_pipeline_dir)"
OUT="$(run_loader "$DIR" "export KEEP_GENES=" KEEP_GENES)"
check "KEEP_GENES stays empty" "KEEP_GENES=" "$OUT"
refute "it is not refilled from .env" "KEEP_GENES=3390" "$OUT"
rm -rf "$DIR"

echo "No VALUE may ever be printed"
DIR="$(make_pipeline_dir)"
OUT="$(run_loader "$DIR" \
    "export KOPAH_SECRET_ACCESS_KEY=live-secret-from-the-login-shell; export KEEP_GENES=1200" \
    KEEP_GENES)"
refute "not the inherited secret" "live-secret-from-the-login-shell" "$OUT"
refute "not the .env secret" "env-file-secret" "$OUT"
check "only the name" "Overrides kept over .env: KEEP_GENES" "$OUT"
# A value cannot leak without an '=' on the loader's own line, whatever the name is.
ANNOUNCED="$(grep '^Overrides kept over .env:' <<< "$OUT")"
refute "the announcement carries no values at all" "=" "${ANNOUNCED#Overrides kept over .env:}"
rm -rf "$DIR"

echo "A missing .env is fatal, not silent"
DIR="$(mktemp -d)"
mkdir -p "${DIR}/slurm"
cp "$LOADER" "${DIR}/slurm/_load_env.sh"
OUT="$(run_loader "$DIR" "true" KOPAH_PREFIX)"
STATUS=$?
check "it says which file is missing" "no such env file" "$OUT"
if (( STATUS != 0 )); then
    echo "  PASS  and exits non-zero"
else
    echo "  FAIL  and exits non-zero (got ${STATUS})"
    FAILURES=$((FAILURES + 1))
fi
rm -rf "$DIR"

# The detector is checked against stages written to fail, so the scan of the real stages
# below cannot pass merely because the pattern matches nothing.
echo "The bare-loader detector flags every bare form and nothing else"
DIR="$(mktemp -d)"
cp "$LOADER" "${DIR}/_load_env.sh"
cat > "${DIR}/uses_loader.sh" <<'STAGE'
# Never a bare `set -a; source .env; set +a` here; see slurm/_load_env.sh.
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/slurm/_load_env.sh"
STAGE
cat > "${DIR}/bare_block.sh" <<'STAGE'
set -a
# shellcheck disable=SC1091
source "${PIPELINE_DIR}/.env"
set +a
STAGE
cat > "${DIR}/bare_one_line.sh" <<'STAGE'
set -a; . "$PIPELINE_DIR/.env"; set +a
STAGE
cat > "${DIR}/allexport.sh" <<'STAGE'
set -o allexport
STAGE
OUT="$(find_bare_loaders "$DIR")"
check "set -a on its own line" "bare_block.sh:1:" "$OUT"
check "source of .env" "bare_block.sh:3:" "$OUT"
check "the one-line form, with '.' for source" "bare_one_line.sh:1:" "$OUT"
check "set -o allexport" "allexport.sh:1:" "$OUT"
refute "set +a alone is not a load" "bare_block.sh:4:" "$OUT"
refute "not a stage that sources the loader, nor its comment" "uses_loader.sh" "$OUT"
refute "not the loader itself" "_load_env.sh:" "$OUT"
rm -rf "$DIR"

echo "Every stage loads .env through slurm/_load_env.sh"
STAGE_COUNT=$(ls "$SLURM_DIR"/*.sh 2>/dev/null | grep -vc '/_load_env\.sh$')
OUT="$(find_bare_loaders "$SLURM_DIR")"
if (( STAGE_COUNT == 0 )); then
    echo "  FAIL  no stages in ${SLURM_DIR} -- the test is looking in the wrong place"
    FAILURES=$((FAILURES + 1))
elif [[ -z "$OUT" ]]; then
    echo "  PASS  none of ${STAGE_COUNT} stages loads .env itself"
else
    echo "  FAIL  these stages load .env without the loader's protections:"
    sed 's/^/          /' <<< "$OUT"
    echo "        Replace the block with: source \"\${PIPELINE_DIR}/slurm/_load_env.sh\""
    FAILURES=$((FAILURES + 1))
fi

echo
if (( FAILURES )); then
    echo "${FAILURES} failure(s)"
    exit 1
fi
echo "all cases pass"
