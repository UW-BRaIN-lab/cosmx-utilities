#!/bin/bash
# No stage may assign a .env knob BEFORE it sources slurm/_load_env.sh.
#
# The guard keeps any knob that is already set when it loads, on the understanding that the
# caller set it with `VAR=... sbatch`. A stage that assigns its own default first therefore
# hands the guard that default as if it were a caller override, and .env can never win. It
# fails loudly only if the default happens to point at something missing: 10_flatfiles_to_
# anndata.sh defaulted MANIFEST to manifest.csv above the guard, so the retina study could
# not reach manifest_retina.csv, and a GBM checkout would have used the wrong manifest in
# silence (job 44055712, 2026-12-11).
#
#   bash pipeline/slurm/tests/test_env_guard_ordering.sh

set -uo pipefail
SLURM_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# These locate the guard itself, so they must precede it. Neither is a .env knob.
ALLOWED='^(PIPELINE_DIR|REPO_DIR)='

failures=0
checked=0
for stage in "$SLURM_DIR"/*.sh; do
    guard_line=$(grep -n 'source "${PIPELINE_DIR}/slurm/_load_env.sh"' "$stage" | cut -d: -f1)
    [[ -z "$guard_line" ]] && continue
    checked=$((checked + 1))
    early=$(awk -v stop="$guard_line" \
        'NR < stop && /^[A-Z][A-Z0-9_]*="\$\{[A-Z]/ { print NR": "$0 }' "$stage" \
        | grep -Ev "[0-9]+: ${ALLOWED#^}")
    if [[ -n "$early" ]]; then
        echo "FAIL $(basename "$stage"): knob set before the guard at line ${guard_line}:"
        echo "$early" | sed 's/^/    /'
        echo "    Move it below the source line, or .env can never supply it."
        failures=$((failures + 1))
    fi
done

if (( checked == 0 )); then
    echo "FAIL: no stage sources the guard -- the test is looking in the wrong place"
    exit 1
fi
if (( failures )); then
    echo
    echo "$failures of $checked stages assign a knob before loading .env."
    exit 1
fi
echo "PASS: all $checked stages load .env before assigning any knob"
