#!/usr/bin/env bash
# Convenience wrapper around `nextflow run`.
#
#   ./run.sh                          # use tools from the active environment
#   PROFILE=conda ./run.sh             # let Nextflow create per-task conda envs
#   PROFILE=test ./run.sh -stub-run    # smoke test of the wiring
#   ./run.sh -resume                  # extra arguments go to Nextflow
#
set -euo pipefail
cd "$(dirname "$0")"

if ! command -v nextflow >/dev/null 2>&1; then
    echo "nextflow not found. Activate the environment first:" >&2
    echo "  conda activate rnamod-ont" >&2
    exit 1
fi

args=()
if [[ -n "${PROFILE:-}" ]]; then
    args+=(-profile "${PROFILE}")
fi

exec nextflow run main.nf "${args[@]}" "$@"
