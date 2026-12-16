#!/usr/bin/env bash
# COMPARATOR VERSION 2.0. Stage 02 behaviour remains unchanged from version 1.
# No additional quality, depth, allele fraction or population threshold is used.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_comparator_paths.sh"
trap 'status=$?; printf "Comparator QC script exit code: %s\n" "$status"' EXIT
"$PYTHON" "$SCRIPT_DIR/comparator_records.py" qc
