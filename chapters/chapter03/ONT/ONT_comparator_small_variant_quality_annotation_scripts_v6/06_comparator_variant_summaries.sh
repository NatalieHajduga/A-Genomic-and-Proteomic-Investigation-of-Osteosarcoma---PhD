#!/usr/bin/env bash
# COMPARATOR PACKAGE 6.0. Descriptive summaries and exploratory coding subset.
# The criteria match the supplied cancer script; final prioritisation is separate.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_comparator_paths.sh"
trap 'status=$?; printf "Comparator variant summaries script exit code: %s\n" "$status"' EXIT
"$PYTHON" "$SCRIPT_DIR/comparator_summaries.py"
