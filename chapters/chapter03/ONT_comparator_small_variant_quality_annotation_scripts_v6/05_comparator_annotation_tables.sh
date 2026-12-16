#!/usr/bin/env bash
# COMPARATOR PACKAGE 5.0. Streaming annotation reconciliation and table export.
# Inputs are the completed comparator VEP v4 outputs and linked source catalogue.
# Separate compressed tables retain all consequences and one preferred entry.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_comparator_paths.sh"
trap 'status=$?; printf "Comparator annotation tables script exit code: %s\n" "$status"' EXIT
"$PYTHON" "$SCRIPT_DIR/comparator_tables.py"
