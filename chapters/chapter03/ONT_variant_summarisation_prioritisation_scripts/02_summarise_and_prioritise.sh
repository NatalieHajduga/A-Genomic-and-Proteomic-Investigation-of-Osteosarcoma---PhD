#!/usr/bin/env bash
# Summarise completed MG63_P5 outputs and generate provisional review tables.
# Inputs are read-only. Existing result directories are retained.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_summary_paths.sh"
[[ -x "$PYTHON" ]] || { printf 'Python executable missing: %s\n' "$PYTHON" >&2; exit 1; }
"$PYTHON" "$SCRIPT_DIR/variant_review.py" \
  --sample "$SAMPLE" --ont "$ONT" --criteria "$CRITERIA" --output "$SUMMARY_OUTPUT"

