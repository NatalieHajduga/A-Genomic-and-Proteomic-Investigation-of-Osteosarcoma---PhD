#!/usr/bin/env bash
# New downstream comparison analysis. Existing ONT calling scripts are unchanged.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
: "${SAMPLE:?Set SAMPLE to MG63_P5, U2OS_P9, Saos2_P17 or HOS_P5.}"
ONT="${ONT:-$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont}"
PYTHON="${PYTHON:-$HOME/miniconda3/bin/python}"
[[ -x "$PYTHON" ]] || { printf 'Python executable missing: %s\n' "$PYTHON" >&2; exit 1; }
exec "$PYTHON" "$SCRIPT_DIR/filter_ont_candidates.py" \
  --sample "$SAMPLE" --ont "$ONT" \
  --output "${FILTER_OUTPUT:-$ONT/summaries/${SAMPLE}_ONT_restricted_small_variants}" \
  "$@"
