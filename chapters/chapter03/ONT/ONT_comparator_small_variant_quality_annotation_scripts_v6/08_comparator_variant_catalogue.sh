#!/usr/bin/env bash
# Comparator final review catalogue. Earlier processing scripts are unchanged.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_comparator_paths.sh"
export COMPARATOR_REVIEW_OUTPUT="${COMPARATOR_REVIEW_OUTPUT:-$ONT/summaries/${SAMPLE}_ONT_comparator_variant_review}"
export COMPARATOR_REVIEW_CRITERIA="${COMPARATOR_REVIEW_CRITERIA:-$SCRIPT_DIR/comparator_review_criteria.json}"
export PYTHONUNBUFFERED=1
"$PYTHON" "$SCRIPT_DIR/comparator_variant_review.py"
