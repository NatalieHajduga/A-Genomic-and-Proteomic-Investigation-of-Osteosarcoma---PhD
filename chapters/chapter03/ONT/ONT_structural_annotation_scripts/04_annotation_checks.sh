#!/usr/bin/env bash
# Reconciliation of original VCF IDs with annotation rows and exclusion reasons.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.6. Row counts are distinguished from unique calls.
# INPUT: Original PASS VCF, corrected TSV, exclusion report and correction plan.
# OUTPUT: QC summaries, missing-record table and correction-status table.

set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_annotation_paths.sh"
test -s "$PASS_VCF"
test -s "$CORRECTED_TSV"
test -f "$PLAN"
"$PYTHON" "$SCRIPT_DIR/annotation_records.py" check \
  "$PASS_VCF" "$CORRECTED_TSV" "$EXCLUSIONS" "$PLAN" "$CHECK_PREFIX" "$SAMPLE"
