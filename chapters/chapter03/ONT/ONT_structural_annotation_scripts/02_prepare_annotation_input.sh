#!/usr/bin/env bash
# Reviewed representation changes for an annotation-only VCF copy.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.6. Its seven reviewed changes are specified by ID.
# INPUT: Original PASS VCF and the sample-specific reviewed correction plan.
# OUTPUT: AnnotSV input copy and a record-by-record change audit.

set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_annotation_paths.sh"
test -s "$PASS_VCF"
if [ ! -f "$PLAN" ]; then
  printf 'A reviewed correction plan is required for this sample: %s\n' "$PLAN" >&2
  exit 1
fi
"$PYTHON" "$SCRIPT_DIR/annotation_records.py" prepare \
  "$PASS_VCF" "$PLAN" "$ANNOTATION_INPUT" "$AUDIT" "$SAMPLE"
