#!/usr/bin/env bash
# Annotation of the reviewed input copy with the original analytical settings.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.6. The original and initial outputs are retained.
# INPUT: Reviewed annotation-only VCF copy.
# OUTPUT: Corrected AnnotSV TSV, exclusion report and run log.

set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_annotation_paths.sh"
bash "$SCRIPT_DIR/run_annotsv.sh" "$ANNOTATION_INPUT" "$CORRECTED_TSV" \
  "$LOGS/${SAMPLE}_ONT_sniffles2_PASS_AnnotSV_corrected.log"
