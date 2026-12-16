#!/usr/bin/env bash
# Initial annotation of the original PASS calls.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.6. This diagnostic stage was followed by input review.
# INPUT: Original Sniffles2 PASS VCF.
# OUTPUT: Initial AnnotSV TSV and the associated exclusion report/log.

set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_annotation_paths.sh"
bash "$SCRIPT_DIR/run_annotsv.sh" "$PASS_VCF" "$INITIAL_TSV" \
  "$LOGS/${SAMPLE}_ONT_sniffles2_PASS_AnnotSV.log"
