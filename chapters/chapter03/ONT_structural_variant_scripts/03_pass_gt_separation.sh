#!/usr/bin/env bash
# Separate VCF copies according to the recorded PASS and GT filter labels.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.5. The original Sniffles2 VCF remains unchanged.
# INPUT: Original compressed Sniffles2 VCF.
# OUTPUT: Plain-text PASS and GT VCFs with all original header lines.

set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_sv_paths.sh"
test -s "$VCF"
exec > "$LOGS/${SAMPLE}_ONT_sniffles2_PASS_GT_separation.log" 2>&1
trap 'status=$?; printf "VCF separation exit code: %s\n" "$status"' EXIT

# The FILTER column is used. FORMAT/GT is the genotype field and is not a selector.
# Every selected record is copied without altering coordinates, alleles or INFO.
# Other FILTER labels, if present in another sample, remain in the original VCF.
"$PYTHON" "$SCRIPT_DIR/sv_record_processing.py" separate \
  "$VCF" "$PASS_VCF" "$GT_VCF" "$SAMPLE"
ls -lh "$PASS_VCF" "$GT_VCF"
