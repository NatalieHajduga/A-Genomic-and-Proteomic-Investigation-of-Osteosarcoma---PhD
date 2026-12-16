#!/usr/bin/env bash
# Shared annotation command used by the initial and corrected stages.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.6. Analytical options match the recorded annotation.
# INPUT: VCF path, output TSV path and log path supplied by a wrapper script.
# OUTPUT: AnnotSV TSV, exclusion report where produced, and the complete log.

set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_annotation_paths.sh"
if [ "$#" -ne 3 ]; then
  printf 'Three arguments are required: input VCF, output TSV, log.\n' >&2
  exit 1
fi
INPUT="$1"
OUTPUT="$2"
RUN_LOG="$3"
test -s "$INPUT"
test -d "$ANNOTATION_DATA/Annotations_Human"
for path in "$OUTPUT" "${OUTPUT%.tsv}.unannotated.tsv" "$RUN_LOG"; do
  if [ -e "$path" ]; then
    printf 'Existing annotation or log is retained: %s\n' "$path" >&2
    exit 1
  fi
done
exec > "$RUN_LOG" 2>&1
trap 'status=$?; printf "AnnotSV script exit code: %s\n" "$status"' EXIT

# Software versions and input filenames remain available in the run log.
VERSION="$("$ANNOTSV_BIN" -version)"
printf '%s\n' "$VERSION"
if [[ "$VERSION" != "AnnotSV 3.5.10"* ]]; then
  printf 'The documented AnnotSV version is 3.5.10.\n' >&2
  exit 1
fi
"$BEDTOOLS" --version
"$BCFTOOLS" --version
printf 'Annotation data directory: %s\n' "$ANNOTATION_DATA"
printf 'Input VCF: %s\n' "$INPUT"

# Both full and gene-level split annotations are produced using RefSeq.
# Candidate-gene filtering is disabled, all ranks including NA are retained,
# and no HPO terms are supplied. The original input INFO is retained.
"$ANNOTSV_BIN" \
  -SVinputFile "$INPUT" \
  -annotationsDir "$ANNOTATION_DATA" \
  -genomeBuild GRCh38 \
  -annotationMode both \
  -tx RefSeq \
  -SVminSize 50 \
  -SVinputInfo 1 \
  -candidateGenesFiltering 0 \
  -rankFiltering "1-5,NA" \
  -hpo "" \
  -bedtools "$BEDTOOLS" \
  -bcftools "$BCFTOOLS" \
  -outputDir "$(dirname -- "$OUTPUT")" \
  -outputFile "$(basename -- "$OUTPUT")" \
  -overwrite 0
test -s "$OUTPUT"
printf 'AnnotSV exit code: 0\n'
