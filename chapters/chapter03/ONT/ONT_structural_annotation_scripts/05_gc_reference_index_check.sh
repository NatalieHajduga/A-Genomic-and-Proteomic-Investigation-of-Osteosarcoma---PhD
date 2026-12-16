#!/usr/bin/env bash
# Optional index comparison for AnnotSV's own GC-content reference.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.6. This is not the minimap2 alignment reference FASTA.
# INPUT: AnnotSV GC-content FASTA and its existing .fai index.
# OUTPUT: Fresh comparison index and a comparison log; no index is replaced.

set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_annotation_paths.sh"
test -s "$GC_FASTA"
test -s "$GC_FASTA.fai"
if [ -e "$GC_CHECK_INDEX" ]; then
  printf 'Comparison index already exists: %s\n' "$GC_CHECK_INDEX" >&2
  exit 1
fi
exec > "$LOGS/${SAMPLE}_ONT_AnnotSV_GC_index_check.log" 2>&1
trap 'status=$?; printf "GC index check exit code: %s\n" "$status"' EXIT

# An independent index is generated without touching the existing index.
"$SAMTOOLS" faidx --fai-idx "$GC_CHECK_INDEX" "$GC_FASTA"
printf 'New index creation exit code: 0\n'
if cmp -s "$GC_FASTA.fai" "$GC_CHECK_INDEX"; then
  printf 'Index comparison: MATCH\n'
else
  printf 'Index comparison: DIFFERENT; the existing index was not replaced.\n' >&2
  exit 1
fi
