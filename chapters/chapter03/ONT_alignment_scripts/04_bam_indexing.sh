#!/usr/bin/env bash
# Indexing of the coordinate-sorted aligned BAM.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.3, Reference genome and read alignment.
#
# INPUT: The coordinate-sorted aligned BAM after its integrity checks.
# OUTPUT: BAI index and supporting index-access checks.
# The commands retain the reference, minimap2 preset and sorting settings
# recorded for the completed MG63_P5 alignment.

# The configuration is read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_alignment_paths.sh"

# Errors stop processing, including a failure in either part of a pipeline.
set -euo pipefail

# The BAM and executable must exist before indexing starts.
[[ -s "$ALIGNED" ]] || { printf 'Aligned BAM missing: %s\n' "$ALIGNED" >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { printf 'SAMtools executable not found.\n' >&2; exit 1; }

# The default SAMtools index format is BAI for this reference and BAM.
# An existing index is retained rather than overwritten.
if [[ -e "${ALIGNED}.bai" ]]; then
  printf 'Existing BAI index retained: %s\n' "${ALIGNED}.bai"
else
  if "$SAMTOOLS" index "$ALIGNED" \
    2> "$LOGS/${SAMPLE}_ONT_bam_indexing.log"; then
    printf 'BAM indexing exit code: 0\n'
  else
    STATUS=$?
    printf 'BAM indexing exit code: %s\n' "$STATUS" >&2
    exit "$STATUS"
  fi
fi
[[ -s "${ALIGNED}.bai" ]] || { printf 'BAI index missing or empty.\n' >&2; exit 1; }

# A small region query checks that the index supports genomic access.
# The count is only an access check; it is not a coverage estimate or new filter.
# This is a supporting reproduction check, not a separately recorded MG63 result.
"$SAMTOOLS" view -c "$ALIGNED" chr1:1-1000 \
  > "$QC/${SAMPLE}_ONT_index_access_check.txt"

# idxstats provides sequence lengths and mapped/unmapped record counts.
# These are alignment-record counts, not unique variant or sequenced-read counts.
"$SAMTOOLS" idxstats "$ALIGNED" \
  > "$QC/${SAMPLE}_ONT_index_statistics.tsv"
ls -lh "$ALIGNED" "${ALIGNED}.bai"
