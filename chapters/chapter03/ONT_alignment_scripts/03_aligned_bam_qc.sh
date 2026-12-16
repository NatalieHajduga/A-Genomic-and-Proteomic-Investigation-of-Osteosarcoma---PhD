#!/usr/bin/env bash
# Initial integrity and header checks of the coordinate-sorted BAM.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.3, Reference genome and read alignment.
#
# INPUT: The aligned, coordinate-sorted BAM.
# OUTPUT: Integrity-check log, BAM header and initial flagstat summary.
# The commands retain the reference, minimap2 preset and sorting settings
# recorded for the completed MG63_P5 alignment.

# The configuration is read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_alignment_paths.sh"

# Errors stop processing, including a failure in either part of a pipeline.
set -euo pipefail

# The aligned BAM and SAMtools executable must be available.
[[ -s "$ALIGNED" ]] || { printf 'Aligned BAM missing: %s\n' "$ALIGNED" >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { printf 'SAMtools executable not found.\n' >&2; exit 1; }

# quickcheck checks the header and end of the BAM, not every internal record.
# -u is not used: the aligned BAM is expected to have reference targets.
if "$SAMTOOLS" quickcheck -v "$ALIGNED" \
  > "$LOGS/${SAMPLE}_ONT_aligned_bam_quickcheck.log" 2>&1; then
  printf 'Aligned BAM quickcheck exit code: 0\n'
else
  STATUS=$?
  printf 'Aligned BAM quickcheck exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi

# The header records the reference sequences, sorting status, read group and commands.
"$SAMTOOLS" view -H "$ALIGNED" > "$HEADER"

# SO:coordinate confirms the declared sorting order in the BAM header.
# The index creation stage provides a separate check that coordinate indexing works.
if ! awk '/^@HD/ && /(^|\t)SO:coordinate(\t|$)/ { ok=1 } END { exit !ok }' "$HEADER"; then
  printf 'Coordinate sorting was not declared in the BAM header.\n' >&2
  exit 1
fi

# The main header records and reference-target count are displayed.
awk '/^@HD/ || /^@RG/ || /^@PG/' "$HEADER"
awk '/^@SQ/ { n++ } END { printf "BAM reference targets: %d\n", n }' "$HEADER"

# flagstat reads the complete BAM and counts records according to their flags.
# Primary records correspond to input reads; secondary/supplementary alignments
# add alignment records and must not be counted as additional sequenced reads.
if "$SAMTOOLS" flagstat "$ALIGNED" > "$FLAGSTAT" \
  2> "$LOGS/${SAMPLE}_ONT_alignment_flagstat.log"; then
  printf 'Alignment flagstat exit code: 0\n'
else
  STATUS=$?
  printf 'Alignment flagstat exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi
cat "$FLAGSTAT"
