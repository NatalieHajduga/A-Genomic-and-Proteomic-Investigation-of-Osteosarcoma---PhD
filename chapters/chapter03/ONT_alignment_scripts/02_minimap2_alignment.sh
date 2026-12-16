#!/usr/bin/env bash
# Alignment of filtered ONT reads and coordinate sorting of the BAM.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.3, Reference genome and read alignment.
#
# INPUT: Complete filtered FASTQ and the GRCh38 no ALT FASTA.
# OUTPUT: Coordinate-sorted BAM, minimap2 log and SAMtools sorting log.
# The commands retain the reference, minimap2 preset and sorting settings
# recorded for the completed MG63_P5 alignment.

# The configuration is read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_alignment_paths.sh"

# Errors stop processing, including a failure in either part of a pipeline.
set -euo pipefail

# Missing input files or programs stop processing before alignment starts.
[[ -s "$REF" ]] || { printf 'Reference missing: %s\n' "$REF" >&2; exit 1; }
[[ -s "$FILTERED" ]] || { printf 'Filtered FASTQ missing: %s\n' "$FILTERED" >&2; exit 1; }
[[ -x "$MINIMAP2" ]] || { printf 'minimap2 executable not found.\n' >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { printf 'SAMtools executable not found.\n' >&2; exit 1; }

# The versions are checked against those recorded for MG63_P5.
MINIMAP2_VERSION="$("$MINIMAP2" --version)"
SAMTOOLS_VERSION="$("$SAMTOOLS" --version)"
[[ "$MINIMAP2_VERSION" == '2.31-r1302' ]] || { printf 'minimap2 2.31-r1302 was expected.\n' >&2; exit 1; }
[[ "$SAMTOOLS_VERSION" == 'samtools 1.21'* ]] || { printf 'SAMtools 1.21 was expected.\n' >&2; exit 1; }

# An existing aligned BAM is retained rather than overwritten.
if [[ -e "$ALIGNED" ]]; then
  printf 'Aligned BAM already exists; alignment not started: %s\n' "$ALIGNED" >&2
  exit 1
fi

# The output remains under a temporary name until both programs complete.
# A failed invocation removes only its own partial final BAM.
# Sorting intermediates and logs remain available for diagnosing a failure.
PARTIAL_BAM="${ALIGNED}.partial.$$"
cleanup() {
  rm -f -- "$PARTIAL_BAM"
}
trap cleanup EXIT

# Minimap2 options retain the recorded analysis settings:
# -a produces SAM output and -x map-ont selects the ONT mapping preset.
# -Y uses soft clipping for supplementary alignments.
# -L stores very long CIGAR strings in CG tags for BAM compatibility.
# --MD includes reference mismatch/deletion information in MD tags.
# -t 4 specifies four mapping threads; -K 100M sets the input mini-batch size.
# -R adds the read group ID, sample identifier and ONT platform.
# The literal \t separators are interpreted by minimap2 as read-group tabs.
# No --secondary=no or additional mapping-quality filter is supplied.
# All alignment classes produced by the original preset remain available.
#
# SAMtools sort receives the SAM stream directly, with no saved SAM intermediate.
# -@ 2 retains the sorting/compression thread setting from the original command.
# -m 1G is the approximate memory setting per sorting thread.
# -l 5 sets BAM compression level 5; -O BAM selects the output format explicitly.
# -T places sorting intermediates in the designated temporary directory.
# The final '-' identifies standard input as the sorting input.
if "$MINIMAP2" \
  -ax map-ont \
  -Y \
  -L \
  --MD \
  -t 4 \
  -K 100M \
  -R "@RG\tID:${SAMPLE}_ONT\tSM:${SAMPLE}\tPL:ONT" \
  "$REF" "$FILTERED" \
  2> "$LOGS/${SAMPLE}_ONT_alignment.log" | \
  "$SAMTOOLS" sort \
  -@ 2 \
  -m 1G \
  -l 5 \
  -O BAM \
  -T "$SORT_TEMP/${SAMPLE}_ONT" \
  -o "$PARTIAL_BAM" \
  - \
  2> "$LOGS/${SAMPLE}_ONT_sorting.log"; then
  printf 'Alignment and sorting exit code: 0\n'
else
  STATUS=$?
  printf 'Alignment and sorting exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi

# Successful output receives the final project filename.
mv -- "$PARTIAL_BAM" "$ALIGNED"
trap - EXIT
ls -lh "$ALIGNED"
