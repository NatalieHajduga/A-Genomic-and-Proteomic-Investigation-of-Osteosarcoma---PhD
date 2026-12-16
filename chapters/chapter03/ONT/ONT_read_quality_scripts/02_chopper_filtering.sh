#!/usr/bin/env bash
# Read quality and length filtering using Chopper.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.2, Read quality assessment and filtering.
#
# INPUT: The complete unfiltered FASTQ.gz file.
# OUTPUT: A separate filtered FASTQ.gz file and a filtering log.
# The scripts reproduce the recorded quality and length thresholds.
# The completed MG63_P5 analysis remains the recorded run.

# The shared configuration is read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_read_qc_paths.sh"

# Errors stop processing. A failure anywhere in a pipeline is reported.
set -euo pipefail

# Missing inputs or executables stop the filtering stage.
[[ -s "$UNFILTERED" ]] || { printf 'Unfiltered FASTQ missing: %s\n' "$UNFILTERED" >&2; exit 1; }
[[ -x "$CHOPPER" ]] || { printf 'Chopper executable not found: %s\n' "$CHOPPER" >&2; exit 1; }

# The installed version is checked before filtering.
VERSION="$("$CHOPPER" --version)"
printf '%s\n' "$VERSION"
[[ "$VERSION" == 'chopper 0.10.0' ]] || { printf 'Chopper 0.10.0 was expected.\n' >&2; exit 1; }

# An existing filtered FASTQ is not overwritten.
if [[ -e "$FILTERED" ]]; then
  printf 'Filtered FASTQ already exists: %s\n' "$FILTERED" >&2
  exit 1
fi

# The temporary output is renamed only after successful processing and compression.
# On failure, only the temporary file from this invocation is removed.
PARTIAL_FASTQ="${FILTERED}.partial.$$"
cleanup() {
  rm -f -- "$PARTIAL_FASTQ"
}
trap cleanup EXIT

# The log records the version and the two analytical thresholds.
FILTER_LOG="$LOGS/${SAMPLE}_ONT_read_filtering.log"
printf '%s\nMinimum mean read quality: Q10\nMinimum read length: 1000 bp\n' \
  "$VERSION" > "$FILTER_LOG"

# gzip -dc supplies all unfiltered reads to Chopper without a large intermediate file.
# -q 10 retains reads with a mean Phred quality score of at least Q10.
# -l 1000 retains reads with a length of at least 1,000 bases.
# -t controls processing threads and does not alter the selected thresholds.
# No head/tail cropping, maximum-length or additional GC restriction is supplied.
# The retained reads are compressed directly into the temporary output.
if gzip -dc "$UNFILTERED" | \
  "$CHOPPER" -q 10 -l 1000 -t "$THREADS" \
  2>> "$FILTER_LOG" | \
  gzip -c > "$PARTIAL_FASTQ"; then
  printf 'Read filtering exit code: 0\n'
else
  STATUS=$?
  printf 'Read filtering exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi

# The compressed output is checked before its final filename is assigned.
# This is a file-integrity check, not a further read-quality filter.
gzip -t "$PARTIAL_FASTQ"
[[ -s "$PARTIAL_FASTQ" ]] || { printf 'Filtered output is empty.\n' >&2; exit 1; }
mv -- "$PARTIAL_FASTQ" "$FILTERED"
trap - EXIT

# Chopper's retained/input read counts and the final file size are displayed.
cat "$FILTER_LOG"
ls -lh "$FILTERED"
