#!/usr/bin/env bash
# Quality checks of the unaligned Dorado BAM.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for describing basecalling and FASTQ generation in the thesis.
# The comments describe the purpose and operation of each step in third person.
#
# INPUT: The transferred and renamed basecalled BAM.
# OUTPUT: BAM header, quickcheck log, full-read summary and full-read log.
#
# This script is intended for Bash on Linux. The completed MG63_P5 analysis
# remains the recorded run; these files document its processing steps.

# The shared paths are read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_fastq_paths.sh"

# Errors terminate processing, including a failure in either part of a pipeline.
set -euo pipefail

# The executable and input must be available before processing starts.
[[ -x "$SAMTOOLS" ]] || { printf 'SAMtools not found: %s\n' "$SAMTOOLS" >&2; exit 1; }
[[ -s "$BAM" ]] || { printf 'BAM missing or empty: %s\n' "$BAM" >&2; exit 1; }

# The SAMtools version is displayed as part of the processing record.
"$SAMTOOLS" --version

# The header records the basecaller version, model and command where available.
# No reference-sequence entries are expected for an unaligned BAM.
"$SAMTOOLS" view -H "$BAM" > "$HEADER" \
  2> "$LOGS/${SAMPLE}_ONT_basecalled_header_check.log"

# quickcheck performs a rapid file check; it does not read every record.
# -u allows an unmapped input with no reference targets in its header.
# -v identifies files that fail the check.
if "$SAMTOOLS" quickcheck -u -v "$BAM" \
  > "$LOGS/${SAMPLE}_ONT_basecalled_quickcheck.log" 2>&1; then
  printf 'BAM quickcheck exit code: 0\n'
else
  STATUS=$?
  printf 'BAM quickcheck exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi

# flagstat reads the complete BAM and counts records by their flags.
# This full scan complements quickcheck and reports primary/mapped record counts.
# Both the summary and any warning messages are retained separately.
if "$SAMTOOLS" flagstat "$BAM" > "$READ_SUMMARY" \
  2> "$LOGS/${SAMPLE}_ONT_basecalled_read_check.log"; then
  printf 'Full-read check exit code: 0\n'
else
  STATUS=$?
  printf 'Full-read check exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi

# The summary is displayed for review of the read counts and unmapped status.
cat "$READ_SUMMARY"

# The conversion workflow expects an unaligned BAM. A mapped-record count
# greater than zero identifies a different input and stops this QC stage.
MAPPED_RECORDS="$(awk '$4 == "mapped" { print $1 + $3; found=1 } END { if (!found) exit 1 }' "$READ_SUMMARY")"
[[ "$MAPPED_RECORDS" =~ ^[0-9]+$ ]] || { printf 'Invalid mapped-record count.\n' >&2; exit 1; }
if [[ "$MAPPED_RECORDS" -ne 0 ]]; then
  printf 'An unaligned BAM was expected; mapped records: %s\n' "$MAPPED_RECORDS" >&2
  exit 1
fi

# MG63_P5 had 7,092,351 primary records and no mapped, secondary or
# supplementary records. The reported EOF warning was retained in its log.
# Those observed values describe MG63_P5; other samples may have different counts.
