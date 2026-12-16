#!/usr/bin/env bash
# Validation of the compressed FASTQ and comparison of read counts.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for describing basecalling and FASTQ generation in the thesis.
# The comments describe the purpose and operation of each step in third person.
#
# INPUT: The FASTQ.gz file and the full BAM read summary from script 02.
# OUTPUT: Compression-check status and a FASTQ/BAM count comparison.
#
# This script is intended for Bash on Linux. The completed MG63_P5 analysis
# remains the recorded run; these files document its processing steps.

# The shared paths are read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_fastq_paths.sh"

# Errors terminate processing, including a failure in either part of a pipeline.
set -euo pipefail

# The FASTQ and full BAM summary must exist before the comparison starts.
[[ -s "$FASTQ" ]] || { printf 'FASTQ missing or empty: %s\n' "$FASTQ" >&2; exit 1; }
[[ -s "$READ_SUMMARY" ]] || { printf 'Read summary missing: %s\n' "$READ_SUMMARY" >&2; exit 1; }

# gzip -t reads the compressed data and checks their integrity.
if gzip -t "$FASTQ"; then
  printf 'FASTQ compression check exit code: 0\n'
else
  STATUS=$?
  printf 'FASTQ compression check exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi

# The primary-record count is obtained from the complete flagstat summary.
# The two numeric fields represent records passing and failing vendor QC flags.
EXPECTED_READS="$(awk 'NF == 4 && $4 == "primary" { printf "%.0f\n", $1 + $3; found=1 } END { if (!found) exit 1 }' "$READ_SUMMARY")"
[[ "$EXPECTED_READS" =~ ^[0-9]+$ ]] || { printf 'Invalid BAM primary count.\n' >&2; exit 1; }

# SAMtools writes four lines per FASTQ record: name, sequence, separator and quality.
# The file is decompressed as a stream, without creating another large file.
# This whole-file read takes time; it does not perform quality or length filtering.
FASTQ_LINES="$(gzip -dc "$FASTQ" | awk 'END { print NR + 0 }')"
[[ "$FASTQ_LINES" =~ ^[0-9]+$ ]] || { printf 'Invalid FASTQ line count.\n' >&2; exit 1; }

# A line count not divisible by four is inconsistent with this FASTQ output format.
if (( FASTQ_LINES % 4 != 0 )); then
  printf 'FASTQ line count is not divisible by four: %s\n' "$FASTQ_LINES" >&2
  exit 1
fi
OBSERVED_READS=$((FASTQ_LINES / 4))

# The number of FASTQ records is compared with the primary-record count in the BAM.
# Agreement supports complete extraction; it is not a sequence-by-sequence comparison.
printf 'BAM primary records: %s\n' "$EXPECTED_READS"
printf 'FASTQ records: %s\n' "$OBSERVED_READS"
if [[ "$OBSERVED_READS" -ne "$EXPECTED_READS" ]]; then
  printf 'BAM and FASTQ record counts differ.\n' >&2
  exit 1
fi
printf 'BAM and FASTQ record counts match.\n'
