#!/usr/bin/env bash
# Conversion of the unaligned Dorado BAM to compressed FASTQ.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for describing basecalling and FASTQ generation in the thesis.
# The comments describe the purpose and operation of each step in third person.
#
# INPUT: The basecalled BAM after successful BAM checks.
# OUTPUT: An unfiltered FASTQ.gz file and conversion log.
#
# This script is intended for Bash on Linux. The completed MG63_P5 analysis
# remains the recorded run; these files document its processing steps.

# The shared paths are read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_fastq_paths.sh"

# Errors terminate processing, including a failure in either part of a pipeline.
set -euo pipefail

# The executable and input must be available before conversion starts.
[[ -x "$SAMTOOLS" ]] || { printf 'SAMtools not found: %s\n' "$SAMTOOLS" >&2; exit 1; }
[[ -s "$BAM" ]] || { printf 'BAM missing or empty: %s\n' "$BAM" >&2; exit 1; }

# An existing FASTQ is retained rather than overwritten.
if [[ -e "$FASTQ" ]]; then
  printf 'FASTQ already exists; conversion not started: %s\n' "$FASTQ" >&2
  exit 1
fi

# A temporary output name prevents an interrupted conversion appearing complete.
# Only this script's temporary file is removed if conversion or compression fails.
PARTIAL_FASTQ="${FASTQ}.partial.$$"
cleanup() {
  rm -f -- "$PARTIAL_FASTQ"
}
trap cleanup EXIT

# samtools fastq writes the sequences and their existing quality strings.
# -n preserves read names without adding paired-read suffixes.
# -F 0x900 excludes secondary and supplementary records, as in the supplied
# conversion script and the SAMtools default. MG63_P5 contained neither class.
# -@ controls input/output compression threads; it is not a quality filter.
# gzip compresses the FASTQ stream directly, avoiding an uncompressed FASTQ file.
# No minimum quality or read-length threshold is applied at this stage.
if "$SAMTOOLS" fastq \
  -@ "$SAMTOOLS_THREADS" \
  -n \
  -F 0x900 \
  "$BAM" \
  2> "$LOGS/${SAMPLE}_ONT_fastq_conversion.log" | gzip -c > "$PARTIAL_FASTQ"; then
  printf 'FASTQ conversion exit code: 0\n'
else
  STATUS=$?
  printf 'FASTQ conversion exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi

# The completed temporary file receives the final FASTQ name.
mv -- "$PARTIAL_FASTQ" "$FASTQ"
trap - EXIT

# File size and the conversion log provide the immediate processing record.
ls -lh "$FASTQ"
cat "$LOGS/${SAMPLE}_ONT_fastq_conversion.log"

# The recorded MG63_P5 conversion completed with exit code 0 and processed
# 7,092,351 reads. The resulting compressed FASTQ was approximately 46 GB.
