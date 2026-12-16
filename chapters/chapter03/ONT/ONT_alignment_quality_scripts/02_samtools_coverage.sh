#!/usr/bin/env bash
# Chromosome coverage and mean depth at MAPQ 0 and MAPQ 20.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.4, Alignment quality and coverage assessment.
#
# INPUT: The coordinate-sorted, indexed aligned BAM.
# OUTPUT: Separate chromosome coverage TSV files for MAPQ 0 and MAPQ 20.
# The scripts retain the recorded MAPQ thresholds, flag mask and mosdepth settings.

# The shared paths are read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_coverage_paths.sh"

# Errors stop processing, including a failure in any piped command.
set -euo pipefail

# The BAM, its index and the recorded SAMtools installation are required.
[[ -s "$ALIGNED" ]] || { printf 'Aligned BAM missing.\n' >&2; exit 1; }
[[ -s "${ALIGNED}.bai" ]] || { printf 'BAM index missing.\n' >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { printf 'SAMtools executable not found.\n' >&2; exit 1; }
VERSION="$("$SAMTOOLS" --version)"
[[ "$VERSION" == 'samtools 1.21'* ]] || { printf 'SAMtools 1.21 was expected.\n' >&2; exit 1; }

# Each table uses the full BAM reference list; later summaries select chromosomes.
for MAPQ in 0 20; do
  TARGET="$QC/${SAMPLE}_ONT_coverage_MAPQ${MAPQ}.tsv"

  # Existing coverage tables are retained instead of being overwritten.
  if [[ -e "$TARGET" ]]; then
    printf 'Existing coverage table retained: %s\n' "$TARGET"
    continue
  fi

  # -q is the minimum mapping quality; -Q is the minimum individual base quality.
  # -Q 0 and --ff 1796 state SAMtools 1.21 defaults explicitly.
  # The flag mask is the same exclusion mask supplied to mosdepth below.
  # Supplementary alignments remain eligible. The BAM is not rewritten.
  # No region/exome restriction or new maximum-depth setting is supplied.
  if "$SAMTOOLS" coverage \
    -q "$MAPQ" \
    -Q 0 \
    --ff "$EXCLUDE_FLAGS" \
    "$ALIGNED" \
    > "$TARGET" \
    2> "$LOGS/${SAMPLE}_ONT_coverage_MAPQ${MAPQ}.log"; then
    printf 'Coverage MAPQ%s exit code: 0\n' "$MAPQ"
  else
    STATUS=$?
    printf 'Coverage MAPQ%s exit code: %s\n' "$MAPQ" "$STATUS" >&2
    exit "$STATUS"
  fi
done
