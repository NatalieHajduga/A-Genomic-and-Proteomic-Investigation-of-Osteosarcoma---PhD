#!/usr/bin/env bash
# Depth distribution and threshold assessment using mosdepth.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.4, Alignment quality and coverage assessment.
#
# INPUT: The coordinate-sorted, indexed aligned BAM.
# OUTPUT: Chromosome/window summaries, depth distributions and threshold counts.
# The scripts retain the recorded MAPQ thresholds, flag mask and mosdepth settings.

# The shared paths are read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_coverage_paths.sh"

# Errors stop processing, including a failure in any piped command.
set -euo pipefail

# The BAM, index and existing mosdepth executable are required.
[[ -s "$ALIGNED" ]] || { printf 'Aligned BAM missing.\n' >&2; exit 1; }
[[ -s "${ALIGNED}.bai" ]] || { printf 'BAM index missing.\n' >&2; exit 1; }
[[ -x "$MOSDEPTH" ]] || { printf 'mosdepth executable not found.\n' >&2; exit 1; }
VERSION="$("$MOSDEPTH" --version 2>&1)"
printf '%s\n' "$VERSION"
[[ "$VERSION" == *'0.3.14'* ]] || { printf 'mosdepth 0.3.14 was expected.\n' >&2; exit 1; }

# Existing outputs under this prefix are retained, including interrupted outputs.
# A new run is not started automatically when files with this prefix already exist.
if compgen -G "${PREFIX}.*" > /dev/null; then
  printf 'Existing mosdepth outputs retained: %s\n' "$PREFIX" >&2
  exit 1
fi

# The options match the recorded MG63_P5 command:
# --threads 4 supplies four BAM decompression threads.
# --no-per-base suppresses the large per-base output file, not depth calculation.
# --mapq 20 excludes alignments below mapping quality 20.
# --flag 1796 excludes unmapped/secondary/QC-failed/duplicate-flagged alignments.
# --by 100000 uses 100 kb windows, with a shorter final window where required.
# --thresholds records counts of bases reaching at least each listed depth.
# No --fast-mode option is supplied; internal CIGAR operations are considered.
if "$MOSDEPTH" \
  --threads 4 \
  --no-per-base \
  --mapq 20 \
  --flag "$EXCLUDE_FLAGS" \
  --by 100000 \
  --thresholds 1,5,10,20 \
  "$PREFIX" \
  "$ALIGNED" \
  > "$LOGS/${SAMPLE}_ONT_depth_MAPQ20.log" 2>&1; then
  printf 'Mosdepth exit code: 0\n'
else
  STATUS=$?
  printf 'Mosdepth exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi

# The main output files must exist after a successful invocation.
for OUTPUT in "$SUMMARY" "$THRESHOLDS" "${PREFIX}.regions.bed.gz" \
  "${PREFIX}.mosdepth.global.dist.txt"; do
  [[ -s "$OUTPUT" ]] || { printf 'mosdepth output missing: %s\n' "$OUTPUT" >&2; exit 1; }
done

# Compression integrity of the window/threshold files is checked for reproduction.
# This does not add a read filter or modify the BAM.
gzip -t "$THRESHOLDS" "${PREFIX}.regions.bed.gz"
