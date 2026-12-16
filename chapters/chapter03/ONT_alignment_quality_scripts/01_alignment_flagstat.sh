#!/usr/bin/env bash
# Summary of aligned read and alignment-record counts.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.4, Alignment quality and coverage assessment.
#
# INPUT: The coordinate-sorted BAM or its existing flagstat summary.
# OUTPUT: A flagstat summary and displayed primary mapping proportion.
# The scripts retain the recorded MAPQ thresholds, flag mask and mosdepth settings.

# The shared paths are read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_coverage_paths.sh"

# Errors stop processing, including a failure in any piped command.
set -euo pipefail

# The BAM and executable are required before a missing summary can be generated.
[[ -s "$ALIGNED" ]] || { printf 'Aligned BAM missing: %s\n' "$ALIGNED" >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { printf 'SAMtools executable not found.\n' >&2; exit 1; }

# The alignment package may already have generated this same summary.
# A non-empty existing file is retained and displayed, avoiding another full scan.
if [[ -s "$FLAGSTAT" ]]; then
  printf 'Existing flagstat summary retained: %s\n' "$FLAGSTAT"
else
  VERSION="$("$SAMTOOLS" --version)"
  [[ "$VERSION" == 'samtools 1.21'* ]] || { printf 'SAMtools 1.21 was expected.\n' >&2; exit 1; }
  if "$SAMTOOLS" flagstat "$ALIGNED" > "$FLAGSTAT" \
    2> "$LOGS/${SAMPLE}_ONT_alignment_flagstat.log"; then
    printf 'Alignment flagstat exit code: 0\n'
  else
    STATUS=$?
    printf 'Alignment flagstat exit code: %s\n' "$STATUS" >&2
    exit "$STATUS"
  fi
fi
cat "$FLAGSTAT"

# The primary mapping proportion uses primary mapped records divided by primary
# records. Secondary and supplementary records are not added to that denominator.
# The two numeric columns count vendor-QC-passed and vendor-QC-failed records.
awk '
  $4 == "primary" && NF == 4 { primary = $1 + $3; seen_primary=1 }
  $4 == "primary" && $5 == "mapped" { mapped = $1 + $3; seen_mapped=1 }
  END {
    if (!seen_primary || !seen_mapped || primary <= 0) exit 1;
    printf "Primary mapping proportion: %.2f%%\n", 100 * mapped / primary
  }
' "$FLAGSTAT"
