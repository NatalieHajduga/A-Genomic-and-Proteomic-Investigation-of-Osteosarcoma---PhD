#!/usr/bin/env bash
# NanoPlot assessment of unfiltered ONT reads.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.2, Read quality assessment and filtering.
#
# INPUT: The unfiltered compressed FASTQ.
# OUTPUT: Unfiltered NanoPlot HTML report, plots, statistics and run log.
# The scripts reproduce the recorded quality and length thresholds.
# The completed MG63_P5 analysis remains the recorded run.

# The shared configuration is read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_read_qc_paths.sh"

# Errors stop processing. A failure anywhere in a pipeline is reported.
set -euo pipefail

# The input must exist before the complete FASTQ is read.
[[ -s "$UNFILTERED" ]] || { printf 'Input FASTQ missing or empty: %s\n' "$UNFILTERED" >&2; exit 1; }
[[ -x "$CONDA" ]] || { printf 'Conda executable not found.\n' >&2; exit 1; }

# Existing report files are retained, including files from an interrupted run.
# File existence alone does not establish successful completion.
if [[ -d "$UNFILTERED_QC" ]] && [[ -n "$(find "$UNFILTERED_QC" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
  printf 'Existing QC directory retained: %s\n' "$UNFILTERED_QC" >&2
  exit 1
fi
mkdir -p "$UNFILTERED_QC"

# The installed version is checked against the version used in the study.
VERSION="$("$CONDA" run --no-capture-output -p "$NANOPLOT_ENV" NanoPlot --version)"
printf '%s\n' "$VERSION"
[[ "$VERSION" == *"1.47.1"* ]] || { printf 'NanoPlot 1.47.1 was expected.\n' >&2; exit 1; }

# --fastq reads the whole input to calculate its initial statistics.
# --downsample 100000 selects a subset inside NanoPlot for plotting.
# This operation does not write a smaller FASTQ for Chopper or alignment.
# --loglength adds plots with logarithmically displayed read lengths.
# --plots dot generates read length versus quality plots.
# --info_in_report records available input/plotting settings in the HTML report.
# No NanoPlot quality or length threshold is applied to the FASTQ input.
if "$CONDA" run --no-capture-output -p "$NANOPLOT_ENV" \
  NanoPlot \
  --fastq "$UNFILTERED" \
  --threads "$THREADS" \
  --outdir "$UNFILTERED_QC" \
  --prefix "$UNFILTERED_PREFIX" \
  --downsample 100000 \
  --loglength \
  --plots dot \
  --info_in_report \
  > "$LOGS/${SAMPLE}_ONT_unfiltered_NanoPlot.log" 2>&1; then
  printf 'Unfiltered NanoPlot exit code: 0\n'
else
  STATUS=$?
  printf 'Unfiltered NanoPlot exit code: %s\n' "$STATUS" >&2
  exit "$STATUS"
fi

# The complete-input statistics and HTML report must both be present.
[[ -s "$UNFILTERED_STATS" ]] || { printf 'Full-input NanoStats file missing.\n' >&2; exit 1; }
[[ -s "$UNFILTERED_QC/${UNFILTERED_PREFIX}NanoPlot-report.html" ]] || { printf 'NanoPlot HTML report missing.\n' >&2; exit 1; }
cat "$UNFILTERED_STATS"
