#!/usr/bin/env bash
# Comparison of complete-input NanoPlot statistics before and after Chopper.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.2, Read quality assessment and filtering.
#
# INPUT: The full-input NanoStats.txt files for unfiltered and filtered FASTQs.
# OUTPUT: A metrics comparison TSV and a read/base retention TSV.
# The scripts reproduce the recorded quality and length thresholds.
# The completed MG63_P5 analysis remains the recorded run.

# The shared configuration is read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_read_qc_paths.sh"

# Errors stop processing. A failure anywhere in a pipeline is reported.
set -euo pipefail

# This stage reads existing statistics; it does not read or filter the FASTQ files.
[[ -x "$PYTHON" ]] || { printf 'Python executable not found.\n' >&2; exit 1; }
[[ -s "$UNFILTERED_STATS" ]] || { printf 'Unfiltered NanoStats missing.\n' >&2; exit 1; }
[[ -s "$FILTERED_STATS" ]] || { printf 'Filtered NanoStats missing.\n' >&2; exit 1; }

"$PYTHON" - <<'PY'
from pathlib import Path
import csv
import os
import re

# The two files describe the complete FASTQ inputs, before internal plot sampling.
unfiltered_path = Path(os.environ['UNFILTERED_STATS'])
filtered_path = Path(os.environ['FILTERED_STATS'])
sample = os.environ['SAMPLE']
qc = Path(os.environ['ONT']) / 'qc'

# The labels match the general summaries produced by NanoPlot.
metrics = [
    'Mean read length', 'Mean read quality',
    'Median read length', 'Median read quality',
    'Number of reads', 'Read length N50',
    'STDEV read length', 'Total bases'
]

def read_metrics(path):
    values = {}
    for line in path.read_text().splitlines():
        # Text summaries separate labels and values with a colon.
        # TSV summaries use a tab; both forms are accepted here.
        parts = re.split(r':|\t', line.strip(), maxsplit=1)
        if len(parts) != 2:
            continue
        label = parts[0].strip().replace('_', ' ').casefold()
        raw = parts[1].strip().replace(',', '')
        for metric in metrics:
            if label == metric.casefold():
                values[metric] = float(raw)
    missing = [metric for metric in metrics if metric not in values]
    if missing:
        raise ValueError(f'Missing metrics in {path}: {missing}')
    return values

unfiltered = read_metrics(unfiltered_path)
filtered = read_metrics(filtered_path)

# Filtering should not increase read count or base yield for this workflow.
for metric in ('Number of reads', 'Total bases'):
    if unfiltered[metric] <= 0:
        raise ValueError(f'Unfiltered {metric} must be positive')
    if filtered[metric] > unfiltered[metric]:
        raise ValueError(f'Filtered {metric} exceeds the unfiltered value')

comparison = qc / f'{sample}_ONT_read_quality_summary.tsv'
retention = qc / f'{sample}_ONT_read_retention_summary.tsv'

# Existing comparison tables are retained rather than overwritten.
for path in (comparison, retention):
    if path.exists():
        raise FileExistsError(f'Existing summary retained: {path}')

# One table compares the full-dataset metrics for the two FASTQ inputs.
with comparison.open('x', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['Metric', 'Unfiltered', 'Filtered'])
    for metric in metrics:
        writer.writerow([metric, unfiltered[metric], filtered[metric]])

# Read retention and base retention answer different questions.
# Read retention counts complete records; base retention measures sequence yield.
with retention.open('x', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['Measure', 'Input', 'Retained', 'Removed', 'Retained_percent'])
    for label, metric in [('Reads', 'Number of reads'), ('Bases', 'Total bases')]:
        before = unfiltered[metric]
        after = filtered[metric]
        writer.writerow([label, int(before), int(after), int(before - after),
                         round(100 * after / before, 4)])

print('Metrics comparison:', comparison)
print('Retention summary:', retention)
PY
