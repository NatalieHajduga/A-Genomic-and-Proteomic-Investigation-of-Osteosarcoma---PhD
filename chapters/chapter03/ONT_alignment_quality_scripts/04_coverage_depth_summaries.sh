#!/usr/bin/env bash
# Chromosome comparisons and length-weighted autosomal depth summaries.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.4, Alignment quality and coverage assessment.
#
# INPUT: SAMtools coverage tables, mosdepth chromosome summary and threshold BED.gz.
# OUTPUT: MAPQ comparison, chromosome depth table, autosomal mean and threshold table.
# The scripts retain the recorded MAPQ thresholds, flag mask and mosdepth settings.

# The shared paths are read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_coverage_paths.sh"

# Errors stop processing, including a failure in any piped command.
set -euo pipefail

# This stage summarises existing files without another BAM scan or read filter.
[[ -x "$PYTHON" ]] || { printf 'Python executable not found.\n' >&2; exit 1; }
for INPUT in "$COVERAGE0" "$COVERAGE20" "$SUMMARY" "$THRESHOLDS"; do
  [[ -s "$INPUT" ]] || { printf 'Summary input missing: %s\n' "$INPUT" >&2; exit 1; }
done

"$PYTHON" - <<'PY'
from pathlib import Path
import csv
import gzip
import os

sample = os.environ['SAMPLE']
qc = Path(os.environ['QC'])

# Exact chromosome names prevent random/unplaced or region-summary rows from
# being included in the autosomal calculation. Raw files retain all contigs.
autosomes = [f'chr{i}' for i in range(1, 23)]
canonical = autosomes + ['chrX', 'chrY', 'chrM']
depth_thresholds = [1, 5, 10, 20]

def read_table(path):
    # SAMtools starts its first column name with '#'; other headers are unprefixed.
    with Path(path).open() as handle:
        reader = csv.reader(handle, delimiter='\t')
        fields = [field.lstrip('#') for field in next(reader)]
        return [dict(zip(fields, row)) for row in reader if row]

def by_chromosome(rows, field):
    # Only exact canonical names are selected. Duplicate selected rows cause an error.
    selected = {}
    for row in rows:
        chrom = row[field]
        if chrom in canonical:
            if chrom in selected:
                raise ValueError(f'Duplicate chromosome row: {chrom}')
            selected[chrom] = row
    for chrom in autosomes:
        if chrom not in selected:
            raise ValueError(f'Autosomal row missing: {chrom}')
    return selected

coverage0 = by_chromosome(read_table(os.environ['COVERAGE0']), 'rname')
coverage20 = by_chromosome(read_table(os.environ['COVERAGE20']), 'rname')
depth = by_chromosome(read_table(os.environ['SUMMARY']), 'chrom')

# The mosdepth 'bases' column is the sum of depths over the chromosome.
# It is not the number of positions with any coverage and is not raw FASTQ yield.
lengths = {chrom: int(depth[chrom]['length']) for chrom in autosomes}
depth_sums = {chrom: int(depth[chrom]['bases']) for chrom in autosomes}
reference_length = sum(lengths.values())
total_depth = sum(depth_sums.values())
if reference_length <= 0:
    raise ValueError('Autosomal reference length must be positive')
autosomal_mean = total_depth / reference_length

# The threshold counts are summed over complete, non-overlapping autosomal windows.
# BED starts are zero-based; end coordinates are excluded, so length is end-start.
counts = {threshold: 0 for threshold in depth_thresholds}
next_start = {chrom: 0 for chrom in autosomes}
with gzip.open(os.environ['THRESHOLDS'], 'rt') as handle:
    columns = handle.readline().strip().split()
    positions = {threshold: columns.index(f'{threshold}X') for threshold in depth_thresholds}
    for line in handle:
        if not line.strip() or line.startswith('#'):
            continue
        fields = line.rstrip().split('\t')
        chrom = fields[0]
        if chrom not in lengths:
            continue
        start, end = int(fields[1]), int(fields[2])
        if start != next_start[chrom] or not start < end <= lengths[chrom]:
            raise ValueError(f'Incomplete or overlapping threshold windows: {chrom}:{start}-{end}')
        interval_length = end - start
        interval_counts = [int(fields[positions[t]]) for t in depth_thresholds]
        if any(value < 0 or value > interval_length for value in interval_counts):
            raise ValueError(f'Invalid threshold count: {chrom}:{start}-{end}')
        if any(a < b for a, b in zip(interval_counts, interval_counts[1:])):
            raise ValueError('Counts must not increase with a higher depth threshold')
        for threshold, value in zip(depth_thresholds, interval_counts):
            counts[threshold] += value
        next_start[chrom] = end

# Full reference lengths are retained, including gap/masked positions.
# Missing final windows would give a misleading denominator and cause an error.
for chrom in autosomes:
    if next_start[chrom] != lengths[chrom]:
        raise ValueError(f'Threshold windows do not cover the full length of {chrom}')

targets = {
    'comparison': qc / f'{sample}_ONT_coverage_MAPQ_comparison.tsv',
    'chromosomes': qc / f'{sample}_ONT_depth_MAPQ20_chromosome_summary.tsv',
    'mean': qc / f'{sample}_ONT_depth_MAPQ20_autosomal_summary.tsv',
    'thresholds': qc / f'{sample}_ONT_depth_MAPQ20_autosomal_thresholds.tsv'
}
for path in targets.values():
    if path.exists():
        raise FileExistsError(f'Existing summary retained: {path}')

# The comparison distinguishes breadth (% covered) from mean depth (x).
with targets['comparison'].open('x', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['Chromosome', 'Reference_length',
                     'Coverage_percent_MAPQ0', 'Coverage_percent_MAPQ20',
                     'Mean_depth_MAPQ0', 'Mean_depth_MAPQ20',
                     'Mean_mapping_quality_MAPQ0', 'Mean_mapping_quality_MAPQ20',
                     'Mean_base_quality_MAPQ0', 'Mean_base_quality_MAPQ20'])
    for chrom in canonical:
        if chrom not in coverage0 or chrom not in coverage20:
            continue
        a, b = coverage0[chrom], coverage20[chrom]
        if int(a['startpos']) != 1 or int(b['startpos']) != 1 or a['endpos'] != b['endpos']:
            raise ValueError(f'Full-chromosome coverage coordinates differ: {chrom}')
        writer.writerow([chrom, a['endpos'], a['coverage'], b['coverage'],
                         a['meandepth'], b['meandepth'], a['meanmapq'], b['meanmapq'],
                         a['meanbaseq'], b['meanbaseq']])

# The chromosome table retains sex/mitochondrial rows for separate assessment.
# Region-summary rows and non-canonical contigs remain in the unchanged raw output.
with targets['chromosomes'].open('x', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['Chromosome', 'Reference_length', 'Depth_sum', 'Mean_depth', 'Minimum_depth', 'Maximum_depth'])
    for chrom in canonical:
        if chrom in depth:
            row = depth[chrom]
            writer.writerow([chrom, row['length'], row['bases'], row['mean'], row['min'], row['max']])

# The mean is length-weighted; it is not the average of 22 chromosome means.
with targets['mean'].open('x', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['Chromosome_set', 'Reference_bases', 'Depth_sum', 'Length_weighted_mean_depth'])
    writer.writerow(['chr1-chr22', reference_length, total_depth, round(autosomal_mean, 6)])

# Each percentage uses the same full autosomal denominator. The threshold counts
# are numbers of reference positions, not numbers of reads or mean window depths.
with targets['thresholds'].open('x', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['Depth_threshold', 'Bases_at_or_above_threshold', 'Autosomal_reference_bases', 'Percentage'])
    for threshold in depth_thresholds:
        writer.writerow([f'>={threshold}x', counts[threshold], reference_length,
                         round(100 * counts[threshold] / reference_length, 2)])

print('Autosomal reference bases:', reference_length)
print('Length-weighted autosomal mean depth:', round(autosomal_mean, 6))
for threshold in depth_thresholds:
    print(f'>={threshold}x: {counts[threshold]} bases ({100 * counts[threshold] / reference_length:.2f}%)')
for path in targets.values():
    print('Summary:', path)
PY
