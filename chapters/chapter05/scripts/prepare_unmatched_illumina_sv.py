from collections import Counter
import csv
import gzip
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from integrate_chapter5_sv_events import PAIRS, ROOT, UPLOAD, bnd, simple, tsv


OUTPUT = Path('outputs/chapter5_unmatched_illumina')
WORK = Path('ch5_unmatched_illumina_inputs')
THRESHOLDS = (50, 1000, 10000, 100000, 1000000)
OUTPUT.mkdir(parents=True, exist_ok=True)
WORK.mkdir(exist_ok=True)


def write_tsv(name, header, rows):
    with (WORK / name).open('w', newline='', encoding='utf-8') as file:
        writer = csv.writer(file, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def write_vcf(source, destination, selection, sample):
    seen = set()
    with gzip.open(source, 'rt') as raw, destination.open('w', encoding='utf-8') as result:
        for row in raw:
            if row.startswith('#CHROM\t'):
                assert row.rstrip().split('\t')[9:] == [sample]
            if row.startswith('#'):
                result.write(row)
                continue
            _, _, identifier, _, _, _, status, _ = row.split('\t', 7)
            if identifier in selection:
                assert status == 'PASS' and identifier not in seen, (sample, identifier)
                seen.add(identifier)
                result.write(row)
    assert seen == selection, (sample, selection - seen)


def endpoint(value):
    return f'chr{value[0]}:{value[1]}:{value[2]}'


summary, call_rows, junction_rows = [], [], []
vcfs = []
for cell, ont, illumina in PAIRS:
    source = UPLOAD / f'{illumina}_manta_PASS.vcf.gz'
    base = ROOT / illumina
    pair_rows = tsv(base / '01/matches.tsv')
    matched_ids = {r['Illumina_ID'] for r in pair_rows if r['Distance_bp'] == '500'}
    stricter_ids = {r['Illumina_ID'] for r in pair_rows if r['Distance_bp'] == '100'}
    call_summary = {r['SVTYPE']: int(r['Illumina_unmatched_eligible'])
                    for r in tsv(base / '01/summary.tsv') if r['Distance_bp'] == '500'}
    calls_by_type, _ = simple['read_vcf'](source, illumina, 50)
    records = set()
    for kind, calls in calls_by_type.items():
        eligible = [c for c in calls if c.identifier not in matched_ids]
        assert len(eligible) == call_summary[kind]
        assert len({c.identifier for c in eligible}) == len(eligible)
        for c in eligible:
            call_rows.append([cell, illumina, kind, f'chr{c.chrom}', c.pos, c.end, c.length, c.identifier,
                              'Yes' if c.identifier in stricter_ids else 'No'])
            records.add(c.identifier)
        sizes = [sum(c.length >= threshold for c in eligible) for threshold in THRESHOLDS]
        summary.append([cell, illumina, kind, *sizes, len(eligible)])

    bnd_pairs = tsv(base / '02/junction_matches.tsv')
    matched_junctions = {(r['Illumina_end1'], r['Illumina_end2'])
                         for r in bnd_pairs if r['Distance_bp'] == '500'}
    strict_junctions = {(r['Illumina_end1'], r['Illumina_end2'])
                        for r in bnd_pairs if r['Distance_bp'] == '100'}
    groups, _, _ = bnd['read_calls'](source, illumina, True)
    count = 0
    bnd_records = set()
    for (a, z), raw_ids in sorted(groups.items()):
        key = endpoint(a), endpoint(z)
        if a[0] == z[0] or key in matched_junctions:
            continue
        count += 1
        ids = sorted(set(raw_ids))
        for identifier in ids:
            junction_rows.append([cell, illumina, *key, identifier, len(ids), 'Yes' if key in strict_junctions else 'No'])
            assert identifier not in bnd_records
            bnd_records.add(identifier)
    expected = next(r for r in tsv(base / '02/summary.tsv') if r['Distance_bp'] == '500' and r['Scope'] == 'inter')
    assert count == int(expected['Illumina_unmatched'])
    assert not records.intersection(bnd_records)
    summary.append([cell, illumina, 'BND interchromosomal', count, '', '', '', '', len(bnd_records)])
    records.update(bnd_records)
    vcf = WORK / f'{illumina}_unmatched_500bp.vcf'
    write_vcf(source, vcf, records, illumina)
    vcfs.append(vcf)

write_tsv('unmatched_illumina_counts.tsv', ['Cell line', 'Illumina sample', 'SV class', 'All eligible unmatched',
          'At least 1 kb', 'At least 10 kb', 'At least 100 kb', 'At least 1 Mb', 'Individual VCF records'], summary)
write_tsv('unmatched_illumina_interval_and_insertion_calls.tsv', ['Cell line', 'Illumina sample', 'SV class',
          'Chromosome', 'POS', 'END or insertion position', 'Absolute SVLEN', 'Manta ID', 'Assigned at 100 bp'], call_rows)
write_tsv('unmatched_illumina_interchromosomal_junction_map.tsv', ['Cell line', 'Illumina sample', 'Junction end 1',
          'Junction end 2', 'Manta ID', 'Records in junction', 'Assigned at 100 bp'], junction_rows)

tally = Counter()
for row in summary:
    tally[row[2]] += row[3]
    print(*row, sep='\t')
assert sum(tally.values()) == len(call_rows) + len({(r[0], r[2], r[3]) for r in junction_rows})
print(tally, 'Individual VCF records', sum(r[-1] for r in summary))

with ZipFile(OUTPUT / 'Chapter_5_Unmatched_Illumina_Annotation_Inputs.zip', 'w', compression=ZIP_DEFLATED) as archive:
    for file in [*vcfs, *sorted(WORK.glob('*.tsv')), Path('run_unmatched_illumina_annotsv.sh'),
                 Path('Chapter_5_Unmatched_Illumina_Annotation_README.txt')]:
        archive.write(file, arcname=file.name)
