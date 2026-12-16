from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import json
from pathlib import Path
import re
import runpy
import sys
from zipfile import ZipFile


ROOT = Path('ch5_sv_rerun')
UPLOAD = Path('upload')
PAIRS = [('MG-63', 'MG63_P5', 'Mg63_p11'), ('U2OS', 'U2OS_P9', 'U2os_p16'),
         ('SaOS-2', 'Saos2_P17', 'Saos2_p26'), ('HOS', 'HOS_P5', 'HoS_p9')]
csv.field_size_limit(sys.maxsize)
simple = runpy.run_path(str(ROOT / 'scripts/01_compare_simple_sv.py'))
bnd = runpy.run_path(str(ROOT / 'scripts/02_compare_bnd_sv_v2.py'))


@dataclass(frozen=True)
class Event:
    kind: str
    status: str
    ids: tuple
    locus: str
    size: int | None
    endpoints: tuple
    other: str
    strict: str


def tsv(path):
    with path.open(newline='', encoding='utf-8') as source:
        return list(csv.DictReader(source, delimiter='\t'))


def check_archive(zipfile, sample):
    groups = {'01': ('simple_pilot' if sample == 'HoS_p9' else 'simple',
                     ['summary', 'matches', 'excluded']),
              '02': ('bnd_pilot_v2' if sample == 'HoS_p9' else 'bnd_v2',
                     ['summary', 'junction_matches', 'audit', 'manta_reconciled_pairs']),
              '03': ('inversion_screen', ['summary', 'per_inversion', 'candidate_junctions', 'audit'])}
    for step, (suffix, names) in groups.items():
        for name in names:
            filename = name + '.tsv'
            archived = zipfile.read(f'comparison/{sample}_{suffix}/{filename}').decode().splitlines()
            assert archived == (ROOT / sample / step / filename).read_text().splitlines(), (sample, step, name)


def index_rows(rows, id_key):
    grouped = defaultdict(dict)
    for row in rows:
        key = row[id_key]
        if id_key == 'ONT_IDs':
            key = (row['ONT_end1'], row['ONT_end2'])
        distance = int(row['Distance_bp'])
        assert key not in grouped[distance]
        grouped[distance][key] = row
    return grouped


def events_for(ont, illumina):
    original = UPLOAD / f'{ont}_ONT_sniffles2_PASS.vcf'
    source = ROOT / illumina
    calls_by_type, _ = simple['read_vcf'](original, ont, 50)
    pairs = index_rows(tsv(source / '01/matches.tsv'), 'ONT_ID')
    for svtype, calls in calls_by_type.items():
        for c in calls:
            primary = pairs[500].get(c.identifier)
            tight = pairs[100].get(c.identifier)
            assert not primary or (primary['SVTYPE'], int(primary['ONT_POS'])) == (svtype, c.pos)
            other = primary['Illumina_ID'] if primary else ''
            yield Event(svtype, 'Matched pair' if primary else 'Unmatched ONT', (c.identifier,),
                        f'chr{c.chrom}:{c.pos}' + (f'–{c.end}' if c.end != c.pos else ''), c.length,
                        ((c.chrom, c.pos), (c.chrom, c.end)), other,
                        tight['Illumina_ID'] if tight else '')

    junctions, _, _ = bnd['read_calls'](original, ont, False)
    pairs = index_rows(tsv(source / '02/junction_matches.tsv'), 'ONT_IDs')
    for endpoints, ids in junctions.items():
        a, z = endpoints
        if a[0] == z[0]:
            continue
        key = (f'chr{a[0]}:{a[1]}:{a[2]}', f'chr{z[0]}:{z[1]}:{z[2]}')
        primary = pairs[500].get(key)
        tight = pairs[100].get(key)
        yield Event('BND', 'Matched junction' if primary else 'Unmatched ONT', tuple(sorted(set(ids))),
                    ' / '.join(key), None, (a[:2], z[:2]), primary['Illumina_IDs'] if primary else '',
                    tight['Illumina_IDs'] if tight else '')

    orientations = index_rows(tsv(source / '03/per_inversion.tsv'), 'ONT_ID')
    inv_junctions = defaultdict(set)
    for row in tsv(source / '03/candidate_junctions.tsv'):
        inv_junctions[int(row['Distance_bp']), row['ONT_ID']].update(row['Manta_IDs'].split(','))
    for identifier, primary in orientations[500].items():
        tight = orientations[100][identifier]
        support = sum(int(primary[k]) > 0 for k in ('LL_candidates', 'RR_candidates'))
        tight_support = sum(int(tight[k]) > 0 for k in ('LL_candidates', 'RR_candidates'))
        chrom = primary['Chrom'].removeprefix('chr')
        start, end = int(primary['ONT_POS']), int(primary['ONT_END'])
        yield Event('INV', ['Neither orientation', 'One orientation', 'Both orientations'][support],
                    (identifier,), f'chr{chrom}:{start}–{end}', end - start,
                    ((chrom, start), (chrom, end)), '; '.join(sorted(inv_junctions[500, identifier])),
                    f'{tight_support} orientations')


def scan_annot(path, known_ids, eligible_labels):
    seen = set()
    by_id = defaultdict(list)
    split_ids = set()
    fields = ('ID', 'Annotation_mode', 'Gene_name', 'SV_chrom', 'SV_start', 'SV_end', 'SV_type',
              'Tx', 'Tx_version', 'Tx_start', 'Tx_end', 'Overlapped_CDS_length', 'Overlapped_CDS_percent',
              'Location', 'Location2', 'AnnotSV_ID', 'HGNC_gene_ID')
    with path.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.reader(stream, delimiter='\t', quoting=csv.QUOTE_NONE)
        header = next(reader)
        inds = [header.index(k) for k in fields]
        for raw in reader:
            identifier, mode, gene = (raw[i] for i in inds[:3])
            if identifier not in known_ids:
                continue
            seen.add(identifier)
            if mode != 'split' or not gene:
                continue
            split_ids.add(identifier)
            if gene.upper() in eligible_labels:
                row = dict(zip(fields, (raw[i] for i in inds)))
                by_id[identifier].append(row)
    return seen, split_ids, by_id


def numeric(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def classify(event, row):
    chrom = row['SV_chrom'].removeprefix('chr')
    location = row['Location']
    cds = numeric(row['Overlapped_CDS_length'])
    if event.kind in ('DEL', 'DUP') and row['SV_type'] == event.kind and cds is not None and cds > 0:
        return 'Coding interval'
    if event.kind == 'INS' and row['SV_type'] == 'INS' and (chrom, int(row['SV_start'])) in event.endpoints:
        if row['Location2'] == 'CDS' and re.fullmatch(r'(exon\d+)-\1', location):
            return 'Coding exon site'
    if event.kind in ('INV', 'BND'):
        left, right = numeric(row['Tx_start']), numeric(row['Tx_end'])
        interval = (chrom, int(row['SV_start'])), (chrom, int(row['SV_end']))
        if all(point in event.endpoints for point in interval) and left is not None and right is not None:
            if any(left < pos < right for _, pos in interval):
                return 'Transcript breakpoint'
    return 'Other gene overlap'


def protein_rows(event, split_rows, proteins):
    grouped = defaultdict(list)
    for identifier in event.ids:
        for row in split_rows.get(identifier, []):
            relation = classify(event, row)
            grouped[row['Gene_name'].upper()].append((relation, row))
    results = []
    for gene, records in sorted(grouped.items()):
        # Prefer a coding or breakpoint association and keep its original transcript fields.
        strongest = sorted(records, key=lambda rec: (
            rec[0] == 'Other gene overlap', -(numeric(rec[1]['Overlapped_CDS_length']) or 0),
            rec[1]['AnnotSV_ID'], rec[1]['Tx'], rec[1]['ID']))
        level, representative = strongest[0]
        for group in proteins[gene]:
            results.append((gene, level, representative, group, len(records)))
    return results


def main():
    base = json.loads(Path('ch5_with_sv_data.json').read_text())
    detail = base['sv']['details']
    eligible_rows, link_rows = [], []
    with ZipFile(UPLOAD / 'comparison.zip') as archive:
        assert archive.testzip() is None
        for cell, ont, illumina in PAIRS:
            check_archive(archive, illumina)
            events = list(events_for(ont, illumina))
            for kind, label in [('DEL', 'Deletion'), ('DUP', 'Duplication'), ('INS', 'Insertion'), ('BND', 'Interchromosomal junction')]:
                category = [e for e in events if e.kind == kind]
                expected = next(r for r in detail if r[:3] == [500, label, cell])
                assert len(category) == expected[3] and sum(bool(e.other) for e in category) == expected[5]
            expected = next(r for r in base['sv']['inversions'] if r[:2] == [500, cell])
            assert [sum(e.kind == 'INV' and e.status == status for e in events) for status in (
                'Neither orientation', 'One orientation', 'Both orientations')] == expected[3:6]

            proteins = defaultdict(list)
            for group in base['inventory']:
                if group['cell'] == cell and group['retained'] and group['label']:
                    proteins[group['label'].upper()].append(group)
            path, = UPLOAD.glob(f'{ont}_ONT_sniffles2_PASS_AnnotSV_corrected*.tsv')
            seen, split_ids, split_rows = scan_annot(path, {i for e in events for i in e.ids}, set(proteins))
            statistics = defaultdict(Counter)
            seen_genes = defaultdict(set)
            direct_genes = defaultdict(set)
            for event in events:
                category = event.kind, event.status
                counts = statistics[category]
                counts['events'] += 1
                counts['annotated'] += bool(seen.intersection(event.ids))
                counts['split'] += bool(split_ids.intersection(event.ids))
                evidence = protein_rows(event, split_rows, proteins)
                counts['linked'] += bool(evidence)
                counts['focused'] += any(level != 'Other gene overlap' for _, level, *_ in evidence)
                for gene, level, annotation, group, n_records in evidence:
                    seen_genes[category].add(gene)
                    if level != 'Other gene overlap':
                        direct_genes[category].add(gene)
                    tx = annotation['Tx']
                    if tx and annotation['Tx_version']:
                        tx += '.' + annotation['Tx_version']
                    link_rows.append([cell, event.kind, event.status, gene, level, event.locus, event.size,
                                      '; '.join(event.ids), event.other, event.strict, annotation['ID'], annotation['AnnotSV_ID'],
                                      tx, annotation['Location'], annotation['Location2'], numeric(annotation['Overlapped_CDS_length']),
                                      numeric(annotation['Overlapped_CDS_percent']), n_records,
                                      group['group'], *group['abundance']])
            for (kind, status), count in sorted(statistics.items()):
                eligible_rows.append([cell, kind, status, *(count[k] for k in ('events', 'annotated', 'split', 'linked', 'focused')),
                                      len(seen_genes[kind, status]), len(direct_genes[kind, status])])


    assert len(link_rows) == len({(r[0], r[3], r[7], r[18]) for r in link_rows})
    base['sv_event_join'] = {'summary': eligible_rows, 'links': link_rows}
    Path('ch5_sv_complete_data.json').write_text(json.dumps(base, ensure_ascii=False, allow_nan=False))
    print('event links', len(link_rows))
    for row in eligible_rows:
        if row[2] in ('Matched pair', 'Matched junction', 'Both orientations', 'One orientation'):
            print(row)
    for row in link_rows:
        if row[4] != 'Other gene overlap' and row[2] in ('Matched pair', 'Matched junction', 'Both orientations', 'One orientation'):
            print('Focused', row[:9], row[13:17])


if __name__ == "__main__":
    main()
