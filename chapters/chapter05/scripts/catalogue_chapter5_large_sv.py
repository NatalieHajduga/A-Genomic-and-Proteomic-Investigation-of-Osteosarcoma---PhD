from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

from integrate_chapter5_sv_events import PAIRS, ROOT, UPLOAD, classify, events_for, numeric, simple, tsv


MIN_LENGTH = 1000
CLASSES = ('DEL', 'DUP', 'INS')
THRESHOLDS = (1000, 10000, 100000, 1000000)


def annotations(path, kept_ids):
    by_id = defaultdict(lambda: defaultdict(list))
    seen = set()
    fields = ('ID', 'Annotation_mode', 'Gene_name', 'SV_chrom', 'SV_start', 'SV_end', 'SV_type',
              'Tx', 'Tx_version', 'Overlapped_CDS_length', 'Overlapped_CDS_percent',
              'Location', 'Location2', 'AnnotSV_ID', 'HGNC_gene_ID')
    with path.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.reader(stream, delimiter='\t', quoting=csv.QUOTE_NONE)
        header = next(reader)
        indices = [header.index(key) for key in fields]
        for raw in reader:
            identifier, mode, name = (raw[i] for i in indices[:3])
            if identifier not in kept_ids:
                continue
            seen.add(identifier)
            for gene in name.split(';'):
                gene = gene.strip()
                if not gene or gene in ('.', '-', 'NA'):
                    continue
                rows = by_id[identifier][gene]
                if mode == 'split':
                    rows.append(dict(zip(fields, (raw[i] for i in indices))))
    return by_id, seen


def relationship(event, records):
    if not records:
        return 'Gene listed in full record', {}
    labelled = [(classify(event, row), row) for row in records]
    level, row = min(labelled, key=lambda item: (
        item[0] == 'Other gene overlap', -(numeric(item[1]['Overlapped_CDS_length']) or 0),
        item[1]['AnnotSV_ID'], item[1]['Tx'],
    ))
    if level == 'Other gene overlap':
        level = 'Insertion site overlap' if event.kind == 'INS' else 'Gene overlap outside CDS'
    return level, row


def count_rows(event_rows):
    results = []
    for size in THRESHOLDS:
        for status in ('Matched pair', 'Unmatched ONT', 'Unmatched Illumina'):
            for kind in CLASSES:
                events = [r for r in event_rows if r[1:3] == [status, kind] and r[3] >= size]
                annotated = [r for r in events if r[9] in ('Gene annotation', 'No overlapping gene listed')]
                observed = [r for r in events if r[10] is not None]
                results.append([size, status, kind, len(events), len(annotated) if observed else None,
                                sum(r[10] > 0 for r in observed) if observed else None,
                                sum(r[12] > 0 for r in observed) if observed else None,
                                sum(r[13] > 0 for r in observed) if observed else None])
    return results


data = json.loads(Path('ch5_sv_complete_data.json').read_text())
event_rows, gene_rows, protein_rows, sources = [], [], [], []
matched_coding = defaultdict(set)
for cell, ont, illumina in PAIRS:
    events = [e for e in events_for(ont, illumina) if e.kind in CLASSES and e.size >= MIN_LENGTH]
    events.sort(key=lambda e: (e.status != 'Matched pair', CLASSES.index(e.kind), e.endpoints, e.ids))
    path, = UPLOAD.glob(f'{ont}_ONT_sniffles2_PASS_AnnotSV_corrected*.tsv')
    by_id, seen = annotations(path, {e.ids[0] for e in events})
    sources.append([cell, path.name, next(r[2] for r in data['sources'] if r[:2] == [cell, 'Proteomics']),
                    f'{ont}_ONT_sniffles2_PASS.vcf', f'{illumina}_manta_PASS.vcf.gz'])

    proteins = defaultdict(list)
    for group in data['inventory']:
        if group['cell'] == cell and group['retained'] and group['label']:
            proteins[group['label'].upper()].append(group)

    for event in events:
        identifier = event.ids[0]
        called_genes = by_id.get(identifier, {})
        evidence_status = 'Gene annotation' if called_genes else 'No overlapping gene listed' if identifier in seen else 'No AnnotSV record'
        cds, found, coding_found, symbol_set = 0, 0, 0, set()
        for gene, records in sorted(called_genes.items()):
            assert gene.upper() not in symbol_set, (identifier, gene)
            symbol_set.add(gene.upper())
            level, record = relationship(event, records)
            is_coding = level in ('Coding interval', 'Coding exon site')
            groups = proteins.get(gene.upper(), [])
            cds += is_coding
            found += bool(groups)
            coding_found += is_coding and bool(groups)
            transcript = record.get('Tx', '')
            if transcript and record.get('Tx_version'):
                transcript += '.' + record['Tx_version']
            row = [cell, event.status, event.kind, event.size, identifier, gene, level, transcript,
                   numeric(record.get('Overlapped_CDS_length')), numeric(record.get('Overlapped_CDS_percent')),
                   len(groups), record.get('Location', ''), record.get('Location2', ''),
                   record.get('HGNC_gene_ID', '')]
            gene_rows.append(row)
            if event.status == 'Matched pair' and event.kind in ('DEL', 'DUP') and is_coding:
                matched_coding[cell, gene].add(event.kind)
            for group in groups:
                protein_rows.append([*row[:7], event.locus, group['group'], *group['abundance'], None])
        event_rows.append([cell, event.status, event.kind, event.size, event.locus, identifier, event.other,
                           event.strict, 'Yes' if event.other and event.other == event.strict else 'No',
                           evidence_status, len(called_genes), cds, found, coding_found])

    illumina_matches = {r['Illumina_ID'] for r in tsv(ROOT / illumina / '01/matches.tsv') if r['Distance_bp'] == '500'}
    calls, _ = simple['read_vcf'](UPLOAD / f'{illumina}_manta_PASS.vcf.gz', illumina, 50)
    for kind in CLASSES:
        for call in calls[kind]:
            if call.identifier not in illumina_matches and call.length >= MIN_LENGTH:
                locus = f'chr{call.chrom}:{call.pos}' + (f'–{call.end}' if call.end != call.pos else '')
                event_rows.append([cell, 'Unmatched Illumina', kind, call.length, locus, '', call.identifier, '', '',
                                   'Illumina gene annotation unavailable', None, None, None, None])

for row in protein_rows:
    if matched_coding[row[0], row[5]] == {'DEL', 'DUP'}:
        row[12] = 'Coding overlap with matched DEL and DUP'
for row in gene_rows:
    row.append('Yes' if matched_coding.get((row[0], row[5])) == {'DEL', 'DUP'} else 'No')

assert len({(r[0], r[4], r[5]) for r in gene_rows}) == len(gene_rows)
assert sum(r[10] or 0 for r in event_rows) == len(gene_rows)
assert sum(r[10] for r in gene_rows) == len(protein_rows)
assert sum(r[12] or 0 for r in event_rows) == sum(r[10] > 0 for r in gene_rows)
prior = [r for r in data['sv_event_join']['links'] if r[1] in CLASSES and r[6] >= MIN_LENGTH and r[4] != 'Other gene overlap']
prior_keys = {(r[0], r[7], r[3], r[18]) for r in prior}
current_keys = {(r[0], r[4], r[5], r[8]) for r in protein_rows if r[6] in ('Coding interval', 'Coding exon site')}
assert prior_keys == current_keys, (prior_keys - current_keys, current_keys - prior_keys)
assert {(r[0],r[5]) for r in protein_rows if r[12]} >= {('HOS', 'H2AX')}
counts = count_rows(event_rows)
Path('ch5_large_sv_data.json').write_text(json.dumps(dict(events=event_rows, genes=gene_rows,
    proteins=protein_rows, summary=counts, sources=sources), ensure_ascii=False, allow_nan=False), encoding='utf-8')
print('Rows', len(event_rows), len(gene_rows), len(protein_rows))
for t in THRESHOLDS:
    for s in ('Matched pair', 'Unmatched ONT', 'Unmatched Illumina'):
        for row in counts:
            if row[:2] == [t,s]: print(row)
relevant = [r for r in gene_rows if r[1] == 'Matched pair']
print('Matched gene-event links', len(relevant), 'distinct symbols', len({r[5] for r in relevant}),
      'coding links', sum(r[6] in ('Coding interval', 'Coding exon site') for r in relevant))
print('Matched gene labels with proteins', sorted({r[5] for r in relevant if r[10] > 0}))
print('HOS 9p21', [r[:11] for r in relevant if r[4] == 'Sniffles2.DEL.9ABS8' and r[0] == 'HOS'])
