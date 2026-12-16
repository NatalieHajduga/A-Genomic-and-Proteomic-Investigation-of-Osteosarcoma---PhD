from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

from integrate_chapter5_sv_events import PAIRS, ROOT, UPLOAD, events_for, tsv


REFSEQ = UPLOAD / 'genes.RefSeq.sorted.bed'
INPUT = Path('ch5_unmatched_illumina_inputs')
CLASS_ORDER = ('DEL', 'DUP', 'INS', 'BND')
THRESHOLDS = (50, 1000, 10000, 100000, 1000000)
PROTEIN_CLASSES = {'Coding sequence overlap', 'Coding exon insertion site', 'Transcript breakpoint'}


@dataclass(frozen=True, slots=True)
class Transcript:
    start: int
    end: int
    gene: str
    accession: str
    coding_exons: tuple
    coding_length: int


@dataclass(frozen=True, slots=True)
class Call:
    cell: str
    platform: str
    kind: str
    size: int | None
    ids: tuple
    left: tuple
    right: tuple
    locus: str


class ChromosomeIndex:
    def __init__(self, transcripts):
        self.transcripts = sorted(transcripts, key=lambda item: item.start)
        self.starts = [t.start for t in self.transcripts]
        self.max_end = []
        furthest_end = 0
        for t in self.transcripts:
            furthest_end = max(furthest_end, t.end)
            self.max_end.append(furthest_end)

    def overlaps(self, start, end):
        idx = bisect_left(self.starts, end) - 1
        while idx >= 0 and self.max_end[idx] > start:
            transcript = self.transcripts[idx]
            if transcript.end > start:
                yield transcript
            idx -= 1


def refseq_index():
    by_chrom = defaultdict(list)
    with REFSEQ.open(encoding='utf-8') as source:
        for line in source:
            chrom, start, end, strand, gene, tx, cds_start, cds_end, exon_starts, exon_ends = line.rstrip('\n').split('\t')
            start, end, cds_start, cds_end = map(int, (start, end, cds_start, cds_end))
            assert start < end and start <= cds_start <= cds_end <= end and strand in ('+', '-')
            exons = list(zip(map(int, exon_starts.rstrip(',').split(',')), map(int, exon_ends.rstrip(',').split(',')), strict=True))
            coding = tuple((max(a, cds_start), min(z, cds_end)) for a, z in exons if max(a, cds_start) < min(z, cds_end))
            by_chrom[chrom.removeprefix('chr')].append(Transcript(start, end, gene, tx, coding, sum(z-a for a,z in coding)))
    return {chrom: ChromosomeIndex(rows) for chrom, rows in by_chrom.items()}


def annotation(index, call):
    results = {}

    def add(tx, relation, length, point=''):
        candidate = (relation, length, tx, {point} if point else set())
        current = results.get(tx.gene)
        if current and point:
            candidate[3].update(current[3])
            current[3].add(point)
        if current is None or rank(candidate) < rank(current):
            results[tx.gene] = candidate

    def rank(value):
        relation, length, tx, _ = value
        return relation not in PROTEIN_CLASSES, -(length or 0), -tx.coding_length, tx.accession, tx.start

    if call.kind in ('DEL', 'DUP'):
        chrom, start = call.left
        _, end = call.right
        for tx in index[chrom].overlaps(start, end):
            bases = sum(max(0, min(end, z) - max(start, a)) for a, z in tx.coding_exons)
            add(tx, 'Coding sequence overlap' if bases else 'Transcript span overlap', bases)
    else:
        for chrom, pos in sorted({call.left, call.right}):
            for tx in index[chrom].overlaps(pos, pos + 1):
                if not tx.start < pos < tx.end:
                    continue
                coding = any(a < pos < z for a, z in tx.coding_exons)
                if call.kind == 'INS':
                    relation = 'Coding exon insertion site' if coding else 'Insertion site within transcript'
                else:
                    relation = 'Transcript breakpoint'
                add(tx, relation, None, f'chr{chrom}:{pos}')
    return results


def parse_endpoint(text):
    chrom, pos, _ = text.split(':')
    return chrom.removeprefix('chr'), int(pos)


def illumina_calls():
    for row in tsv(INPUT / 'unmatched_illumina_interval_and_insertion_calls.tsv'):
        cell, kind, chrom = row['Cell line'], row['SV class'], row['Chromosome']
        start, end = int(row['POS']), int(row['END or insertion position'])
        chr_id = chrom.removeprefix('chr')
        yield Call(cell, 'Illumina', kind, int(row['Absolute SVLEN']), (row['Manta ID'],), (chr_id, start),
                   (chr_id, end), f'{chrom}:{start}' + (f'–{end}' if start != end else ''))
    junctions = defaultdict(list)
    for row in tsv(INPUT / 'unmatched_illumina_interchromosomal_junction_map.tsv'):
        key = row['Cell line'], row['Junction end 1'], row['Junction end 2']
        junctions[key].append(row['Manta ID'])
    for (cell, left, right), ids in junctions.items():
        yield Call(cell, 'Illumina', 'BND', None, tuple(sorted(ids)), parse_endpoint(left), parse_endpoint(right), f'{left} / {right}')


def flags_and_group_data(data):
    groups = defaultdict(list)
    for row in data['inventory']:
        if row['retained'] and row['label']:
            groups[row['cell'], row['label'].casefold()].append(row)
    return groups


def main():
    reference = refseq_index()
    data = json.loads(Path('ch5_sv_complete_data.json').read_text())
    legacy = json.loads(Path('ch5_large_sv_data.json').read_text())
    protein_groups = flags_and_group_data(data)
    large_refs = defaultdict(set)
    for row in legacy['genes']:
        if row[1] == 'Unmatched ONT' and row[2] in ('DEL', 'DUP'):
            large_refs[row[0], row[4]].add(row[5])

    counters, genes_by_band, link_rows, ill_large_rows, ill_large_events, qc_rows = defaultdict(Counter), defaultdict(set), [], [], [], []

    def screen(call):
        overlapped = annotation(reference, call)
        group_matches = {gene: protein_groups[call.cell, gene.casefold()] for gene in overlapped
                         if (call.cell, gene.casefold()) in protein_groups}
        for threshold in ((0,) if call.kind == 'BND' else tuple(t for t in THRESHOLDS if call.size >= t)):
            key = call.cell, call.platform, call.kind, threshold
            count = counters[key]
            count['eligible'] += 1
            count['with_genes'] += bool(overlapped)
            count['event_gene'] += len(overlapped)
            count['with_protein'] += bool(group_matches)
            count['focused'] += any(overlapped[g][0] in PROTEIN_CLASSES for g in group_matches)
            genes_by_band[key].update(group_matches)

        ids = '; '.join(call.ids)
        for gene, matching_groups in sorted(group_matches.items()):
            relation, bp, tx, endpoints = overlapped[gene]
            for group in matching_groups:
                link_rows.append([call.cell, call.platform, call.kind, call.size, call.locus, ids, gene, relation,
                                  tx.accession, bp, 100 * bp / tx.coding_length if bp is not None and tx.coding_length else None,
                                  '; '.join(sorted(endpoints)), group['group'], *group['abundance']])
        if call.platform == 'Illumina' and (call.kind == 'BND' or call.size >= 1000):
            focused = sum(overlapped[g][0] in PROTEIN_CLASSES for g in group_matches)
            ill_large_events.append([call.cell, call.kind, call.size, call.locus, ids, len(overlapped), len(group_matches), focused])
            for gene, (relation, bp, tx, endpoints) in sorted(overlapped.items()):
                ill_large_rows.append([call.cell, call.kind, call.size, call.locus, ids, gene, relation, tx.accession, bp,
                                       100 * bp / tx.coding_length if bp is not None and tx.coding_length else None,
                                       '; '.join(sorted(endpoints)), len(group_matches.get(gene, []))])
        return overlapped, group_matches

    for cell, ont, illumina in PAIRS:
        stats = Counter()
        for event in events_for(ont, illumina):
            if event.kind not in CLASS_ORDER or event.status != 'Unmatched ONT':
                continue
            call = Call(cell, 'ONT', event.kind, event.size, event.ids, *event.endpoints, event.locus)
            overlapped, _ = screen(call)
            if event.kind in ('DEL', 'DUP') and event.size >= 1000:
                prior = large_refs[cell, event.ids[0]]
                observed = set(overlapped)
                stats['events'] += 1
                stats['equal_gene_sets'] += prior == observed
                stats['prior_gene_links'] += len(prior)
                stats['observed_gene_links'] += len(observed)
                stats['shared_gene_links'] += len(prior.intersection(observed))
        qc_rows.append([cell, *(stats[k] for k in ('events', 'equal_gene_sets', 'prior_gene_links', 'observed_gene_links', 'shared_gene_links'))])
    for call in illumina_calls():
        screen(call)

    for row in tsv(INPUT / 'unmatched_illumina_counts.tsv'):
        kind = 'BND' if row['SV class'].startswith('BND') else row['SV class']
        minimum = 0 if kind == 'BND' else 50
        assert counters[row['Cell line'], 'Illumina', kind, minimum]['eligible'] == int(row['All eligible unmatched'])
        if kind != 'BND':
            for threshold, label in zip(THRESHOLDS[1:], ('At least 1 kb', 'At least 10 kb', 'At least 100 kb', 'At least 1 Mb'), strict=True):
                assert counters[row['Cell line'], 'Illumina', kind, threshold]['eligible'] == int(row[label])
    for row in data['sv']['details']:
        distance, cls, cell, ont_eligible, _, matched, _ = row
        if distance != 500 or cell == 'hFOB 1.19':
            continue
        kind = {'Deletion': 'DEL', 'Duplication': 'DUP', 'Insertion': 'INS', 'Interchromosomal junction': 'BND'}[cls]
        assert counters[cell, 'ONT', kind, 0 if kind == 'BND' else 50]['eligible'] == ont_eligible - matched

    metrics = ('eligible', 'with_genes', 'event_gene', 'with_protein', 'focused')
    output_rows, totals = [], []
    for platform in ('ONT', 'Illumina'):
        for kind in CLASS_ORDER:
            for threshold in ((0,) if kind == 'BND' else THRESHOLDS):
                combined = Counter()
                identifiable = set()
                for cell, _, _ in PAIRS:
                    key = cell, platform, kind, threshold
                    count = counters[key]
                    output_rows.append([cell, platform, kind, threshold or None, *(count[k] for k in metrics), len(genes_by_band[key])])
                    combined.update(count)
                    identifiable.update((cell, symbol) for symbol in genes_by_band[key])
                totals.append([platform, kind, threshold or None, *(combined[k] for k in metrics), len(identifiable)])
    assert len(link_rows) == len({(r[0], r[1], r[5], r[6], r[12]) for r in link_rows})
    assert sum(row[5] for row in ill_large_events) == len(ill_large_rows)
    assert sum(row[6] for row in ill_large_events) == sum(bool(row[11]) for row in ill_large_rows)
    assert sum(row[4] for row in qc_rows) > 0

    Path('ch5_unmatched_refseq_results.json').write_text(json.dumps(dict(totals=totals, details=output_rows,
        links=link_rows, illumina_genes=ill_large_rows, illumina_events=ill_large_events, concordance=qc_rows,
        reference=dict(filename=REFSEQ.name, sha256=hashlib.file_digest(REFSEQ.open('rb'), 'sha256').hexdigest())),
        ensure_ascii=False, allow_nan=False), encoding='utf-8')
    print('Matched earlier ONT gene sets', qc_rows)
    print('Illumina event and gene detail', len(ill_large_events), len(ill_large_rows))
    print('Protein link rows', len(link_rows))
    for row in totals:
        if row[2] in (None, 50, 1000): print(row)
    for row in link_rows:
        if row[1] == 'Illumina' and row[7] in PROTEIN_CLASSES:
            print('ILL', row[:12])


if __name__ == '__main__':
    main()
