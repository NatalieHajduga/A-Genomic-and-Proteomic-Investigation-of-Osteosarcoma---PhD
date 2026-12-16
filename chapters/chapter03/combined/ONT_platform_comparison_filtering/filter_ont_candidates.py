#!/usr/bin/env python3
"""Audit and restrict completed ONT cancer PASS annotations for platform comparison.

Python 3.9+ standard library only. Source VCFs and tables are never changed.
The policy reproduces the supplied broader Illumina R classification/filter rules.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import sqlite3
import sys
import time
from collections import Counter
from contextlib import ExitStack
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation

VERSION = 'ont-platform-comparison-filtering-1.0.0'
SAMPLES = ('MG63_P5', 'U2OS_P9', 'Saos2_P17', 'HOS_P5')
KINDS = ('SNV', 'INDEL')
BASE = ['Chromosome', 'Position', 'REF', 'ALT', 'QUAL', 'FILTER', 'GT', 'GQ',
        'Read_depth', 'Sample_VAF', 'Allelic_depths']
STEPS = ['PASS', 'Protein_coding', 'Functional_annotation', 'VAF_gt_10_percent',
         'ALT_reads_ge_4', 'DP_ge_14', 'Population_AF_le_0_04',
         'NFE_AF_lt_0_01', 'Nonsynonymous', 'Flag_genes_excluded']
META = ['Comparison_sample', 'Comparison_source_type', 'Comparison_variant_type',
        'Comparison_first_consequence', 'Comparison_classification',
        'Comparison_max_population_AF', 'Comparison_max_NFE_AF',
        'Comparison_flag_gene', 'Comparison_missing_population_AF',
        'Comparison_missing_NFE_AF', 'Comparison_AD_sum_exceeds_DP',
        'Comparison_AF_AD_disagreement_gt_5pp', 'Comparison_failure_reasons',
        'Comparison_retained_flags_included', 'Comparison_retained_flags_excluded']


def stamp():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for b in iter(lambda: handle.read(1048576), b''):
            h.update(b)
    return h.hexdigest()


def open_text(path):
    return gzip.open(path, 'rt', newline='') if str(path).endswith('.gz') else Path(path).open(newline='')


def missing(value):
    return value in ('', '.', '-', None)


def number(value, label, integer=False):
    if missing(value):
        return None
    try:
        result = Decimal(value)
    except InvalidOperation:
        raise ValueError(f'{label}: invalid numeric value {value!r}') from None
    if not result.is_finite() or result < 0 or (integer and result != result.to_integral_value()):
        raise ValueError(f'{label}: expected a finite non-negative {"integer" if integer else "number"}')
    return result


def frequency(value, label):
    n = number(value, label)
    if n is not None and n > 1:
        raise ValueError(f'{label}: allele frequency must be on the 0-1 scale')
    return n


def key_of(row):
    return (row['Chromosome'], row['Position'], row['REF'], row['ALT'])


def classify(term, kind, policy):
    # The supplied R script classifies the FIRST consequence, not the worst one.
    if term == 'frameshift_variant':
        return {'DEL': 'Frame_Shift_Del', 'INS': 'Frame_Shift_Ins'}.get(kind, 'Frame_Shift')
    return policy['consequence_mapping'].get(term, 'Other')


def evaluate(row, policy, flags, sample, source_kind):
    ref, alt = row['REF'], row['ALT']
    if not re.fullmatch(r'[ACGTN]+', ref) or not re.fullmatch(r'[ACGTN]+', alt) or ref == alt:
        raise ValueError(f'Unsupported REF/ALT representation: {key_of(row)}')
    kind = ('SNV' if len(ref) == len(alt) == 1 else
            'MNV' if len(ref) == len(alt) else 'INS' if len(alt) > len(ref) else 'DEL')
    if (source_kind == 'SNV' and kind != 'SNV') or (source_kind == 'INDEL' and kind == 'SNV'):
        raise ValueError(f'Unexpected variant type in {source_kind} input: {key_of(row)}')
    dp = number(row['Read_depth'], 'DP', integer=True)
    af = frequency(row['Sample_VAF'], 'sample AF')
    ad = row['Allelic_depths'].split(',')
    if missing(row['Allelic_depths']):
        ref_count, alt_count = None, None
    elif len(ad) == 2:
        ref_count, alt_count = (number(v, 'AD', integer=True) for v in ad)
    else:
        raise ValueError(f'Expected biallelic AD at {key_of(row)}')
    pop = [frequency(row['VEP_' + f], f) for f in policy['population_fields']]
    nfe = [frequency(row['VEP_' + f], f) for f in policy['nfe_fields']]
    popmax = max((v for v in pop if v is not None), default=None)
    nfemax = max((v for v in nfe if v is not None), default=None)
    term = re.split('[&,]', row['VEP_Consequence'])[0]
    classification = classify(term, kind, policy)
    flag = row['VEP_SYMBOL'] in flags
    decisions = [
        row['FILTER'] == 'PASS',
        row['VEP_BIOTYPE'] == 'protein_coding',
        classification == 'Splice_Site' or not missing(row['VEP_HGVSp']),
        af is not None and af > Decimal(str(policy['minimum_vaf_exclusive'])),
        alt_count is not None and alt_count >= policy['minimum_alt_reads'],
        dp is not None and dp >= policy['minimum_depth'],
        popmax is None or popmax <= Decimal(str(policy['maximum_population_af_inclusive'])),
        nfemax is None or nfemax < Decimal(str(policy['maximum_nfe_af_exclusive'])),
        classification in policy['nonsynonymous_classes'],
        not flag,
    ]
    fails = [name for name, passed in zip(STEPS, decisions) if not passed]
    adsum = ref_count + alt_count if ref_count is not None and alt_count is not None else None
    disagreement = (af is not None and adsum is not None and adsum > 0 and
                    abs(af - alt_count / adsum) > Decimal('0.05'))
    values = [sample, source_kind, kind, term, classification,
              '.' if popmax is None else str(popmax), '.' if nfemax is None else str(nfemax),
              str(flag), str(popmax is None), str(nfemax is None),
              str(adsum is not None and dp is not None and adsum > dp), str(disagreement),
              ';'.join(fails) or 'NONE', str(all(decisions[:-1])), str(all(decisions))]
    return dict(zip(META, values)), decisions


def tsv(path, fields, rows):
    with Path(path).open('w', newline='') as h:
        w = csv.writer(h, delimiter='\t', lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)


def choose_table(ont, prefix):
    plain = ont / 'annotations' / f'{prefix}_VEP_preferred_annotations.tsv'
    candidates = [p for p in (plain, Path(str(plain) + '.gz')) if p.is_file()]
    if len(candidates) != 1:
        raise ValueError(f'Expected exactly one preferred table, plain or gzip: {plain}')
    return candidates[0]


def run(sample, ont, output, package):
    start = time.monotonic()
    if sample not in SAMPLES:
        raise ValueError('This package is for the four ONT cancer samples; hFOB requires separate processing.')
    ont, output, package = (Path(x).resolve() for x in (ont, output, package))
    if output.exists():
        raise FileExistsError(f'Existing output retained: {output}')
    policy = json.loads((package / 'comparison_policy.json').read_text())
    with (package / 'historical_55_genes.tsv').open() as h:
        flags = {r['SYMBOL'] for r in csv.DictReader(h, delimiter='\t')}
    if len(flags) != 55:
        raise ValueError('Expected 55 distinct historical flag genes')
    inputs = {}
    for kind in KINDS:
        prefix = f'{sample}_ONT_clairs_to_{kind}_PASS'
        vcf = ont / 'annotations' / f'{prefix}_VEP.vcf.gz'
        table = choose_table(ont, prefix)
        if not vcf.is_file() or not vcf.stat().st_size or not table.stat().st_size:
            raise ValueError(f'Missing or empty annotation input: {vcf} or {table}')
        inputs[kind] = {'vcf': vcf, 'table': table}
    output.parent.mkdir(parents=True, exist_ok=True)
    lock = output.with_name(output.name + '.lock')
    lock_fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    os.close(lock_fd)
    partial = output.with_name(output.name + f'.partial.{os.getpid()}')
    conn = None
    try:
        if output.exists():
            raise FileExistsError(f'Existing output retained: {output}')
        partial.mkdir()
        manifest = {'version': VERSION, 'sample': sample, 'ont': str(ont), 'started': stamp(),
                    'python': sys.version, 'policy': policy, 'inputs': {},
                    'scope': 'Selected VEP annotation; cancer tumour-only PASS small variants; no SV or hFOB filtering',
                    'script_sha256': sha(package / 'filter_ont_candidates.py'),
                    'flag_list_sha256': sha(package / 'historical_55_genes.tsv')}
        cumulative, failures, counts, diagnostics = [], [], Counter(), []
        csv.field_size_limit(2**31 - 1)
        for kind, files in inputs.items():
            print(f'{kind}: reconciling preferred annotations and annotated PASS VCF...', flush=True)
            manifest['inputs'][kind] = {k: {'path': str(p), 'sha256': sha(p)} for k, p in files.items()}
            dbpath = partial / 'reconciliation.sqlite'
            conn = sqlite3.connect(dbpath)
            conn.execute('CREATE TABLE pref (chrom TEXT,pos TEXT,ref TEXT,alt TEXT,payload TEXT,seen INTEGER DEFAULT 0,PRIMARY KEY(chrom,pos,ref,alt))')
            with open_text(files['table']) as h:
                reader = csv.DictReader(h, delimiter='\t')
                fields = reader.fieldnames or []
                required = BASE + ['VEP_' + f for f in policy['population_fields']] + [
                    'VEP_Consequence', 'VEP_BIOTYPE', 'VEP_HGVSp', 'VEP_SYMBOL', 'VEP_PICK', 'VEP_IMPACT']
                if len(fields) != len(set(fields)) or set(META) & set(fields):
                    raise ValueError('Duplicate or conflicting input table columns')
                absent = sorted(set(required) - set(fields))
                if absent:
                    raise ValueError(f'{kind}: missing table columns: {absent}')
                table_count = 0
                for row in reader:
                    if None in row or any(v is None for v in row.values()):
                        raise ValueError('Malformed preferred table row')
                    if row['VEP_PICK'] != '1':
                        raise ValueError('Every preferred table row must have VEP_PICK=1')
                    try:
                        conn.execute('INSERT INTO pref(chrom,pos,ref,alt,payload) VALUES (?,?,?,?,?)',
                                     (*key_of(row), json.dumps(row)))
                    except sqlite3.IntegrityError:
                        raise ValueError(f'Duplicate preferred allele key: {key_of(row)}') from None
                    table_count += 1
                conn.commit()
            kept = Counter()
            failcounts = Counter()
            diagcounts = Counter()
            records = 0
            with ExitStack() as stack:
                writers = {}
                for branch in ('all_PASS_audit', 'restricted_flags_retained', 'restricted_flags_excluded'):
                    handle = stack.enter_context(gzip.open(partial / f'{sample}_{kind}_{branch}.tsv.gz', 'wt', newline=''))
                    writer = csv.DictWriter(handle, fieldnames=fields + META, delimiter='\t', lineterminator='\n')
                    writer.writeheader()
                    writers[branch] = writer
                vcf = stack.enter_context(open_text(files['vcf']))
                csq_fields = None
                sample_checked = False
                for line in vcf:
                    if line.startswith('##INFO=<ID=CSQ,'):
                        match = re.search(r'Format: ([^\"]+)', line)
                        if match:
                            csq_fields = match.group(1).split('|')
                        continue
                    if line.startswith('#CHROM'):
                        columns = line.rstrip('\r\n').split('\t')
                        if len(columns) != 10 or columns[9] != sample:
                            raise ValueError(f'VCF sample must be exactly {sample}')
                        sample_checked = True
                        continue
                    if line.startswith('#'):
                        continue
                    if not sample_checked or not csq_fields or 'PICK' not in csq_fields:
                        raise ValueError('VCF sample header or CSQ/PICK definition missing')
                    f = line.rstrip('\r\n').split('\t')
                    if len(f) != 10 or f[6] != 'PASS' or ',' in f[4]:
                        raise ValueError('Expected one sample and biallelic PASS VCF records')
                    number(f[1], 'Position', integer=True)
                    key = (f[0], f[1], f[3], f[4])
                    hit = conn.execute('SELECT payload,seen FROM pref WHERE chrom=? AND pos=? AND ref=? AND alt=?', key).fetchone()
                    if hit is None or hit[1]:
                        raise ValueError(f'Missing preferred allele or duplicate VCF key: {key}')
                    row = json.loads(hit[0])
                    sf = dict(zip(f[8].split(':'), f[9].split(':')))
                    checks = {'QUAL': f[5], 'FILTER': f[6], 'GT': sf.get('GT', '.'), 'GQ': sf.get('GQ', '.'),
                              'Read_depth': sf.get('DP', '.'), 'Sample_VAF': sf.get('AF', '.'),
                              'Allelic_depths': sf.get('AD', '.')}
                    for name, value in checks.items():
                        if row[name] != value:
                            raise ValueError(f'{key}: preferred table differs from VCF in {name}')
                    info = dict(x.split('=', 1) for x in f[7].split(';') if '=' in x)
                    picks = []
                    for entry in info.get('CSQ', '').split(','):
                        values = entry.split('|')
                        if len(values) > len(csq_fields):
                            raise ValueError(f'Malformed CSQ at {key}')
                        values += [''] * (len(csq_fields) - len(values))
                        annotation = dict(zip(csq_fields, values))
                        if annotation['PICK'] == '1':
                            picks.append(annotation)
                    if len(picks) != 1:
                        raise ValueError(f'{key}: expected exactly one PICK annotation')
                    for name, value in picks[0].items():
                        if row.get('VEP_' + name) != value:
                            raise ValueError(f'{key}: preferred annotation differs from CSQ in {name}')
                    meta, decisions = evaluate(row, policy, flags, sample, kind)
                    combined = {**row, **meta}
                    writers['all_PASS_audit'].writerow(combined)
                    passing = True
                    for step, decision in zip(STEPS, decisions):
                        passing = passing and decision
                        kept[step] += int(passing)
                        failcounts[step] += int(not decision)
                    for branch, accepted in [('restricted_flags_retained', all(decisions[:-1])),
                                             ('restricted_flags_excluded', all(decisions))]:
                        if accepted:
                            writers[branch].writerow(combined)
                            counts[(branch, meta['Comparison_variant_type'])] += 1
                            counts[(branch, 'TOTAL')] += 1
                            counts[(branch, 'Impact:' + (row['VEP_IMPACT'] or 'Unspecified'))] += 1
                            counts[(branch, 'Class:' + meta['Comparison_classification'])] += 1
                    for field in META[8:12]:
                        diagcounts[field] += int(meta[field] == 'True')
                    conn.execute('UPDATE pref SET seen=1 WHERE chrom=? AND pos=? AND ref=? AND alt=?', key)
                    records += 1
                    if records % 10000 == 0:
                        print(f'{kind}: {records:,} PASS records audited', flush=True)
                if not sample_checked or not csq_fields:
                    raise ValueError('Missing VCF headers')
                unseen = conn.execute('SELECT count(*) FROM pref WHERE seen=0').fetchone()[0]
                if unseen or records != table_count:
                    raise ValueError(f'{kind}: table/VCF record counts differ ({table_count}, {records}, unseen={unseen})')
            conn.close()
            conn = None
            dbpath.unlink()
            manifest['inputs'][kind]['reconciled_records'] = records
            cumulative.extend((kind, step, kept[step]) for step in STEPS)
            failures.extend((kind, step, failcounts[step]) for step in STEPS)
            diagnostics.extend((kind, name, value) for name, value in sorted(diagcounts.items()))
            print(f'{kind}: input {records:,}; restricted {kept["Nonsynonymous"]:,}; flags excluded {kept["Flag_genes_excluded"]:,}', flush=True)
        tsv(partial / 'cumulative_filter_counts.tsv', ['Source_type', 'Step', 'Records_remaining'], cumulative)
        tsv(partial / 'independent_failure_counts.tsv', ['Source_type', 'Criterion', 'Records_failing'], failures)
        tsv(partial / 'diagnostic_counts.tsv', ['Source_type', 'Diagnostic', 'Records'], diagnostics)
        summary = []
        for branch in ('restricted_flags_retained', 'restricted_flags_excluded'):
            for category in ('SNV', 'INS', 'DEL', 'MNV', 'TOTAL'):
                summary.append((sample, branch, category, counts[(branch, category)]))
        tsv(partial / 'sample_variant_counts.tsv', ['Sample', 'Subset', 'Variant_type', 'Records'], summary)
        tsv(partial / 'consequence_counts.tsv', ['Sample', 'Subset', 'Category', 'Records'],
            [(sample, b, cat, count) for (b, cat), count in sorted(counts.items()) if cat.startswith(('Impact:', 'Class:'))])
        for path in partial.glob('*.tsv.gz'):
            with gzip.open(path, 'rt') as handle:
                lines = sum(1 for _ in handle) - 1
            for source_kind in KINDS:
                prefix = f'{sample}_{source_kind}_'
                if path.name.startswith(prefix):
                    branch = path.name[len(prefix):-len('.tsv.gz')]
                    expected = (manifest['inputs'][source_kind]['reconciled_records'] if branch == 'all_PASS_audit' else
                                next(n for k, step, n in cumulative if k == source_kind and step ==
                                     ('Nonsynonymous' if branch == 'restricted_flags_retained' else 'Flag_genes_excluded')))
                    if lines != expected:
                        raise ValueError(f'Output row-count mismatch: {path.name}')
        manifest.update({'status': 'COMPLETED', 'finished': stamp(), 'elapsed_seconds': round(time.monotonic() - start, 3)})
        manifest['outputs'] = {p.name: {'sha256': sha(p), 'bytes': p.stat().st_size} for p in sorted(partial.iterdir()) if p.is_file()}
        (partial / 'run_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
        (partial / 'COMPLETED.txt').write_text(f'{VERSION}\n{sample}\n{stamp()}\n')
        if output.exists():
            raise FileExistsError(f'Existing output retained: {output}')
        partial.rename(output)
        print(f'ONT restricted catalogue checks: PASSED\nOutput: {output}\nElapsed: {(time.monotonic()-start)/60:.1f} min', flush=True)
        return output
    except BaseException as error:
        if conn is not None:
            conn.close()
        if partial.is_dir():
            (partial / 'FAILED.txt').write_text(f'{stamp()}\n{type(error).__name__}: {error}\n')
            print(f'Incomplete diagnostic output retained: {partial}', file=sys.stderr)
        raise
    finally:
        lock.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', required=True, choices=SAMPLES)
    parser.add_argument('--ont', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, lambda *_: (_ for _ in ()).throw(KeyboardInterrupt('Terminated')))
    try:
        run(args.sample, args.ont, args.output, Path(__file__).resolve().parent)
    except (ValueError, OSError, sqlite3.Error, KeyboardInterrupt) as error:
        print(f'ONT restricted filtering stopped: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
