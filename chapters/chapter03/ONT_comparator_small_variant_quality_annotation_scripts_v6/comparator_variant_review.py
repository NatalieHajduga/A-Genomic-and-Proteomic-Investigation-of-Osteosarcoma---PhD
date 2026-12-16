"""Streaming comparator review catalogue; no calling, filtering or somatic inference.

Run through 08_comparator_variant_catalogue.sh in the existing comparator folder.
Shared review rules are copied unchanged from the cancer summary package.
"""
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from datetime import datetime, timezone
import gzip
from itertools import zip_longest
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import comparator_review_rules as rules
from comparator_tables import BASE_FIELDS, EXTRA_FIELDS, FLAGS, SOURCE_TAGS, Metrics

VERSION = 'comparator-review-1.0.1'
POP_ORDER = {'Below_review_frequency': 0, 'Unreported': 1, 'At_or_above_review_frequency': 2}
SOURCE_COLUMNS = ['Sample_ID', 'VCF_ID', 'Caller_FORMAT', 'Caller_sample_values', 'Source_INFO',
                  *SOURCE_TAGS, *FLAGS, 'Duplicate_source_evidence_VCF',
                  'VEP_run_warning_lines', 'VEP_run_warning_status']
GENE_COLUMNS = ['Gene_symbol_exact_match', 'SNV_records_any_annotation',
    'INDEL_records_any_annotation', 'SV_original_records_gene_overlap',
    'Small_records_coding_or_splice_review', 'SV_original_records_CDS_overlap',
    'Small_and_SV_gene_annotations_present', 'Ensembl_gene_IDs', 'HGNC_IDs_VEP',
    'HGNC_IDs_AnnotSV_raw', 'Identifier_mapping_status', 'Small_record_links_table',
    'SV_original_record_IDs', 'Manual_review_status', 'Manual_review_notes']


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_json(path):
    return json.loads(Path(path).read_text())


def verify(path, expected, tracked):
    path = Path(path)
    require(path.is_file(), 'Required input missing: ' + str(path))
    stat = path.stat()
    require(rules.provenance(path)['sha256'] == expected, 'Input checksum changed: ' + str(path))
    tracked[str(path)] = (stat.st_size, stat.st_mtime_ns, expected)
    return path


def completed(path, sample):
    m = load_json(path)
    require(m.get('status') == 'completed' and m.get('sample') == sample,
            'Completed sample matched manifest required: ' + str(path))
    return m


def resolve_inputs(ont, sample, table_stage, tracked):
    table_path = table_stage / 'tables_manifest.json'
    tables = completed(table_path, sample)
    verify(table_path, rules.provenance(table_path)['sha256'], tracked)
    vpath = verify(tables['vep_manifest'], tables['vep_manifest_sha256'], tracked)
    vep = completed(vpath, sample)
    cat_path = verify(vep['catalogue_manifest'], vep['catalogue_manifest_sha256'], tracked)
    cat = completed(cat_path, sample)
    require(cat['ready_for_annotation'] and cat['remaining_duplicate_keys'] == 0,
            'Completed unique allele catalogue is required.')
    require(cat['unique_normalised_alleles'] == sum(cat['type_counts'].values()),
            'Unique source allele accounting differs.')
    require(cat['unique_normalised_alleles'] + cat['redundant_records_retained_in_evidence']
            + cat['reference_unresolved_alleles'] == cat['total_retained_source_allele_records'],
            'Complete source allele accounting differs.')
    count_sources = {'Table': tables['record_counts'], 'VEP': vep['annotated_record_counts'],
                     'Unique catalogue': cat['type_counts']}
    for label, values in count_sources.items():
        require({'SNV', 'INDEL'} <= values.keys(), label + ': SNV/INDEL counts missing.')
        require(not (values.keys() - {'SNV', 'INDEL', 'OTHER'}), label + ': unexpected allele count categories.')
        require(all(type(v) is int and v >= 0 for v in values.values()), label + ': invalid allele counts.')
        require(values.get('OTHER', 0) == 0, label + ': OTHER alleles require separate review before this stage.')
    for kind in ['SNV', 'INDEL']:
        require(tables['record_counts'][kind] == vep['annotated_record_counts'][kind] == cat['type_counts'][kind],
                kind + ': Table, VEP and unique catalogue allele counts differ: ' +
                json.dumps({label: values[kind] for label, values in count_sources.items()}))
    for key in ['duplicate_evidence', 'reference_unresolved']:
        verify(cat[key + '_vcf'], cat[key + '_sha256'], tracked)
    types = {}
    for kind in ['SNV', 'INDEL']:
        tm_path = Path(tables['type_manifests'][kind])
        tm = completed(tm_path, sample)
        verify(tm_path, rules.provenance(tm_path)['sha256'], tracked)
        am_path = Path(vep['type_manifests'][kind])
        am = completed(am_path, sample)
        verify(am_path, rules.provenance(am_path)['sha256'], tracked)
        require(tm['variant_type'] == am['variant_type'] == kind, 'Manifest variant type differs.')
        require(tm['variant_records'] == tm['preferred_rows'] == cat['type_counts'][kind],
                'Preferred annotation count differs from the unique allele catalogue.')
        require(tm['inputs']['annotated_sha256'] == am['annotated_sha256'],
                'VEP and table source checksum differs.')
        require(tm['inputs']['manifest_sha256'] == tracked[str(am_path)][2],
                'VEP type manifest differs from table export provenance.')
        require(Path(am['input_vcf']) == Path(cat['files'][kind]), 'VEP source differs from allele catalogue.')
        require(Path(am['annotated_vcf']) == Path(vep['files'][kind]), 'VEP annotation path differs.')
        annotated = verify(am['annotated_vcf'], am['annotated_sha256'], tracked)
        preferred = verify(tm['files']['preferred_annotations'], tm['sha256']['preferred_annotations'], tracked)
        require(str(preferred) == tables['files'][kind]['preferred_annotations'], 'Preferred table paths differ.')
        warning = tm['warning']
        require(warning == tables['warning_review'][kind], 'Table warning provenance differs.')
        if warning['path']:
            verify(warning['path'], warning['sha256'], tracked)
        require(warning['nonempty_lines'] == am['warning_nonempty_lines'], 'VEP warning counts differ.')
        types[kind] = dict(annotated=annotated, preferred=preferred, manifest=tm,
                           warning=warning, expected=cat['type_counts'][kind])
    # These checks link all source evidence to the immutable upstream catalogue.
    # Source/caller fields are also compared record by record below.
    return cat, types


def review_row(kind, index, f, info, sf, schema, previous, sample, criteria):
    require(',' not in f[4], 'Expected a biallelic allele.')
    require(('SNV' if len(f[3]) == len(f[4]) == 1 else 'INDEL' if len(f[3]) != len(f[4]) else 'OTHER') == kind,
            'Variant type differs from catalogue section.')
    key = (f[0], f[1], f[3], f[4])
    require(tuple(previous[k] for k in ['Chromosome', 'Position', 'REF', 'ALT']) == key,
            'Preferred table and annotated VCF allele/order differ.')
    require(previous['Sample_ID'] == sample and previous['Variant_type'] == kind,
            'Preferred table sample/type differs.')
    require(previous['Allele_key'] == ':'.join(key), 'Preferred allele key differs.')
    annotations = rules.csq_annotations(info, schema)
    picks = [e for e in annotations if e['PICK'] == '1']
    require(len(picks) == 1, 'Expected exactly one PICK annotation per unique allele.')
    pick = picks[0]
    require(all(previous['VEP_' + k] == pick[k] for k in schema), 'Preferred VEP values differ.')
    expected = dict(QUAL=f[5], FILTER=f[6], GT=sf.get('GT', '.'), GQ=sf.get('GQ', '.'),
                    Read_depth=sf.get('DP', '.'), Sample_VAF=sf.get('AF', '.'), Allelic_depths=sf.get('AD', '.'))
    require(all(previous[k] == v for k, v in expected.items()), 'Preferred caller metrics differ.')
    require(previous['VCF_ID'] == f[2] and previous['Caller_FORMAT'] == f[8]
            and previous['Caller_sample_values'] == f[9], 'Original caller fields differ.')
    original_info = dict(v.split('=', 1) if '=' in v else (v, None)
                         for v in previous['Source_INFO'].split(';') if v != '.')
    actual_info = dict(v.split('=', 1) if '=' in v else (v, None) for v in f[7].split(';') if v != '.')
    require(all(k in actual_info and actual_info[k] == v for k, v in original_info.items()),
            'Source INFO evidence differs.')
    require(all(previous[k] == info.get(k, '.') for k in SOURCE_TAGS), 'Source identifiers differ.')
    require(all(previous[k] == ('1' if k in actual_info else '0') for k in FLAGS), 'Duplicate evidence flags differ.')
    dp, af = rules.number(sf.get('DP', '.')), rules.number(sf.get('AF', '.'))
    ad = sf.get('AD', '.').split(',')
    alt = rules.number(ad[1]) if len(ad) == 2 else None
    flags = rules.technical_flags(dp, alt, criteria)
    observed = [rules.number(e['MAX_AF']) for e in annotations if e['MAX_AF'] not in rules.MISSING]
    require(all(0 <= x <= 1 for x in observed), 'Invalid population allele frequency.')
    maximum = max(observed) if observed else None
    population = ('Unreported' if maximum is None else 'Below_review_frequency'
                  if maximum < criteria['population_frequency_review_at_or_above'] else 'At_or_above_review_frequency')
    groups = [rules.annotation_group(e) for e in annotations]
    group = min(groups)
    genes = defaultdict(lambda: defaultdict(set))
    for e in annotations:
        symbol = e['SYMBOL']
        if symbol in rules.MISSING:
            continue
        genes[symbol]['Ensembl_IDs'].add(e['Gene'])
        genes[symbol]['HGNC_IDs_VEP'].add(e.get('HGNC_ID', ''))
        if rules.annotation_group(e).startswith(('P1', 'P2')):
            genes[symbol]['coding'].add(True)
    uid = f'{kind}:{index:08d}'
    row = dict(Record_ID=uid, Sample=sample, Variant_type=kind, Chromosome=f[0], Position=f[1],
        REF=f[3], ALT=f[4], QUAL=f[5], FILTER=f[6], GT=sf.get('GT', '.'), GQ=sf.get('GQ', '.'),
        Read_depth=sf.get('DP', '.'), Sample_VAF=sf.get('AF', '.'), Allelic_depths=sf.get('AD', '.'),
        Alternative_read_depth='' if alt is None else int(alt),
        Review_group_any_annotation=group, Review_group_preferred=rules.annotation_group(pick),
        Review_reason=rules.joined({g for g in groups if not g.startswith('P4')}) or 'Other annotation retained',
        Technical_review_flags=rules.joined(flags), MAX_AF_any_annotation='' if maximum is None else maximum,
        Population_context=population, Genes_any_annotation=rules.joined(genes),
        Ensembl_gene_IDs_any_annotation=rules.joined({e['Gene'] for e in annotations}),
        Consequences_any_annotation=rules.joined({t for e in annotations for t in e['Consequence'].split('&')}),
        Preferred_gene_symbol=pick['SYMBOL'], Preferred_Ensembl_gene_ID=pick['Gene'],
        Preferred_feature=pick.get('Feature', ''), Preferred_biotype=pick['BIOTYPE'],
        Preferred_consequence=pick['Consequence'], Preferred_impact=pick['IMPACT'],
        Preferred_HGVSc=pick.get('HGVSc', ''), Preferred_HGVSp=pick.get('HGVSp', ''),
        Preferred_MANE_SELECT=pick.get('MANE_SELECT', ''), Preferred_SIFT=pick.get('SIFT', ''),
        Preferred_PolyPhen=pick.get('PolyPhen', ''), Preferred_CLIN_SIG=pick.get('CLIN_SIG', ''),
        Preferred_SOMATIC=pick.get('SOMATIC', ''), Preferred_Existing_variation=pick.get('Existing_variation', ''),
        Annotation_count=len(annotations), Manual_review_status='Not reviewed', Manual_review_notes='')
    row.update({k: previous[k] for k in SOURCE_COLUMNS})
    row['Caller_evidence_interpretation'] = ('Display representative only; inspect all linked source records'
        if previous['COMPARATOR_REPRESENTATIVE_ONLY'] == '1' else 'Unique source allele evidence')
    row['VEP_warning_scope'] = 'Variant type run; affected allele/transcript unidentified when warnings present'
    return row, genes, annotations, flags


def write_gzip_table(path, rows, columns):
    count = 0
    with gzip.open(path, 'xt', compresslevel=1, newline='') as h:
        w = csv.DictWriter(h, fieldnames=columns, delimiter='\t', lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow(row)
            count += 1
    return count


def check_gzip_table(path, expected):
    # csv.writer quotes embedded tabs/newlines; csv.reader validates logical rows.
    with gzip.open(path, 'rt', newline='') as h:
        reader = csv.reader(h, delimiter='\t')
        header = next(reader)
        n = 0
        for row in reader:
            require(len(row) == len(header), 'Malformed output row: ' + str(path))
            n += 1
    require(n == expected, 'Output row count differs: ' + str(path))


def sorted_output(unsorted, temp, out, columns, expected):
    sort_env = os.environ.copy()
    sort_env['LC_ALL'] = 'C'
    sorted_path = temp / 'review_sorted.jsonl'
    command = ['sort', '-S', '512M', '-T', str(temp), '-t', '\t',
               '-k1,1', '-k2,2n', '-k3,3n', '-k4,4', '-k5,5', '-k6,6n', '-k7,7',
               str(unsorted), '-o', str(sorted_path)]
    with (out / 'sorting.log').open('x') as log:
        subprocess.run(command, env=sort_env, stdout=log, stderr=log, check=True)
    unsorted.unlink()
    counts = Counter()
    with ExitStack() as stack:
        writers = {}
        for name in ['small_variants_all_review', 'small_variants_coding_splice_review', 'small_variants_noncoding_review']:
            h = stack.enter_context(gzip.open(out / (name + '.tsv.gz'), 'xt', compresslevel=1, newline=''))
            writers[name] = csv.writer(h, delimiter='\t', lineterminator='\n')
            writers[name].writerow(columns)
        group_column = columns.index('Review_group_any_annotation')
        with sorted_path.open() as h:
            for line in h:
                values = json.loads(line.split('\t', 7)[7])
                require(len(values) == len(columns), 'Sorted output schema differs.')
                writers['small_variants_all_review'].writerow(values)
                counts['small_variants_all_review'] += 1
                group = values[group_column]
                category = ('small_variants_coding_splice_review' if group.startswith(('P1', 'P2'))
                            else 'small_variants_noncoding_review' if group.startswith('P3') else None)
                if category:
                    writers[category].writerow(values)
                    counts[category] += 1
    require(counts['small_variants_all_review'] == expected, 'Sorted allele count differs.')
    print('Checking compressed review tables and row counts...', flush=True)
    for name in writers:
        check_gzip_table(out / (name + '.tsv.gz'), counts[name])
    sorted_path.unlink()
    return dict(counts)


def process_small(types, out, temp, sample, criteria, summaries, gene_counts, gene_ids):
    sort_path = temp / 'review_unsorted.jsonl'
    link_path = out / 'small_variant_gene_links.tsv.gz'
    columns = None
    metric_results = {}
    flag_counts = Counter()
    start = time.monotonic()
    with sort_path.open('x') as sort_stream, gzip.open(link_path, 'xt', compresslevel=1, newline='') as links:
        lw = csv.writer(links, delimiter='\t', lineterminator='\n')
        lw.writerow(['Record_ID', 'Variant_type', 'Gene_symbol', 'Coding_or_splice_for_this_gene', 'Ensembl_gene_IDs', 'HGNC_IDs'])
        for kind, source in types.items():
            n = 0
            metrics = Metrics()
            with gzip.open(source['preferred'], 'rt', newline='') as h:
                reader = csv.DictReader(h, delimiter='\t')
                require(set(BASE_FIELDS + EXTRA_FIELDS) <= set(reader.fieldnames or []), 'Comparator table columns missing.')
                for record, previous in zip_longest(rules.vcf_records(source['annotated'], sample), reader):
                    require(record is not None and previous is not None, 'VCF/preferred table lengths differ.')
                    require(None not in previous and all(v is not None for v in previous.values()), 'Malformed preferred row.')
                    f, info, sf, schema = record
                    n += 1
                    row, genes, annotations, flags = review_row(kind, n, f, info, sf, schema, previous, sample, criteria)
                    require(previous['VEP_run_warning_lines'] == str(source['warning']['nonempty_lines'])
                            and previous['VEP_run_warning_status'] == source['warning']['status'], 'Warning context differs.')
                    if previous['COMPARATOR_REPRESENTATIVE_ONLY'] == '1':
                        require(previous['Duplicate_source_evidence_VCF'] == str(source['evidence']), 'Duplicate evidence link differs.')
                    if columns is None:
                        columns = list(row)
                    require(list(row) == columns, 'Review columns differ between variant types.')
                    prefix = [row['Review_group_any_annotation'], str(int(bool(flags))), str(POP_ORDER[row['Population_context']]),
                              kind, f[0], f[1], row['Record_ID']]
                    sort_stream.write('\t'.join(prefix) + '\t' + json.dumps(list(row.values()), separators=(',', ':')) + '\n')
                    for symbol, data in genes.items():
                        gene_counts[symbol][kind] += 1
                        gene_counts[symbol]['coding'] += bool(data['coding'])
                        for key in ['Ensembl_IDs', 'HGNC_IDs_VEP']:
                            gene_ids[symbol][key].update(data[key])
                        lw.writerow([row['Record_ID'], kind, symbol, 'Yes' if data['coding'] else 'No',
                                     rules.joined(data['Ensembl_IDs']), rules.joined(data['HGNC_IDs_VEP'])])
                    pick = next(e for e in annotations if e['PICK'] == '1')
                    for dim, values in [
                        ('Review_group', {row['Review_group_any_annotation']}), ('Population_context', {row['Population_context']}),
                        ('Preferred_impact', {pick['IMPACT'] or 'Unspecified'}),
                        ('Preferred_biotype', {pick['BIOTYPE'] or 'Unspecified'}),
                        ('Preferred_consequence', set(pick['Consequence'].split('&'))),
                        ('Any_annotation_consequence', {t for e in annotations for t in e['Consequence'].split('&')})]:
                        for value in values:
                            summaries[(kind, dim, value)] += 1
                    summaries[(kind, 'Technical_review', 'Flagged' if flags else 'Not_flagged')] += 1
                    for key in FLAGS:
                        flag_counts[key] += previous[key] == '1'
                    metrics.add(sf)
                    if n % 250000 == 0:
                        print(f'{kind}: {n:,} alleles; {(time.monotonic()-start)/60:.1f} min; '
                              f'free {shutil.disk_usage(out).free/1024**3:.1f} GiB', flush=True)
            require(n == source['expected'], kind + ': unique allele count differs.')
            metric_results[kind] = metrics.result()
            require(metric_results[kind] == source['manifest']['metrics'], 'Caller metrics differ from validated table export.')
            print(f'{kind}: all {n:,} alleles reconciled.', flush=True)
    require(columns is not None, 'No comparator alleles found.')
    print('Sorting review rows on disk...', flush=True)
    counts = sorted_output(sort_path, temp, out, columns, sum(s['expected'] for s in types.values()))
    return metric_results, counts, dict(flag_counts)


def main():
    sample = os.environ['SAMPLE']
    ont = Path(os.environ['ONT'])
    out = Path(os.environ['COMPARATOR_REVIEW_OUTPUT'])
    require(not out.exists(), 'Existing output retained; choose a reviewed new destination: ' + str(out))
    require(shutil.which('sort') is not None, 'GNU sort is required.')
    criteria_path = Path(os.environ['COMPARATOR_REVIEW_CRITERIA'])
    criteria = load_json(criteria_path)
    require(isinstance(criteria['small_variant_depth_review_below'], int) and criteria['small_variant_depth_review_below'] >= 0,
            'Invalid depth review boundary.')
    require(isinstance(criteria['small_variant_alt_depth_review_below'], int) and criteria['small_variant_alt_depth_review_below'] >= 0,
            'Invalid alternate depth boundary.')
    require(0 < criteria['population_frequency_review_at_or_above'] <= 1, 'Invalid population frequency boundary.')
    print('Comparator final catalogue started:', datetime.now(timezone.utc).isoformat(), flush=True)
    print('Checking completed source manifests, checksums and evidence links...', flush=True)
    tracked = {}
    cat, types = resolve_inputs(ont, sample, Path(os.environ['COMPARATOR_TABLE_STAGE']), tracked)
    for source in types.values():
        source['evidence'] = Path(cat['duplicate_evidence_vcf'])
    svpaths = {'SV_PASS': ont/'variants'/f'{sample}_ONT_sniffles2_PASS.vcf',
               'AnnotSV': ont/'annotations'/f'{sample}_ONT_sniffles2_PASS_AnnotSV_corrected.tsv'}
    for path in [*svpaths.values(), criteria_path, Path(__file__), Path(rules.__file__),
                 Path(__file__).with_name('comparator_tables.py'), Path(__file__).with_name('comparator_records.py')]:
        verify(path, rules.provenance(path)['sha256'], tracked)
    # Reserve enough scratch space for unsorted/sorted rows, compression and sort runs.
    reserve = max(20*1024**3, 15*sum(s['annotated'].stat().st_size+s['preferred'].stat().st_size for s in types.values()))
    out.parent.mkdir(parents=True, exist_ok=True)
    require(shutil.disk_usage(out.parent).free > reserve,
            f'Insufficient working space: allow at least {reserve/1024**3:.1f} GiB free.')
    out.mkdir(exist_ok=False)
    temp = out/'sort_temporary'
    temp.mkdir()
    try:
        counters, summaries = {}, Counter()
        sv_genes = defaultdict(lambda: defaultdict(set))
        sv, contexts = rules.structural_variants(svpaths, sample, sv_genes, counters, summaries)
        sv.sort(key=lambda r: (r['Review_group'], r['Chromosome'], int(r['Position']), r['Record_ID']))
        require(sv, 'No structural variant records were found.')
        rules.write_table(out/'structural_variants_all_review.tsv', sv)
        rules.write_table(out/'structural_variants_annotation_unresolved.tsv',
                          [r for r in sv if r['Annotation_status'] != 'Annotated'], list(sv[0]))
        rules.write_table(out/'structural_variants_gene_regulatory_review.tsv',
                          [r for r in sv if r['Review_group'].startswith(('SV1','SV2','SV3'))], list(sv[0]))
        context_columns = ['ID','AnnotSV_ID','Annotation_mode','Gene_name','HGNC_gene_ID','NCBI_gene_ID',
            'Tx','Tx_version','Overlapped_CDS_length','Overlapped_CDS_percent','Frameshift','Location','Location2',
            'Dist_nearest_SS','RE_gene','ACMG_class','AnnotSV_ranking_score']
        rules.write_table(out/'structural_variant_gene_annotation_context.tsv', contexts, context_columns)
        gene_counts = defaultdict(Counter)
        gene_ids = defaultdict(lambda: defaultdict(set))
        metric_results, counts, flag_counts = process_small(types, out, temp, sample, criteria, summaries, gene_counts, gene_ids)
        require(flag_counts.get('COMPARATOR_REPRESENTATIVE_ONLY',0) == cat['duplicate_allele_groups'], 'Representative allele count differs.')
        require(flag_counts.get('COMPARATOR_DUPLICATE_GT_CONFLICT',0) == cat['genotype_conflict_groups'], 'Genotype conflict count differs.')
        genes = []
        for symbol in sorted(set(gene_counts) | set(sv_genes)):
            small, structural, ids = gene_counts[symbol], sv_genes[symbol], gene_ids[symbol]
            both = bool((small['SNV'] or small['INDEL']) and structural['SV'])
            genes.append(dict(zip(GENE_COLUMNS, [symbol,small['SNV'],small['INDEL'],len(structural['SV']),
                small['coding'],len(structural['SV_CDS']),'Yes' if both else 'No',rules.joined(ids['Ensembl_IDs']),
                rules.joined(ids['HGNC_IDs_VEP']),rules.joined(structural['HGNC_IDs_AnnotSV_raw']),
                'Exact symbol grouping; source identifiers retained for review', 'small_variant_gene_links.tsv.gz',
                rules.joined(structural['SV']),'Not reviewed',''])))
        rules.write_table(out/'gene_evidence_summary.tsv', genes, GENE_COLUMNS)
        shared = [g for g in genes if g['Small_and_SV_gene_annotations_present'] == 'Yes']
        rules.write_table(out/'genes_with_small_and_structural_annotations.tsv', shared, GENE_COLUMNS)
        rules.write_table(out/'variant_category_counts.tsv',
            [dict(Variant_class=k,Summary=d,Category=v,Record_count=n) for (k,d,v),n in sorted(summaries.items())],
            ['Variant_class','Summary','Category','Record_count'])
        for kind, source in types.items():
            counters[kind+'_PASS_records'] = source['expected']
            counters[kind+'_median_DP'] = metric_results[kind]['medians']['DP']
            counters[kind+'_median_sample_VAF'] = metric_results[kind]['medians']['AF']
            counters[kind+'_median_alternative_read_depth'] = metric_results[kind]['medians']['ALT_DEPTH']
        counters.update(unique_annotated_small_alleles=cat['unique_normalised_alleles'],
            reference_unresolved_alleles=cat['reference_unresolved_alleles'],
            redundant_source_records_retained_in_evidence=cat['redundant_records_retained_in_evidence'],
            total_retained_source_allele_records=cat['total_retained_source_allele_records'],
            duplicate_allele_groups=cat['duplicate_allele_groups'],
            duplicate_source_records_retained=cat['duplicate_source_records_retained'],
            genotype_conflict_groups=cat['genotype_conflict_groups'], genes_with_small_SV_annotations=len(shared),
            **counts)
        rules.write_table(out/'sample_metrics.tsv',[dict(Metric=k,Value=v) for k,v in counters.items()],['Metric','Value'])
        # Small evidence sidecars are copied; source annotation/calling data remain unchanged.
        shutil.copyfile(cat['duplicate_evidence_vcf'],out/'duplicate_source_evidence.vcf.gz')
        shutil.copyfile(cat['reference_unresolved_vcf'],out/'unresolved_reference_original.vcf.gz')
        (out/'evidence_links.json').write_text(json.dumps(dict(
            duplicate_original_path=cat['duplicate_evidence_vcf'],reference_unresolved_original_path=cat['reference_unresolved_vcf'],
            source_allele_accounting=cat['total_retained_source_allele_records'],
            policy=cat['caller_evidence_policy'],vep_warnings={k:s['warning'] for k,s in types.items()}),indent=2)+'\n')
        (out/'criteria_used.json').write_text(json.dumps(criteria,indent=2)+'\n')
        (out/'sample_summary.md').write_text(f'''# {sample}: comparator ONT review catalogue

Unique annotated small alleles: {cat['unique_normalised_alleles']:,}.
Original PASS structural records: {counters['SV_PASS_records']:,}.
Coding or splice review alleles: {counts.get('small_variants_coding_splice_review',0):,}.
Non coding review alleles: {counts.get('small_variants_noncoding_review',0):,}.
Structural records absent from AnnotSV: {counters['SV_original_IDs_unannotated']:,}.

Groups use all CSQ entries; preferred transcript annotations are shown separately.
Review order uses functional group, technical flags, population context and coordinates.
These are descriptive queues; every record starts as Not reviewed.

The comparator was called with Clair3. Its totals are not directly comparable to
ClairS-TO tumour only call totals as a measure of mutation burden or somatic status.
An allele shared with this unrelated comparator is not automatically excluded.
Gene overlap between variant classes does not establish a shared event or mechanism.

The unresolved reference record is retained separately and is not given a
normalised allele key or functional priority. Duplicate source evidence is retained;
display representative caller values are not consensus genotypes or summed support.

VEP warnings are retained at variant type run level. When warnings are present,
the affected allele/transcript is unidentified; protein HGVS values are not validated.
The whole indel section is not asserted to be affected.

Small variant gene links are in a separate compressed table to avoid large cells.
Exact symbols group evidence; source gene identifiers remain available for checking.
The candidate catalogue does not establish somatic origin, pathogenicity or biomarker relevance.
''')
        for path,(size,mtime,_) in tracked.items():
            stat = Path(path).stat()
            require((stat.st_size,stat.st_mtime_ns)==(size,mtime),'Input changed during processing: '+path)
        outputs = {p.name:rules.provenance(p) for p in out.iterdir() if p.is_file()}
        manifest = dict(status='completed',stage_version=VERSION,sample=sample,completed_utc=datetime.now(timezone.utc).isoformat(),
            python=sys.version,metrics=counters,caller_metrics=metric_results,comparator_flag_counts=flag_counts,
            criteria=criteria,inputs={p:dict(size_bytes=s,mtime_ns=m,sha256=sha) for p,(s,m,sha) in tracked.items()},
            outputs=outputs,warning_scope='variant_type_run',manual_review_status='Not reviewed')
        (out/'run_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
        temp.rmdir()
        (out/'COMPLETE.txt').write_text('Comparator review catalogue generated successfully. Manual review remains pending.\n')
    except Exception as error:
        (out/'FAILED.txt').write_text(str(error)+'\n')
        raise
    print('\nCOMPARATOR SUMMARY CATALOGUE COMPLETED',flush=True)
    for key in ['SV_PASS_records','SNV_PASS_records','INDEL_PASS_records','SV_original_IDs_unannotated',
                'reference_unresolved_alleles','duplicate_allele_groups','genotype_conflict_groups']:
        print(f'{key}: {counters[key]}',flush=True)
    print('Coding/splice review records:',counts.get('small_variants_coding_splice_review',0),flush=True)
    print('Non-coding review records:',counts.get('small_variants_noncoding_review',0),flush=True)
    print('Genes with small/SV annotations:',len(shared),flush=True)
    print('Output directory:',out,flush=True)
    print('Manual review is pending. Original calls and annotations remain unchanged.',flush=True)


if __name__ == '__main__':
    try:
        main()
    except (OSError,ValueError,KeyError,StopIteration,EOFError,csv.Error,subprocess.SubprocessError) as error:
        print('Comparator catalogue stopped:',error,file=sys.stderr)
        sys.exit(1)
