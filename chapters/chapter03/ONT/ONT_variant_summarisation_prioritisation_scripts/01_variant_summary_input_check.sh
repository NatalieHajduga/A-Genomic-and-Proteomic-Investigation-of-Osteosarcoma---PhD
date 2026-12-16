#!/usr/bin/env bash
# Input inventory for MG63_P5 variant summarisation and candidate prioritisation.
# Existing VCFs and TSVs are read without modifying them or running a caller.
# The inventory checks the actual files and annotation columns before the
# final-stage summary and review criteria are applied.
set -euo pipefail
SAMPLE="${SAMPLE:-MG63_P5}"
ONT="${ONT:-$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont}"
PYTHON="${PYTHON:-$HOME/miniconda3/envs/clairs-to/bin/python}"
[[ -x "$PYTHON" ]] || { printf 'Python executable missing: %s\n' "$PYTHON" >&2; exit 1; }
export SAMPLE ONT
"$PYTHON" - <<'PY'
from collections import Counter
import csv, gzip, os, re, sys
from pathlib import Path

limit = sys.maxsize
while True:
    try:
        csv.field_size_limit(limit)
        break
    except OverflowError:
        limit //= 10

sample = os.environ['SAMPLE']
ont = Path(os.environ['ONT'])
annotations = ont / 'annotations'
errors = []
sv_ids = set()
annotated_ids = set()
print('Sample:', sample)
print('Project:', ont)
print('This check reads existing files; it performs no calling or annotation.')

def info_fields(text):
    return dict(part.split('=', 1) for part in text.split(';') if '=' in part)

def vcf_inventory(path, label, annotated=False, structural=False):
    print('\n' + label)
    print('Path:', path)
    if not path.is_file():
        raise ValueError('Required file missing')
    opener = gzip.open if path.name.endswith('.gz') else open
    samples = None
    csq = None
    filters = Counter()
    types = Counter()
    missing_csq = 0
    rows = 0
    with opener(path, 'rt', encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('##INFO=<ID=CSQ,'):
                if 'Format: ' not in line:
                    raise ValueError('Unrecognised CSQ definition')
                csq = line.split('Format: ', 1)[1].split('"', 1)[0].split('|')
            if line.startswith('#CHROM\t'):
                samples = line.rstrip('\r\n').split('\t')[9:]
            if line.startswith('#'):
                continue
            f = line.rstrip('\r\n').split('\t')
            if samples != [sample] or len(f) != 10:
                raise ValueError('Expected a single-sample VCF with the recorded sample identifier')
            rows += 1
            filters[f[6]] += 1
            info = info_fields(f[7])
            if structural:
                if f[2] == '.' or f[2] in sv_ids:
                    raise ValueError('Missing or duplicate structural-variant ID')
                sv_ids.add(f[2])
                types[info.get('SVTYPE', 'Not supplied')] += 1
            else:
                if ',' in f[4]:
                    raise ValueError('Unexpected multiallelic record')
                missing_csq += info.get('CSQ', '.') in ('', '.')
    if samples != [sample]:
        raise ValueError('Expected sample header was not found')
    print('Records:', rows)
    print('FILTER counts:', dict(filters))
    if filters.keys() - {'PASS'}:
        raise ValueError('This downstream input must contain PASS records only')
    if structural:
        print('SVTYPE counts:', dict(types))
    if annotated:
        print('CSQ fields:', '|'.join(csq or []))
        print('Records lacking CSQ:', missing_csq)
        if not csq or missing_csq:
            raise ValueError('Incomplete VEP annotation')
    return rows

def table_inventory(path, label, structural=False):
    print('\n' + label)
    print('Path:', path)
    if not path.is_file():
        raise ValueError('Required file missing')
    rows = 0
    unique = set()
    modes = Counter()
    with path.open(newline='', encoding='utf-8') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        names = reader.fieldnames or []
        print('Columns:', '|'.join(names))
        required = ({'ID', 'AnnotSV_ID', 'Annotation_mode', 'Gene_name'} if structural
                    else {'Chromosome', 'Position', 'REF', 'ALT', 'FILTER',
                          'VEP_PICK', 'VEP_Consequence', 'VEP_IMPACT',
                          'VEP_Gene', 'VEP_SYMBOL', 'Read_depth',
                          'Sample_VAF', 'Allelic_depths'})
        if not required <= set(names):
            raise ValueError('Required columns missing: ' + ','.join(sorted(required-set(names))))
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError('Malformed TSV row')
            rows += 1
            if structural:
                modes[row['Annotation_mode']] += 1
                unique.add(row['AnnotSV_ID'])
                annotated_ids.update(x.strip() for x in re.split('[;,]', row['ID'])
                                     if x.strip() not in ('', '.'))
            else:
                if row['FILTER'] != 'PASS' or row['VEP_PICK'] != '1':
                    raise ValueError('Expected preferred annotations for PASS records')
                unique.add((row['Chromosome'],row['Position'],row['REF'],row['ALT']))
    print('Annotation rows:', rows)
    print('Distinct ' + ('AnnotSV IDs' if structural else 'coordinate/REF/ALT keys') + ':', len(unique))
    if structural:
        print('Annotation modes:', dict(modes))
        print('Distinct original VCF IDs represented:', len(annotated_ids))
    return rows

def attempt(function, *args, **kwargs):
    try:
        return function(*args, **kwargs)
    except (OSError, EOFError, ValueError, csv.Error) as error:
        errors.append(str(args[0]) + ': ' + str(error))
        print('CHECK FAILED:', error)
        return None

attempt(vcf_inventory, ont/'variants'/f'{sample}_ONT_sniffles2_PASS.vcf',
        'Structural-variant PASS source', structural=True)
attempt(table_inventory, annotations/f'{sample}_ONT_sniffles2_PASS_AnnotSV_corrected.tsv',
        'Corrected AnnotSV output', structural=True)
if sv_ids and annotated_ids:
    print('\nStructural annotation reconciliation')
    print('Original PASS IDs absent from AnnotSV:', len(sv_ids-annotated_ids))
    print('AnnotSV IDs not found in original PASS source:', len(annotated_ids-sv_ids))
    if annotated_ids-sv_ids:
        errors.append('AnnotSV contains original VCF identifiers absent from the PASS source')

for kind in ('SNV','INDEL'):
    prefix = f'{sample}_ONT_clairs_to_{kind}_PASS'
    count = attempt(vcf_inventory, annotations/f'{prefix}_VEP.vcf.gz',
                    kind + ' annotated PASS VCF', annotated=True)
    preferred_count = attempt(table_inventory, annotations/f'{prefix}_VEP_preferred_annotations.tsv',
                              kind + ' preferred annotation table')
    if count is not None and preferred_count is not None and count != preferred_count:
        errors.append(kind + ': VCF record count and preferred-table row count differ')
    # The complete annotation tables remain available for subsequent review.
    full = annotations/f'{prefix}_VEP_all_annotations.tsv'
    print('\n' + kind + ' complete annotation table:', full)
    if not full.is_file():
        errors.append(str(full) + ': Required complete annotation table missing')
        print('CHECK FAILED: Required complete annotation table missing')
    else:
        print('File size (bytes):', full.stat().st_size)

print('\nINPUT CHECK:', 'FAILED' if errors else 'PASSED')
for error in errors:
    print(' -', error)
print('The next stage has not been run by this inventory script.')
sys.exit(1 if errors else 0)
PY

