#!/usr/bin/env python3
"""Reviewed annotation-input changes and AnnotSV output reconciliation.

WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the documented example.
The original calls are retained; only explicitly reviewed IDs may be edited.
"""

import argparse
from collections import Counter
import csv
from itertools import zip_longest
from pathlib import Path
import re
import sys

# AnnotSV INFO and sequence fields can exceed the default CSV field limit.
limit = sys.maxsize
while True:
    try:
        csv.field_size_limit(limit)
        break
    except OverflowError:
        limit //= 10


def new_outputs(paths):
    for path in paths:
        if path.exists() or Path(str(path) + '.partial').exists():
            raise ValueError(f'Existing output is retained: {path}')


def info_values(text):
    return dict(item.split('=', 1) for item in text.split(';') if '=' in item)


def read_plan(path):
    # The plan describes reviewed IDs, expected representations and allowed edits.
    with path.open(newline='', encoding='utf-8') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if reader.fieldnames != ['ID', 'Action', 'Expected_REF', 'Expected_ALT']:
            raise ValueError('Unexpected correction-plan columns')
        plan = {}
        for row in reader:
            identifier = row['ID']
            if not identifier or identifier in plan:
                raise ValueError('Missing or duplicate correction-plan ID')
            if row['Action'] not in {'SYMBOLIC_INS', 'SYMBOLIC_DEL'}:
                raise ValueError('Unrecognised correction action')
            plan[identifier] = row
    return plan


def original_records(path, sample):
    # The original PASS calls provide IDs and positions for reconciliation.
    records = {}
    header_found = False
    with path.open(newline='', encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('#CHROM\t'):
                if line.rstrip('\r\n').split('\t')[9:] != [sample]:
                    raise ValueError('VCF sample mismatch')
                header_found = True
            elif not line.startswith('#'):
                fields = line.rstrip('\r\n').split('\t')
                if not header_found or len(fields) != 10 or fields[6] != 'PASS':
                    raise ValueError('The source must be a single-sample PASS VCF')
                if fields[2] == '.' or fields[2] in records:
                    raise ValueError('Missing or duplicate source VCF ID')
                records[fields[2]] = fields
    if not header_found:
        raise ValueError('The VCF sample header was not found')
    return records


def prepare(source, plan_path, destination, audit, sample):
    new_outputs([destination, audit])
    records = original_records(source, sample)
    plan = read_plan(plan_path)
    if not set(plan) <= set(records):
        raise ValueError('A planned correction ID is absent from the source')
    changes = {}
    for identifier, review in plan.items():
        fields = records[identifier]
        ref, alt = fields[3:5]
        info = info_values(fields[7])
        if alt != review['Expected_ALT']:
            raise ValueError(f'Unexpected ALT for {identifier}')
        if review['Action'] == 'SYMBOLIC_INS':
            if ref != review['Expected_REF'] or alt != ref + '<INS>' or info.get('SVTYPE') != 'INS':
                raise ValueError(f'Unexpected insertion representation: {identifier}')
            new_ref, new_alt = ref, '<INS>'
        else:
            # This change is restricted to the reviewed ambiguous-sequence deletion.
            prefix = review['Expected_REF']
            if not prefix.endswith('*') or not ref.startswith(prefix[:-1]):
                raise ValueError(f'Unexpected deletion REF: {identifier}')
            if info.get('SVTYPE') != 'DEL' or len(ref) <= 1 or not set(ref.upper()) - set('ACGTN'):
                raise ValueError(f'Expected ambiguous deletion sequence: {identifier}')
            if int(info.get('END', '0')) <= int(fields[1]) or int(info.get('SVLEN', '0')) >= 0:
                raise ValueError(f'Deletion coordinates/length require review: {identifier}')
            new_ref, new_alt = ref[0], '<DEL>'
        changes[identifier] = (new_ref, new_alt)

    temporary = Path(str(destination) + '.partial')
    audit_temporary = Path(str(audit) + '.partial')
    try:
        with source.open(newline='', encoding='utf-8') as incoming, \
                temporary.open('x', newline='', encoding='utf-8') as outgoing:
            for line in incoming:
                if line.startswith('#'):
                    outgoing.write(line)
                    continue
                fields = line.rstrip('\r\n').split('\t')
                if fields[2] in changes:
                    fields[3:5] = changes[fields[2]]
                    ending = '\r\n' if line.endswith('\r\n') else '\n' if line.endswith('\n') else ''
                    outgoing.write('\t'.join(fields) + ending)
                else:
                    outgoing.write(line)

        # Every record is compared in order; only planned REF/ALT fields may differ.
        count = 0
        with source.open(newline='', encoding='utf-8') as a, temporary.open(newline='', encoding='utf-8') as b:
            for before, after in zip_longest(a, b):
                if before is None or after is None:
                    raise ValueError('VCF line count changed')
                if before.startswith('#'):
                    if before != after:
                        raise ValueError('VCF header changed')
                    continue
                old = before.rstrip('\r\n').split('\t')
                new = after.rstrip('\r\n').split('\t')
                expected = old.copy()
                if old[2] in changes:
                    expected[3:5] = changes[old[2]]
                if new != expected:
                    raise ValueError('An unplanned VCF field changed')
                count += 1

        with audit_temporary.open('x', newline='', encoding='utf-8') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['ID', 'Chromosome', 'Position', 'Action', 'Old_REF', 'Old_ALT', 'New_REF', 'New_ALT'])
            for identifier, (new_ref, new_alt) in changes.items():
                old = records[identifier]
                writer.writerow([identifier, old[0], old[1], plan[identifier]['Action'], old[3], old[4], new_ref, new_alt])
        temporary.rename(destination)
        audit_temporary.rename(audit)
    finally:
        for path in (temporary, audit_temporary):
            if path.exists():
                path.unlink()
    print(f'Records retained: {count}')
    print(f'Reviewed representation changes: {len(changes)}')
    print(f'Annotation input: {destination}')
    print(f'Change audit: {audit}')


def annotation_ids(text):
    # VCF IDs can be carried as a delimited list after breakend reconciliation.
    return {item.strip() for item in re.split('[;,]', text) if item.strip() not in {'', '.'}}


def exclusion_counts(path):
    # Report entries are counted separately from absent original VCF IDs.
    counts = Counter()
    if not path.exists():
        return counts
    with path.open(encoding='utf-8') as handle:
        for line in handle:
            if ': ' not in line:
                continue
            reason = line.split(': ', 1)[1].strip()
            if 'variantLength' in reason and '< SVminSize' in reason:
                category = 'Below size threshold'
            elif 'reciprocal breakend' in reason:
                category = 'Reciprocal breakend'
            elif 'chromosome' in reason and 'unknown' in reason:
                category = 'Unknown contig'
            elif 'not a known SV format' in reason:
                category = 'Unrecognised SV format'
            else:
                category = reason
            counts[category] += 1
    return counts


def write_table(path, header, rows):
    with path.open('x', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def check(source, annotation, exclusions, plan_path, prefix, sample):
    records = original_records(source, sample)
    plan = read_plan(plan_path)
    paths = {name: Path(str(prefix) + suffix) for name, suffix in {
        'summary': '_summary.txt', 'missing': '_missing_records.tsv',
        'modes': '_annotation_modes.tsv', 'reasons': '_exclusion_reasons.tsv',
        'changes': '_correction_status.tsv', 'mito': '_mitochondrial_GC.tsv'}.items()}
    new_outputs(list(paths.values()))
    annot_ids, represented, unknown = set(), set(), set()
    modes, row_count, mito = Counter(), 0, []
    with annotation.open(newline='', encoding='utf-8') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        required = {'AnnotSV_ID', 'ID', 'Annotation_mode', 'SV_chrom', 'SV_start', 'SV_end', 'SV_type'}
        if not reader.fieldnames or not required <= set(reader.fieldnames):
            raise ValueError('Required AnnotSV columns were not found')
        for row in reader:
            if None in row or any(row[name] is None for name in required):
                raise ValueError('Malformed AnnotSV row')
            row_count += 1
            annot_ids.add(row['AnnotSV_ID'])
            ids = annotation_ids(row['ID'])
            represented |= ids & records.keys()
            unknown |= ids - records.keys()
            modes[row['Annotation_mode']] += 1
            if row['SV_chrom'] in {'M', 'MT', 'chrM', 'chrMT'} and row['Annotation_mode'] == 'full':
                mito.append([row['ID'], row['SV_start'], row['SV_end'], row['SV_type'],
                             row.get('GC_content_left', ''), row.get('GC_content_right', '')])
    if unknown:
        raise ValueError(f'Annotation IDs absent from the input: {sorted(unknown)[:10]}')
    missing = [identifier for identifier in records if identifier not in represented]
    canonical = {f'chr{n}' for n in range(1, 23)} | {'chrX', 'chrY', 'chrM'}
    main_missing = sum(records[identifier][0] in canonical for identifier in missing)
    reasons = exclusion_counts(exclusions)
    summary_text = '\n'.join([
        f'Input VCF records: {len(records)}', f'Total annotation rows: {row_count}',
        f'Distinct AnnotSV IDs: {len(annot_ids)}',
        f'Distinct original VCF IDs annotated: {len(represented)}',
        f'Original VCF IDs absent: {len(missing)}',
        f'Absent on main chromosomes: {main_missing}',
        f'Absent on other contigs: {len(missing)-main_missing}',
        f'Exclusion report present: {exclusions.exists()}',
        f'Exclusion report entries: {sum(reasons.values())}']) + '\n'
    paths['summary'].write_text(summary_text, encoding='utf-8')
    write_table(paths['missing'], ['ID', 'Chromosome', 'Position', 'SV_type'],
                [[i, records[i][0], records[i][1], info_values(records[i][7]).get('SVTYPE', '')] for i in missing])
    write_table(paths['modes'], ['Annotation_mode', 'Rows'], sorted(modes.items()))
    write_table(paths['reasons'], ['Reason', 'Report_entries'], sorted(reasons.items()))
    write_table(paths['changes'], ['ID', 'Action', 'Annotation_status'],
                [[i, p['Action'], 'Annotated' if i in represented else 'Not annotated'] for i, p in plan.items()])
    write_table(paths['mito'], ['ID', 'SV_start', 'SV_end', 'SV_type', 'GC_content_left', 'GC_content_right'], mito)
    print(summary_text, end='')
    print('Annotation modes:', dict(modes))
    print('Exclusion report categories:', dict(reasons))
    print('The number of exclusion entries is not the number of absent original IDs.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    p = sub.add_parser('prepare')
    for name in ('source', 'plan_path', 'destination', 'audit'):
        p.add_argument(name, type=Path)
    p.add_argument('sample')
    c = sub.add_parser('check')
    for name in ('source', 'annotation', 'exclusions', 'plan_path', 'prefix'):
        c.add_argument(name, type=Path)
    c.add_argument('sample')
    args = vars(parser.parse_args())
    action = args.pop('action')
    if action == 'prepare':
        prepare(**args)
    else:
        check(**args)


if __name__ == '__main__':
    main()
