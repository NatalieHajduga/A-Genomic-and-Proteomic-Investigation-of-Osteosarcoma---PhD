#!/usr/bin/env python3
"""SV record summaries and PASS/GT copies for Section 4.2.6.5.

WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the documented example.
Only Python standard-library modules are required. Sample-specific counts are
observations, rather than fixed values imposed on another sample.
"""

import argparse
from collections import Counter
import gzip
from pathlib import Path


def require_new(paths):
    # Existing destinations and partial files prevent accidental replacement.
    for path in paths:
        if path.exists() or path.with_name(path.name + '.partial').exists():
            raise ValueError(f'Output or partial output already exists: {path}')


def summary(table, type_output, filter_output, index_count):
    # One line represents one original VCF record, irrespective of its SV type.
    require_new([type_output, filter_output])
    totals, passes, filters = Counter(), Counter(), Counter()
    identifiers = set()
    with table.open(encoding='utf-8') as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 3:
                raise ValueError(f'Unexpected query columns at line {line_number}')
            identifier, sv_type, label = fields
            if identifier == '.' or identifier in identifiers:
                raise ValueError(f'Missing or repeated VCF ID: {identifier}')
            identifiers.add(identifier)
            totals[sv_type] += 1
            filters[label] += 1
            if label == 'PASS':
                passes[sv_type] += 1

    # A count mismatch indicates that the scanned data and index need review.
    count = sum(totals.values())
    if count != index_count:
        raise ValueError(f'Scanned VCF records {count} != index records {index_count}')
    with type_output.open('x', encoding='utf-8') as handle:
        handle.write('SV_type\tTotal_records\tPASS_records\n')
        for sv_type in sorted(totals):
            handle.write(f'{sv_type}\t{totals[sv_type]}\t{passes[sv_type]}\n')
        handle.write(f'ALL_TYPES\t{count}\t{sum(passes.values())}\n')
    with filter_output.open('x', encoding='utf-8') as handle:
        handle.write('Filter_label\tRecord_count\n')
        for label, value in sorted(filters.items()):
            handle.write(f'{label}\t{value}\n')
    print('SV summary exit code: 0')
    print(type_output.read_text(encoding='utf-8'), end='')
    print(filter_output.read_text(encoding='utf-8'), end='')


def verify_copy(path, expected_headers, expected_count, required_filter):
    # The regenerated copy is checked for complete headers and its filter class.
    headers, count = [], 0
    with path.open('rb') as handle:
        for line in handle:
            if line.startswith(b'#'):
                headers.append(line)
            else:
                if line.rstrip(b'\r\n').split(b'\t')[6] != required_filter:
                    raise ValueError(f'Unexpected FILTER in {path}')
                count += 1
    if headers != expected_headers or count != expected_count:
        raise ValueError(f'Header or record-count mismatch in {path}')


def separate(source, pass_output, gt_output, sample):
    # Binary copying preserves the original text of each selected VCF line.
    outputs = [pass_output, gt_output]
    require_new(outputs)
    partials = [p.with_name(p.name + '.partial') for p in outputs]
    headers, counts = [], Counter()
    sample_found = False
    records_started = False
    try:
        with gzip.open(source, 'rb') as incoming, \
                partials[0].open('xb') as passed, partials[1].open('xb') as gt:
            for line_number, line in enumerate(incoming, 1):
                if line.startswith(b'#'):
                    if records_started:
                        raise ValueError('A header line appeared after VCF records')
                    headers.append(line)
                    if line.startswith(b'#CHROM\t'):
                        fields = line.rstrip(b'\r\n').split(b'\t')
                        if fields[9:] != [sample.encode('utf-8')]:
                            raise ValueError('VCF sample does not match the selected sample')
                        sample_found = True
                    passed.write(line)
                    gt.write(line)
                    continue
                records_started = True
                fields = line.rstrip(b'\r\n').split(b'\t')
                if not sample_found or len(fields) != 10:
                    raise ValueError(f'Invalid single-sample VCF line {line_number}')
                label = fields[6]
                counts[label] += 1
                if label == b'PASS':
                    passed.write(line)
                elif label == b'GT':
                    gt.write(line)

        # No call is relabelled. Extra filter classes are reported, not discarded.
        if not sample_found:
            raise ValueError('The required VCF column header was not found')
        verify_copy(partials[0], headers, counts[b'PASS'], b'PASS')
        verify_copy(partials[1], headers, counts[b'GT'], b'GT')
        for temporary, destination in zip(partials, outputs):
            temporary.rename(destination)
    finally:
        # Only temporary files created by this attempt are removed on failure.
        for temporary in partials:
            if temporary.exists():
                temporary.unlink()
    print(f'PASS records saved: {counts[b"PASS"]}')
    print(f'GT records saved: {counts[b"GT"]}')
    other_count = sum(n for label, n in counts.items() if label not in (b'PASS', b'GT'))
    print(f'Other-filter records retained in the original VCF: {other_count}')
    print(f'Original VCF records: {sum(counts.values())}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest='action', required=True)
    counts = subparsers.add_parser('summary')
    counts.add_argument('table', type=Path)
    counts.add_argument('type_output', type=Path)
    counts.add_argument('filter_output', type=Path)
    counts.add_argument('index_count', type=int)
    copies = subparsers.add_parser('separate')
    copies.add_argument('source', type=Path)
    copies.add_argument('pass_output', type=Path)
    copies.add_argument('gt_output', type=Path)
    copies.add_argument('sample')
    args = parser.parse_args()
    if args.action == 'summary':
        summary(args.table, args.type_output, args.filter_output, args.index_count)
    else:
        separate(args.source, args.pass_output, args.gt_output, args.sample)


if __name__ == '__main__':
    main()
