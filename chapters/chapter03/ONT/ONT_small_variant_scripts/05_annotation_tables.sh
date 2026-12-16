#!/usr/bin/env bash
# Check annotations and export readable tables.
#
# WORKED EXAMPLE: MG63_P5 means MG-63 cells at passage 5. This sample is used
# here to illustrate the ONT small variant workflow described in the thesis.
# The commands are based on the completed MG63_P5 analysis. Comments and the
# shared paths file have been added so the steps can be followed more easily.
#
# INPUT: Normalised and VEP-annotated PASS VCFs for SNVs and INDELs.
# OUTPUT: All-annotation and preferred-annotation TSV tables; terminal QC summaries.
# The Python code is kept inside this Bash script, as in the documented workflow.
#
# These scripts are for Bash on Linux. Opening them in Sublime Text does not
# run them. The completed MG63_P5 analysis does not need to be repeated.

# Read the shared paths from the folder containing this script.
# This lets each script find the configuration regardless of the current folder.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_paths.sh"

# Pass the worked-example sample and project path to the embedded Python script.
export SAMPLE ONT
# Run the following Python code using the existing ClairS-TO environment.
"$PYTHON" - <<'PY'
from pathlib import Path
from collections import Counter
from statistics import median
import csv, gzip, os

# Some annotation fields are long. Increase the CSV reader limit to accept them.
csv.field_size_limit(2**31 - 1)
# Read the sample and project paths supplied by Bash.
sample = os.environ['SAMPLE']
ont = Path(os.environ['ONT'])
folder = ont / 'annotations'
# Preserve the VCF identity, caller quality and sample read-support fields.
# Sample_VAF is the allele fraction in these reads, not a population frequency.
base_fields = ['Chromosome','Position','REF','ALT','QUAL','FILTER',
               'GT','GQ','Read_depth','Sample_VAF','Allelic_depths']

# Count each coordinate/REF/ALT combination, including repeated occurrences.
# Comparing these counts checks that annotation did not change the variant set.
def variant_keys(path):
    result = Counter()
    with gzip.open(path, 'rt') as handle:
        for line in handle:
            if not line.startswith('#'):
                f = line.rstrip('\n').split('\t')
                result[(f[0], f[1], f[3], f[4])] += 1
    return result

# Check and export each variant type separately.
for kind in ('SNV','INDEL'):
    prefix = f'{sample}_ONT_clairs_to_{kind}_PASS'
    original = ont / 'variants' / f'{sample}_ONT_clairs_to' / f'{prefix}_normalised.vcf.gz'
    annotated = folder / f'{prefix}_VEP.vcf.gz'
    # Compare the normalised input and annotated output before making tables.
    before = variant_keys(original)
    after = variant_keys(annotated)
    if before != after:
        raise ValueError(f'{kind}: variant coordinates or alleles changed')
    # Collect all annotation rows and read-support values for descriptive summaries.
    rows, depths, fractions, alternatives = [], [], [], []
    preferred, missing, multiple = [], 0, 0
    with gzip.open(annotated, 'rt') as handle:
        csq_fields = None
        for line in handle:
            # The CSQ header gives the order of VEP annotation fields.
            if line.startswith('##INFO=<ID=CSQ,'):
                csq_fields = line.split('Format: ',1)[1].split('"',1)[0].split('|')
                continue
            # Skip header lines when reading the variant records.
            if line.startswith('#'): continue
            if csq_fields is None: raise ValueError('Missing CSQ definition')
            f = line.rstrip('\n').split('\t')
            # Extract named INFO values, including VEP's CSQ annotations.
            info = dict(x.split('=',1) for x in f[7].split(';') if '=' in x)
            if info.get('CSQ','.') in ('','.'): raise ValueError(f'{kind}: missing CSQ')
            # FORMAT lists the sample-field names; the following column has values.
            # These files contain one sample and biallelic records.
            sf = dict(zip(f[8].split(':'), f[9].split(':')))
            base = dict(zip(base_fields, [f[0],f[1],f[3],f[4],f[5],f[6],
                       sf.get('GT','.'),sf.get('GQ','.'),sf.get('DP','.'),
                       sf.get('AF','.'),sf.get('AD','.')]))
            # A variant may have several transcript or regulatory annotations.
            # Keep every annotation and separately collect the one flagged PICK=1.
            picks = 0
            for entry in info['CSQ'].split(','):
                values = entry.split('|')
                values += [''] * (len(csq_fields)-len(values))
                if len(values) != len(csq_fields): raise ValueError('Malformed CSQ')
                # Prefix annotation columns with VEP_ to avoid confusing VEP_AF
                # with the sample allele fraction supplied by the caller.
                row = {**base, **{f'VEP_{k}':v for k,v in zip(csq_fields,values)}}
                rows.append(row)
                if row.get('VEP_PICK') == '1':
                    preferred.append(row); picks += 1
            missing += picks == 0
            multiple += picks > 1
            # Collect DP, sample AF and the alternative-allele count from AD.
            if sf.get('DP','.') != '.': depths.append(int(sf['DP']))
            if sf.get('AF','.') != '.': fractions.append(float(sf['AF']))
            ad = sf.get('AD','.').split(',')
            if len(ad)==2 and ad[1]!='.': alternatives.append(int(ad[1]))
    # For this biallelic workflow, require one preferred annotation per record.
    if missing or multiple:
        raise ValueError(f'{kind}: preferred annotation missing={missing}, multiple={multiple}')
    fields = base_fields + [f'VEP_{k}' for k in csq_fields]
    # Write separate tables for all annotations and the preferred annotations.
    for suffix, data in [('all_annotations',rows),('preferred_annotations',preferred)]:
        target = folder / f'{prefix}_VEP_{suffix}.tsv'
        # Existing tables are checked by their headers and row counts, not overwritten.
        # This is a structural check, not a byte-for-byte content comparison.
        if target.exists():
            with target.open() as handle:
                existing = csv.DictReader(handle, delimiter='\t')
                if existing.fieldnames != fields or sum(1 for _ in existing) != len(data):
                    raise ValueError(f'Existing table differs; inspect before replacing: {target}')
        else:
            with target.open('x', newline='') as handle:
                writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
                writer.writeheader(); writer.writerows(data)
    # Report counts and read-support summaries. These counts are not extra filters.
    print(kind, 'variant records',sum(after.values()), 'annotation rows',len(rows),
          'preferred rows',len(preferred), 'records unchanged YES')
    print('Median DP',median(depths),'median VAF',median(fractions),
          'median alt depth',median(alternatives))
    print('DP <10',sum(v<10 for v in depths),'alt depth <3',sum(v<3 for v in alternatives))
    # Report non-empty warning lines if VEP produced a warning file.
    warning = ont / 'logs' / f'{sample}_ONT_clairs_to_{kind}_VEP_warnings.log'
    if warning.exists():
        lines = [x for x in warning.read_text(errors='replace').splitlines()
                 if x.strip() and not x.lstrip().startswith('#')]
        print('Warning lines',len(lines))
        for line in lines[:5]: print(line[:500])
    else: print('Warning file not present')
PY

