"""COMPARATOR VERSION 2.0. Streaming QC and allele provenance checks.

Python standard library only. BCFtools performs variant representation changes.
Source calls are retained; no duplicate removal, atomisation or new filters.
"""
import argparse
from array import array
from collections import Counter
from contextlib import ExitStack
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

TAGS = {
 'COMPARATOR_PARENT_ROW': ('1','Integer','One based record ordinal in the retained comparator PASS VCF'),
 'COMPARATOR_ORIG_GT': ('1','String','Original multiallelic GT before allele projection'),
 'COMPARATOR_ORIG_AD': ('1','String','Original multiallelic AD with pipe separated values'),
 'COMPARATOR_ORIG_AF': ('1','String','Original multiallelic AF with pipe separated values'),
}
RESERVED = set(TAGS) | {'COMPARATOR_SPLIT_ORIGIN','ORIGINAL_VARIANT','COMPARATOR_REF_STATUS'}

def fail(message):
    raise ValueError(message)

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''): h.update(block)
    return h.hexdigest()

def dump(path, value):
    Path(path).write_text(json.dumps(value,indent=2)+'\n')

def record_fields(line):
    f=line.rstrip('\r\n').split('\t')
    if len(f)!=10: fail('Exactly one sample and ten VCF columns are required.')
    if int(f[1])<1: fail('Invalid VCF position.')
    alts=f[4].split(',')
    if not f[3] or any(not a for a in alts): fail('Empty REF or ALT.')
    keys=f[8].split(':'); vals=f[9].split(':')
    if len(vals)>len(keys) or len(keys)!=len(set(keys)): fail('Invalid FORMAT fields.')
    d=dict(zip(keys,vals))
    for key,n in [('AD',len(alts)+1),('AF',len(alts))]:
        v=d.get(key,'.')
        if v!='.' and len(v.split(','))!=n: fail(f'Incorrect {key} cardinality at {f[0]}:{f[1]}')
    return f,d,alts

def records(path):
    with gzip.open(path,'rt') as h:
        for line in h:
            if not line.startswith('#'): yield record_fields(line)

def inventory(path, sample):
    counts=Counter(); filters=Counter(); total=0; alleles=0; pass_alleles=0
    required={'GT','GQ','DP','AD','AF'}; declarations=set(); samples=None
    pass_types=Counter()
    with gzip.open(path,'rt') as h:
        for line in h:
            if line.startswith('##FORMAT=<ID='):
                declarations.add(line.split('ID=',1)[1].split(',',1)[0])
            if line.startswith('#CHROM'):
                samples=line.rstrip().split('\t')[9:]
            if line.startswith('#'): continue
            if samples!=[sample]: fail(f'VCF sample mismatch: expected {sample}, found {samples}')
            f,d,alts=record_fields(line); total+=1; filters[f[6]]+=1; alleles+=len(alts)
            if f[6]=='PASS':
                pass_alleles+=len(alts)
                if len(alts)>1: kind='multiallelic_records'
                elif alts[0] in {'.','*'} or re.search('[^ACGTNacgtn]',f[3]+alts[0]): kind='other_biallelic_records'
                elif len(f[3])==len(alts[0])==1: kind='biallelic_SNVs'
                elif len(f[3])!=len(alts[0]): kind='biallelic_indels'
                else: kind='other_biallelic_records'
                pass_types[kind]+=1
            for k in required:
                if d.get(k,'.')=='.': counts[k+'_unreported_records']+=1
    if samples!=[sample] or not required<=declarations: fail('Missing sample or required FORMAT declarations.')
    return dict(records=total, alternate_alleles=alleles, filter_counts=dict(filters),
                PASS_alternate_alleles=pass_alleles, PASS_record_categories=dict(pass_types),
                missing_caller_fields=dict(counts))

def env_paths():
    keys=['SAMPLE','ONT','BCFTOOLS','REF','FULL','QC_STAGE','NORM_STAGE','EXPECTED_VERSION','REFERENCE_AUDIT','REFERENCE_PLAN']
    c={k:os.environ[k] for k in keys}
    if c['SAMPLE'] in {'MG63_P5','U2OS_P9','Saos2_P17','HOS_P5'}:
        fail('This comparator package must not target a cancer sample.')
    if not Path(c['BCFTOOLS']).is_file(): fail('BCFtools executable missing.')
    version=subprocess.check_output([c['BCFTOOLS'],'--version'],text=True)
    if version.splitlines()[0]!='bcftools '+c['EXPECTED_VERSION']: fail('Unexpected BCFtools version: '+version.splitlines()[0])
    c['version_text']=version
    return c

def run(command, stderr=None, stdout=None):
    subprocess.run([str(x) for x in command],check=True,stderr=stderr,stdout=stdout)

def count_index(bcf,path):
    return int(subprocess.check_output([bcf,'index','-n',str(path)],text=True).strip())

def qc():
    c=env_paths(); source=Path(c['FULL']); dest=Path(c['QC_STAGE'])
    if not source.is_file(): fail('Clair3 input missing: '+str(source))
    dest.mkdir(parents=True,exist_ok=False)
    print('Comparator QC started:',datetime.now(timezone.utc).isoformat(),flush=True)
    (dest/'software_versions.txt').write_text(c['version_text']+'\nPython '+sys.version+'\n')
    print('Checking the complete Clair3 VCF...',flush=True)
    full=inventory(source,c['SAMPLE'])
    print('Compression, sample identity and streaming record parsing: PASSED',flush=True)
    with (dest/'caller_stats.txt').open('w') as out, (dest/'caller_stats.log').open('w') as err:
        run([c['BCFTOOLS'],'stats',source],stdout=out,stderr=err)
    with (dest/'filter_counts.tsv').open('w') as h:
        h.write('FILTER\tRecords\n')
        for k,v in sorted(full['filter_counts'].items()): h.write(f'{k}\t{v}\n')
    passed=dest/f"{c['SAMPLE']}_ONT_clair3_comparator_PASS.vcf.gz"
    print('Extracting original PASS records without splitting...',flush=True)
    with (dest/'pass_extraction.log').open('w') as err:
        run([c['BCFTOOLS'],'view','-f','PASS','--threads','2','-Oz','-o',passed,source],stderr=err)
        run([c['BCFTOOLS'],'index','-t',passed],stderr=err)
    inv=inventory(passed,c['SAMPLE'])
    if inv['filter_counts']!={'PASS':full['filter_counts'].get('PASS',0)}: fail('PASS extraction counts differ.')
    if inv['alternate_alleles']!=full['PASS_alternate_alleles']: fail('PASS allele counts differ.')
    if count_index(c['BCFTOOLS'],passed)!=inv['records']: fail('PASS index count differs.')
    run([c['BCFTOOLS'],'view','-r','chr1:1-1000000','-Ou','-o',os.devnull,passed])
    result=dict(status='completed',package_version='2.0',sample=c['SAMPLE'],caller='Clair3 2.0.2',
        source=str(source),source_sha256=sha(source),source_inventory=full,
        pass_vcf=str(passed),pass_sha256=sha(passed),pass_inventory=inv,
        software=c['version_text'],completed_utc=datetime.now(timezone.utc).isoformat())
    dump(dest/'qc_manifest.json',result)
    print('Original VCF records:',full['records'])
    print('Original PASS records:',inv['records'])
    print('Alternate alleles expected after splitting:',inv['alternate_alleles'])
    print('PASS record categories:',inv['PASS_record_categories'])
    print('Comparator PASS VCF:',passed)
    print('Comparator QC checks: PASSED',flush=True)

def tag_records(pass_path,audit_path,reference_plan=None,unresolved_path=None):
    reviewed=json.loads(Path(reference_plan).read_text()) if reference_plan else {}
    excluded={int(row['Source_PASS_row']):row for row in reviewed.get('records',[])}
    fields=['parent_row','CHROM','POS','REF','ALT','GT','GQ','DP','AD','AF','PL']
    with ExitStack() as stack:
        out=stack.enter_context(gzip.open(audit_path,'wt',newline=''))
        h=stack.enter_context(gzip.open(pass_path,'rt'))
        unresolved=stack.enter_context(Path(unresolved_path).open('w')) if unresolved_path else None
        writer=csv.DictWriter(out,fieldnames=fields,delimiter='\t',lineterminator='\n');writer.writeheader()
        n=0; retained_unresolved=set()
        for line in h:
            if line.startswith('##INFO=<ID=') and line.split('ID=',1)[1].split(',',1)[0] in RESERVED:
                fail('Reserved provenance INFO field already exists.')
            if line.startswith('#CHROM'):
                for key,(number,typ,description) in TAGS.items():
                    print(f'##INFO=<ID={key},Number={number},Type={typ},Description="{description}">')
                if unresolved:
                    unresolved.write('##INFO=<ID=COMPARATOR_PARENT_ROW,Number=1,Type=Integer,Description="One based record ordinal in retained comparator PASS VCF">\n')
                    unresolved.write('##INFO=<ID=COMPARATOR_REF_STATUS,Number=1,Type=String,Description="Comparator workflow reference interpretation status">\n')
            if line.startswith('#'):
                if unresolved:unresolved.write(line)
                sys.stdout.write(line); continue
            n+=1; f,d,alts=record_fields(line)
            if f[6]!='PASS': fail('Non PASS record encountered during tagging.')
            if n in excluded:
                expected=excluded[n]
                if [f[0],f[1],f[3],f[4]]!=[expected[k] for k in ['CHROM','POS','VCF_REF','ALT']]:
                    fail('Reviewed unresolved record differs from its source PASS row.')
                if unresolved is None:fail('Unresolved output required.')
                original=f.copy()
                original[7]=';'.join(([f[7]] if f[7]!='.' else [])+[
                    f'COMPARATOR_PARENT_ROW={n}','COMPARATOR_REF_STATUS=UNRESOLVED_REFERENCE_AMBIGUITY'])
                unresolved.write('\t'.join(original)+'\n')
                retained_unresolved.add(n)
                continue
            extra=[f'COMPARATOR_PARENT_ROW={n}']
            if len(alts)>1:
                row=dict(parent_row=n,CHROM=f[0],POS=f[1],REF=f[3],ALT=f[4])
                row.update({key:d.get(key,'.') for key in ['GT','GQ','DP','AD','AF','PL']});writer.writerow(row)
                for key in ['GT','AD','AF']:
                    extra.append(f"COMPARATOR_ORIG_{key}={d.get(key,'.').replace(',', '|')}")
            f[7]=';'.join(([f[7]] if f[7]!='.' else [])+extra)
            print('\t'.join(f))
        if retained_unresolved!=set(excluded):fail('Not every reviewed unresolved record was retained.')

def reviewed_reference_partition(c,manifest,ref_sha,dest):
    """Permit only the exact reviewed ambiguity cases in the supplied plan."""
    path=Path(c['REFERENCE_AUDIT'])
    audit=json.loads(path.read_text())
    if audit['status']!='completed' or audit['sample']!=c['SAMPLE']:
        fail('Completed comparator reference audit required.')
    if audit['PASS_sha256']!=manifest['pass_sha256'] or audit['reference_sha256']!=ref_sha:
        fail('Reference audit source checksums differ from current inputs.')
    if audit['counts']['PASS_records']!=manifest['pass_inventory']['records']:
        fail('Reference audit count differs from comparator QC.')
    with Path(c['REFERENCE_PLAN']).open() as h:
        plan=list(csv.DictReader(h,delimiter='\t'))
    with gzip.open(audit['mismatch_report'],'rt') as h:
        mismatches=list(csv.DictReader(h,delimiter='\t'))
    keys=['CHROM','POS','VCF_REF','ALT','FASTA_REF']
    planned={tuple(r[k] for k in keys):r for r in plan}
    if len(planned)!=len(plan):fail('Duplicate approved reference plan rows.')
    if len(mismatches)!=audit['counts'].get('REF_mismatch_records',0):fail('Incomplete reference mismatch report.')
    if {tuple(r[k] for k in keys) for r in mismatches}!=set(planned):
        fail('Reference mismatch set differs from the reviewed comparator plan.')
    selected=[]
    for row in mismatches:
        approved=planned[tuple(row[k] for k in keys)]
        if approved['Action']!='RETAIN_UNRESOLVED':fail('Unsupported reference plan action.')
        masked=''.join(x if x in 'ACGT' else 'N' for x in row['FASTA_REF'].upper())
        if row['VCF_REF']!=masked or row['VCF_REF']==row['FASTA_REF']:
            fail('Reviewed case is not a reference ambiguity masked to N.')
        if ',' in row['ALT'] or any(x not in 'ACGT' for x in row['ALT']):
            fail('This reviewed partition requires a single explicit ACGT alternate allele.')
        for key in keys:
            if not row[key]:fail('Incomplete reviewed reference record.')
        selected.append({**row,'Action':approved['Action'],'Reason':approved['Reason']})
    if len({int(r['Source_PASS_row']) for r in selected})!=len(selected):fail('Repeated unresolved source row.')
    review=dict(records=selected,audit_summary=str(path),audit_summary_sha256=sha(path),
                mismatch_report_sha256=sha(audit['mismatch_report']),
                reviewed_plan=str(c['REFERENCE_PLAN']),reviewed_plan_sha256=sha(c['REFERENCE_PLAN']),
                source_PASS_sha256=manifest['pass_sha256'],reference_sha256=ref_sha)
    output=dest/'reviewed_reference_partition.json'
    dump(output,review)
    return output,{int(r['Source_PASS_row']) for r in selected}

def pipeline(commands,logs):
    processes=[]
    with ExitStack() as stack:
        previous=None
        try:
            for command,log in zip(commands,logs):
                err=stack.enter_context(Path(log).open('w'))
                p=subprocess.Popen([str(x) for x in command],stdin=previous,stdout=subprocess.PIPE,stderr=err)
                if previous is not None: previous.close()
                previous=p.stdout; processes.append(p)
            if previous is not None:
                # The final command writes to its named file, not stdout.
                if previous.read(): fail('Unexpected pipeline stdout.')
                previous.close()
            statuses=[p.wait() for p in processes]
            if any(statuses): fail(f'Pipeline return codes {statuses}; inspect logs in {Path(logs[0]).parent}')
        finally:
            for p in processes:
                if p.poll() is None: p.terminate()

def projected_gt(gt,index):
    return ''.join(x if x in {'/','|'} else '.' if x=='.' or x not in {'0',str(index)} else '0' if x=='0' else '1'
                   for x in re.split('([/|])',gt))

def check_value(actual,expected,label,where):
    if label=='AF' and actual!='.' and expected!='.':
        ok=math.isclose(float(actual),float(expected),rel_tol=1e-5,abs_tol=1e-8)
    else: ok=actual==expected
    if not ok: fail(f'{label} changed unexpectedly at parent {where}: {actual} != {expected}')

def validate_normalised(pass_path,normalised,audit_path,expected_alleles,excluded=None):
    excluded=set(excluded or [])
    expected=array('I',[0]); multi={}
    for f,d,alts in records(pass_path): expected.append(len(alts))
    unresolved_alleles=0
    for row in excluded:
        if not 0<row<len(expected):fail('Invalid unresolved parent ordinal.')
        unresolved_alleles+=expected[row];expected[row]=0
    seen=array('I',[0])*len(expected); seen_multi=set(); total=0
    with gzip.open(audit_path,'rt') as h:
        for row in csv.DictReader(h,delimiter='\t'): multi[int(row['parent_row'])]=row
    for f,d,alts in records(normalised):
        if f[6]!='PASS' or len(alts)!=1: fail('Normalised output must contain only biallelic PASS records.')
        info=dict(t.split('=',1) for t in f[7].split(';') if '=' in t)
        parent=int(info['COMPARATOR_PARENT_ROW'])
        if not 0<parent<len(expected): fail('Invalid parent ordinal.')
        seen[parent]+=1; total+=1
        if parent not in multi: continue
        row=multi[parent]
        split=info['COMPARATOR_SPLIT_ORIGIN'].rsplit('|',1)
        idx=int(split[1]); original_alts=row['ALT'].split(',')
        if not 1<=idx<=len(original_alts): fail('Invalid original alternate allele index.')
        if (parent,idx) in seen_multi: fail('A source alternate allele was emitted twice.')
        seen_multi.add((parent,idx))
        for key in ['GT','AD','AF']:
            check_value(info.get('COMPARATOR_ORIG_'+key,'.'),row[key].replace(',','|'),key+' provenance',parent)
        check_value(d.get('GT','.'),projected_gt(row['GT'],idx),'GT',parent)
        check_value(d.get('DP','.'),row['DP'],'DP',parent)
        check_value(d.get('GQ','.'),row['GQ'],'GQ',parent)
        expected_ad='.' if row['AD']=='.' else ','.join([row['AD'].split(',')[0],row['AD'].split(',')[idx]])
        check_value(d.get('AD','.'),expected_ad,'AD',parent)
        expected_af='.' if row['AF']=='.' else row['AF'].split(',')[idx-1]
        check_value(d.get('AF','.'),expected_af,'AF',parent)
    if total+unresolved_alleles!=expected_alleles or seen!=expected: fail('Source record or allele accounting failed.')
    return dict(normalised_records=total,source_PASS_records=len(expected)-1,
                source_records_normalised=len(expected)-1-len(excluded),source_records_unresolved=len(excluded),
                unresolved_allele_records=unresolved_alleles,
                total_retained_allele_records=total+unresolved_alleles,
                multiallelic_source_records=len(multi),multiallelic_allele_records=len(seen_multi),
                source_allele_accounting='PASSED',multiallelic_GT_DP_GQ_AD_AF_checks='PASSED')

def normalise():
    c=env_paths(); q=Path(c['QC_STAGE']); dest=Path(c['NORM_STAGE'])
    manifest=json.loads((q/'qc_manifest.json').read_text())
    if manifest['status']!='completed' or manifest['sample']!=c['SAMPLE']: fail('Completed comparator QC is required.')
    passed=Path(manifest['pass_vcf'])
    if sha(passed)!=manifest['pass_sha256']: fail('PASS input checksum changed.')
    ref=Path(c['REF'])
    if not ref.is_file() or not Path(str(ref)+'.fai').is_file(): fail('Original GRCh38 FASTA and index required.')
    ref_sha=sha(ref)
    dest.mkdir(parents=True,exist_ok=False)
    print('Comparator normalisation started:',datetime.now(timezone.utc).isoformat(),flush=True)
    prefix=f"{c['SAMPLE']}_ONT_clair3_comparator"
    combined=dest/(prefix+'_PASS_normalised.vcf.gz')
    audit=dest/(prefix+'_multiallelic_source_fields.tsv.gz')
    review_path,excluded=reviewed_reference_partition(c,manifest,ref_sha,dest)
    unresolved_plain=dest/(prefix+'_unresolved_reference_original.vcf')
    unresolved=dest/(prefix+'_unresolved_reference_original.vcf.gz')
    print('Reviewed source records retained as unresolved:',len(excluded),flush=True)
    tmp=dest/'sort_temporary';tmp.mkdir()
    print('Splitting alternate alleles, normalising REF/ALT and sorting...',flush=True)
    bcf=c['BCFTOOLS']
    commands=[
      [sys.executable,Path(__file__).resolve(),'tag','--pass-vcf',passed,'--audit',audit,
       '--reference-plan',review_path,'--unresolved-vcf',unresolved_plain],
      [bcf,'norm','-m','-any','--multi-overlaps','.','--old-rec-tag','COMPARATOR_SPLIT_ORIGIN','-Ou','-'],
      [bcf,'norm','-f',ref,'-c','e','--old-rec-tag','ORIGINAL_VARIANT','-Ou','-'],
      [bcf,'sort','-m','512M','-T',str(tmp/'normalise'),'-Oz','-o',combined,'-'],
    ]
    logs=[dest/n for n in ['tagging.log','splitting.log','normalisation.log','normalisation_sort.log']]
    pipeline(commands,logs)
    print('Checking source allele accounting and multiallelic caller fields...',flush=True)
    validation=validate_normalised(passed,combined,audit,manifest['pass_inventory']['alternate_alleles'],excluded)
    run([bcf,'view','-Oz','-o',unresolved,unresolved_plain])
    run([bcf,'index','-t',unresolved])
    unresolved_inventory=inventory(unresolved,c['SAMPLE'])
    if unresolved_inventory['records']!=len(excluded):fail('Unresolved source record count differs.')
    if unresolved_inventory['alternate_alleles']!=validation['unresolved_allele_records']:
        fail('Unresolved allele count differs.')
    observed_unresolved=set()
    source_fields={}
    for parent,(f,d,alts) in enumerate(records(passed),1):
        if parent in excluded:source_fields[parent]=(f,d)
        if len(source_fields)==len(excluded):break
    for f,d,alts in records(unresolved):
        info=dict(t.split('=',1) for t in f[7].split(';') if '=' in t)
        parent=int(info['COMPARATOR_PARENT_ROW'])
        if parent in observed_unresolved or parent not in source_fields:fail('Unexpected unresolved source link.')
        original,original_d=source_fields[parent]
        if f[:7]!=original[:7] or f[8:]!=original[8:]:fail('Unresolved caller record fields changed.')
        source_info=original[7] if original[7]!='.' else ''
        remaining=';'.join(t for t in f[7].split(';') if not t.startswith('COMPARATOR_PARENT_ROW=') and not t.startswith('COMPARATOR_REF_STATUS='))
        if remaining!=source_info:fail('Unresolved original INFO fields changed.')
        observed_unresolved.add(parent)
    if observed_unresolved!=excluded:fail('Unresolved source coverage differs.')
    run([bcf,'index','-t',combined])
    if count_index(bcf,combined)!=validation['normalised_records']: fail('Normalised index count differs.')
    counts={}; files={}
    for kind,options in [('SNV',['-v','snps']),('INDEL',['-v','indels']),('OTHER',['-V','snps,indels'])]:
        output=dest/(prefix+f'_{kind}_PASS_normalised.vcf.gz')
        run([bcf,'view',*options,'--threads','2','-Oz','-o',output,combined])
        run([bcf,'index','-t',output]);counts[kind]=count_index(bcf,output);files[kind]=str(output)
    if sum(counts.values())!=validation['normalised_records']: fail('Variant type counts do not reconcile.')
    duplicates=dest/(prefix+'_duplicate_normalised_keys.tsv')
    query=subprocess.Popen([bcf,'query','-f','%CHROM\t%POS\t%REF\t%ALT\n',str(combined)],stdout=subprocess.PIPE)
    sorter=subprocess.Popen(['sort','-S','256M','-T',str(tmp)],stdin=query.stdout,stdout=subprocess.PIPE,env={**os.environ,'LC_ALL':'C'})
    query.stdout.close()
    with duplicates.open('w') as h:
        unique=subprocess.run(['uniq','-d'],stdin=sorter.stdout,stdout=h)
    sorter.stdout.close()
    statuses=[query.wait(),sorter.wait(),unique.returncode]
    if any(statuses): fail('Duplicate key check failed: '+str(statuses))
    with duplicates.open() as h: duplicate_count=sum(1 for _ in h)
    result=dict(status='completed' if not duplicate_count else 'needs_duplicate_review',
        ready_for_annotation=not duplicate_count,package_version='2.0',sample=c['SAMPLE'],
        source_PASS_sha256=manifest['pass_sha256'],reference=str(ref),reference_sha256=ref_sha,
        software=c['version_text'],validation=validation,type_counts=counts,files=files,
        combined_vcf=str(combined),combined_sha256=sha(combined),duplicate_keys=duplicate_count,
        unresolved_original_vcf=str(unresolved),unresolved_sha256=sha(unresolved),
        unresolved_source_field_reconciliation='PASSED',reference_partition=str(review_path),
        completed_utc=datetime.now(timezone.utc).isoformat())
    dump(dest/'normalisation_manifest.json',result)
    print('Original PASS records:',validation['source_PASS_records'])
    print('Source records normalised:',validation['source_records_normalised'])
    print('Source records retained as unresolved:',validation['source_records_unresolved'])
    print('Normalised allele records:',validation['normalised_records'])
    print('Unresolved allele records retained:',validation['unresolved_allele_records'])
    print('Total retained allele records:',validation['total_retained_allele_records'])
    print('Source allele accounting: PASSED')
    print('Multiallelic genotype, depth and allele field checks: PASSED')
    print('Normalised SNV records:',counts['SNV'])
    print('Normalised INDEL records:',counts['INDEL'])
    print('Other records retained:',counts['OTHER'])
    print('Duplicate normalised keys:',duplicate_count)
    print('Comparator outputs:',dest,flush=True)
    print('Unresolved original caller records:',unresolved,flush=True)
    if duplicate_count: fail('Duplicate records were retained. Review is required before annotation.')
    print('Comparator normalisation checks: PASSED',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['qc','normalise','tag'])
    parser.add_argument('--pass-vcf',type=Path);parser.add_argument('--audit',type=Path)
    parser.add_argument('--reference-plan',type=Path);parser.add_argument('--unresolved-vcf',type=Path)
    args=parser.parse_args()
    try:
        if args.stage=='qc': qc()
        elif args.stage=='normalise': normalise()
        else: tag_records(args.pass_vcf,args.audit,args.reference_plan,args.unresolved_vcf)
    except (ValueError,OSError,KeyError,subprocess.SubprocessError) as error:
        print('Comparator processing stopped:',error,file=sys.stderr)
        sys.exit(1)
