"""COMPARATOR v3: reviewed unique annotation catalogue with linked caller evidence.

Only explicitly reviewed duplicate groups are processed. Every source record
remains in the input VCF; all duplicate records are also exported together.
QUAL selects a display representative, not a new genotype or read count.
"""
from collections import Counter,defaultdict
from datetime import datetime,timezone
import csv
import gzip
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from comparator_records import sha,dump,records,record_fields,env_paths,run,count_index,fail

HEADERS={
 'COMPARATOR_DUPLICATE_COUNT':('1','Integer','Number of source records for this normalised allele'),
 'COMPARATOR_DUPLICATE_SOURCE_ROWS':('.','Integer','Original PASS source row identifiers for this duplicate allele'),
 'COMPARATOR_DUPLICATE_GT_VALUES':('.','String','Distinct caller genotypes retained for this duplicate allele'),
 'COMPARATOR_REPRESENTATIVE_ONLY':('0','Flag','Caller fields belong to one reviewed display representative and are not consensus evidence'),
 'COMPARATOR_DUPLICATE_GT_CONFLICT':('0','Flag','Source records have different caller genotypes'),
 'COMPARATOR_DUPLICATE_FIELDS_DIFFER':('0','Flag','Source QUAL or sample fields differ; all evidence is retained separately'),
}

def info_fields(text):
    return dict(x.split('=',1) for x in text.split(';') if '=' in x)

def key_of(row):return tuple(row[k] for k in ['CHROM','POS','REF','ALT'])

def type_of(key):
    ref,alt=key[2:]
    return 'SNV' if len(ref)==len(alt)==1 else 'INDEL' if len(ref)!=len(alt) else 'OTHER'

def same_number(actual,expected):
    if actual==expected:return True
    if actual=='.' or expected=='.':return False
    return math.isclose(float(actual),float(expected),rel_tol=1e-5,abs_tol=1e-8)

def inspect_groups(c,manifest,source,keys_path):
    with Path(c['DUPLICATE_PLAN']).open() as h:plan=list(csv.DictReader(h,delimiter='\t'))
    grouped=defaultdict(dict)
    for row in plan:
        key=key_of(row);parent=int(row['Source_parent_row'])
        if parent in grouped[key]:fail('Duplicate source parent in reviewed plan.')
        if row['Representative'] not in {'YES','NO'}:fail('Invalid representative status.')
        grouped[key][parent]=row
    with keys_path.open() as h:
        key_rows=[tuple(line.rstrip('\n').split('\t')) for line in h if line.strip()]
    if len(set(key_rows))!=len(key_rows) or len(key_rows)!=manifest['duplicate_keys']:
        fail('Duplicate key report does not match the normalisation manifest.')
    if set(key_rows)!=set(grouped):fail('Actual duplicate keys differ from the reviewed comparator plan.')
    for key,group in grouped.items():
        if len(group)<2 or sum(r['Representative']=='YES' for r in group.values())!=1:
            fail('Each reviewed group requires at least two source records and one representative.')
    actual=defaultdict(dict)
    fmt='%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/COMPARATOR_PARENT_ROW[\t%GT\t%GQ\t%DP\t%AD\t%AF\t%PL]\n'
    for key in grouped:
        region=f'{key[0]}:{key[1]}-{key[1]}'
        text=subprocess.check_output([c['BCFTOOLS'],'query','-r',region,'-f',fmt,str(source)],text=True)
        for line in text.splitlines():
            f=line.split('\t')
            if tuple(f[:4])!=key:continue
            parent=int(f[5])
            if parent in actual[key] or parent not in grouped[key]:fail('Unexpected or repeated duplicate source record.')
            expected=grouped[key][parent]
            observed=dict(QUAL=f[4],GT=f[6],GQ=f[7],DP=f[8],AD=f[9],AF=f[10],PL=f[11])
            for name in ['QUAL','GT','DP','AD','AF']:
                a,b=observed[name],expected['Expected_'+name]
                if not (same_number(a,b) if name in {'QUAL','AF'} else a==b):
                    fail(f'Reviewed {name} differs at source parent {parent}.')
            actual[key][parent]=observed
        if set(actual[key])!=set(grouped[key]):fail('Incomplete duplicate group retrieval.')
        rep=next(p for p,r in grouped[key].items() if r['Representative']=='YES')
        if float(actual[key][rep]['QUAL'])<max(float(r['QUAL']) for r in actual[key].values()):
            fail('Reviewed representative does not have the highest source QUAL.')
    return grouped,actual

def marked_record(f,group,representative):
    f=f.copy();genotypes=list(dict.fromkeys(group[p]['GT'] for p in sorted(group)))
    extra=[f'COMPARATOR_DUPLICATE_COUNT={len(group)}',
           'COMPARATOR_DUPLICATE_SOURCE_ROWS='+','.join(str(p) for p in sorted(group)),
           'COMPARATOR_DUPLICATE_GT_VALUES='+','.join(genotypes)]
    if representative:extra.append('COMPARATOR_REPRESENTATIVE_ONLY')
    if len(genotypes)>1:extra.append('COMPARATOR_DUPLICATE_GT_CONFLICT')
    signatures={(r['QUAL'],r['GT'],r['GQ'],r['DP'],r['AD'],r['AF'],r['PL']) for r in group.values()}
    if len(signatures)>1:extra.append('COMPARATOR_DUPLICATE_FIELDS_DIFFER')
    f[7]=';'.join(([f[7]] if f[7]!='.' else [])+extra)
    return '\t'.join(f)+'\n'

def duplicate_key_count(c,vcf,tmp,output):
    query=subprocess.Popen([c['BCFTOOLS'],'query','-f','%CHROM\t%POS\t%REF\t%ALT\n',str(vcf)],stdout=subprocess.PIPE)
    sorter=subprocess.Popen(['sort','-S','256M','-T',str(tmp)],stdin=query.stdout,stdout=subprocess.PIPE,env={**os.environ,'LC_ALL':'C'})
    query.stdout.close()
    with output.open('w') as h:uniq=subprocess.run(['uniq','-d'],stdin=sorter.stdout,stdout=h)
    sorter.stdout.close();statuses=[query.wait(),sorter.wait(),uniq.returncode]
    if any(statuses):fail('Unique catalogue key check failed: '+str(statuses))
    with output.open() as h:return sum(1 for _ in h)

def main():
    c=env_paths();c.update({k:os.environ[k] for k in ['CATALOGUE_STAGE','DUPLICATE_PLAN']})
    stage=Path(c['NORM_STAGE']);mpath=stage/'normalisation_manifest.json'
    m=json.loads(mpath.read_text());source=Path(m['combined_vcf'])
    if m['sample']!=c['SAMPLE'] or m['status']!='needs_duplicate_review':fail('Expected comparator normalisation awaiting duplicate review.')
    if m['validation']['source_allele_accounting']!='PASSED' or m['validation']['multiallelic_GT_DP_GQ_AD_AF_checks']!='PASSED':
        fail('Normalisation field and allele checks must have passed.')
    if sha(source)!=m['combined_sha256']:fail('Normalised source VCF checksum changed.')
    if sha(m['unresolved_original_vcf'])!=m['unresolved_sha256']:fail('Unresolved source VCF checksum changed.')
    prefix=f"{c['SAMPLE']}_ONT_clair3_comparator"
    keys_path=stage/(prefix+'_duplicate_normalised_keys.tsv')
    plan,actual=inspect_groups(c,m,source,keys_path)
    dest=Path(c['CATALOGUE_STAGE']);dest.mkdir(parents=True,exist_ok=False)
    print('Comparator unique allele catalogue started:',datetime.now(timezone.utc).isoformat(),flush=True)
    print('Reviewed duplicate allele groups:',len(plan),flush=True)
    dump(dest/'reviewed_duplicate_plan.json',dict(plan_file=c['DUPLICATE_PLAN'],plan_sha256=sha(c['DUPLICATE_PLAN']),
         source_manifest=str(mpath),source_manifest_sha256=sha(mpath),source_sha256=m['combined_sha256']))
    unique=dest/(prefix+'_PASS_normalised_unique.vcf.gz')
    evidence_plain=dest/(prefix+'_duplicate_source_evidence.vcf')
    evidence=dest/(prefix+'_duplicate_source_evidence.vcf.gz')
    table=dest/(prefix+'_duplicate_source_evidence.tsv')
    fields=['CHROM','POS','REF','ALT','Source_parent_row','Representative','GT_conflict','QUAL','GT','GQ','DP','AD','AF','PL','Original_variant','Split_origin','INFO']
    total=0;retained=0;seen=set();removed=Counter();caller_rows=0
    print('Writing one annotation record per allele and retaining all duplicate evidence...',flush=True)
    with (dest/'catalogue_compression.log').open('w') as log:
        proc=subprocess.Popen([c['BCFTOOLS'],'view','-Oz','-o',str(unique),'-'],stdin=subprocess.PIPE,text=True,stderr=log)
        try:
            with gzip.open(source,'rt') as inp,evidence_plain.open('w') as ev,table.open('w',newline='') as tab:
                writer=csv.DictWriter(tab,fieldnames=fields,delimiter='\t',lineterminator='\n');writer.writeheader()
                for line in inp:
                    if line.startswith('##INFO=<ID=') and line.split('ID=',1)[1].split(',',1)[0] in HEADERS:fail('Catalogue INFO annotations already exist.')
                    if line.startswith('#CHROM'):
                        if line.rstrip().split('\t')[9:]!=[c['SAMPLE']]:fail('Catalogue sample mismatch.')
                        for key,(number,typ,desc) in HEADERS.items():
                            header=f'##INFO=<ID={key},Number={number},Type={typ},Description="{desc}">\n'
                            proc.stdin.write(header);ev.write(header)
                    if line.startswith('#'):
                        proc.stdin.write(line);ev.write(line);continue
                    total+=1;f,d,alts=record_fields(line)
                    if f[6]!='PASS' or len(alts)!=1:fail('Expected biallelic normalised PASS input.')
                    key=(f[0],f[1],f[3],f[4])
                    if key not in plan:
                        proc.stdin.write(line);retained+=1;continue
                    info=info_fields(f[7]);parent=int(info['COMPARATOR_PARENT_ROW']);ident=(key,parent)
                    if parent not in plan[key] or ident in seen:fail('Unexpected duplicate source record during streaming.')
                    seen.add(ident);rep=plan[key][parent]['Representative']=='YES'
                    marked=marked_record(f,actual[key],rep);ev.write(marked);caller_rows+=1
                    row=dict(CHROM=f[0],POS=f[1],REF=f[3],ALT=f[4],Source_parent_row=parent,
                        Representative='YES' if rep else 'NO',GT_conflict=len({r['GT'] for r in actual[key].values()})>1,
                        QUAL=f[5],Original_variant=info.get('ORIGINAL_VARIANT','.'),Split_origin=info.get('COMPARATOR_SPLIT_ORIGIN','.'),INFO=f[7])
                    row.update({k:d.get(k,'.') for k in ['GT','GQ','DP','AD','AF','PL']});writer.writerow(row)
                    if rep:proc.stdin.write(marked);retained+=1
                    else:removed[type_of(key)]+=1
            proc.stdin.close();status=proc.wait()
            if status:fail('Catalogue compression failed; inspect catalogue_compression.log.')
        finally:
            if proc.poll() is None:proc.terminate();proc.wait()
    expected_seen={(k,p) for k,group in plan.items() for p in group}
    if seen!=expected_seen or total!=m['validation']['normalised_records']:fail('Source catalogue record accounting failed.')
    redundant=sum(len(group)-1 for group in plan.values())
    if retained+redundant!=total:fail('Unique catalogue counts do not reconcile.')
    run([c['BCFTOOLS'],'index','-t',unique])
    if count_index(c['BCFTOOLS'],unique)!=retained:fail('Unique catalogue index count differs.')
    run([c['BCFTOOLS'],'view','-Oz','-o',evidence,evidence_plain]);run([c['BCFTOOLS'],'index','-t',evidence])
    if count_index(c['BCFTOOLS'],evidence)!=caller_rows:fail('Evidence index count differs.')
    counts={};files={}
    for kind,options in [('SNV',['-v','snps']),('INDEL',['-v','indels']),('OTHER',['-V','snps,indels'])]:
        output=dest/(prefix+f'_{kind}_PASS_normalised_unique.vcf.gz')
        run([c['BCFTOOLS'],'view',*options,'--threads','2','-Oz','-o',output,unique]);run([c['BCFTOOLS'],'index','-t',output])
        counts[kind]=count_index(c['BCFTOOLS'],output);files[kind]=str(output)
        if counts[kind]+removed[kind]!=m['type_counts'][kind]:fail('Catalogue type accounting differs.')
    tmp=dest/'sort_temporary';tmp.mkdir()
    if duplicate_key_count(c,unique,tmp,dest/'unexpected_duplicate_keys.tsv'):fail('Unexpected duplicate allele keys remain.')
    reference_unresolved=m['validation']['unresolved_allele_records']
    if retained+redundant+reference_unresolved!=m['validation']['total_retained_allele_records']:
        fail('Complete source allele accounting differs.')
    result=dict(status='completed',ready_for_annotation=True,package_version='3.0',sample=c['SAMPLE'],
        source_manifest=str(mpath),source_manifest_sha256=sha(mpath),source_vcf=str(source),source_sha256=m['combined_sha256'],
        unique_vcf=str(unique),unique_sha256=sha(unique),unique_normalised_alleles=retained,
        duplicate_allele_groups=len(plan),duplicate_source_records_retained=caller_rows,
        redundant_records_retained_in_evidence=redundant,remaining_duplicate_keys=0,
        genotype_conflict_groups=sum(len({r['GT'] for r in group.values()})>1 for group in actual.values()),
        type_counts=counts,files=files,duplicate_evidence_vcf=str(evidence),duplicate_evidence_sha256=sha(evidence),
        duplicate_evidence_table=str(table),reference_unresolved_vcf=m['unresolved_original_vcf'],
        reference_unresolved_sha256=m['unresolved_sha256'],reference_unresolved_alleles=reference_unresolved,
        total_retained_source_allele_records=retained+redundant+reference_unresolved,
        caller_evidence_policy='Selected source fields are display representatives only; no GT consensus or additive read support was inferred.',
        software=c['version_text'],completed_utc=datetime.now(timezone.utc).isoformat())
    dump(dest/'catalogue_manifest.json',result)
    for label,key in [('Normalised source records','normalised_records')]:print(label+':',m['validation'][key])
    print('Unique normalised annotation alleles:',retained)
    print('Unique SNV alleles:',counts['SNV']);print('Unique INDEL alleles:',counts['INDEL'])
    print('Duplicate source records retained in evidence:',caller_rows)
    print('Redundant entries represented through evidence links:',redundant)
    print('Genotype conflict groups flagged:',result['genotype_conflict_groups'])
    print('Reference unresolved alleles retained:',reference_unresolved)
    print('Total source allele records accounted for:',result['total_retained_source_allele_records'])
    print('Remaining duplicate allele keys: 0')
    print('Comparator catalogue:',dest)
    print('Comparator allele catalogue checks: PASSED',flush=True)

if __name__=='__main__':
    try:main()
    except (OSError,ValueError,KeyError,subprocess.SubprocessError) as error:
        print('Comparator allele catalogue stopped:',error,file=sys.stderr);sys.exit(1)
