"""COMPARATOR v5. Streaming export with complete source and caller reconciliation.

Only Python standard library modules are used. Tables contain all annotations
and one preferred annotation per unique allele. Run warnings are labelled at
run level; the warning text does not establish which allele was affected.
"""
from collections import Counter
from contextlib import ExitStack
import csv
from datetime import datetime, timezone
import gzip
from itertools import zip_longest
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from comparator_records import sha, dump, env_paths, records, count_index, fail
from comparator_vep import header, parse_info

BASE_FIELDS=['Chromosome','Position','REF','ALT','QUAL','FILTER',
             'GT','GQ','Read_depth','Sample_VAF','Allelic_depths']
FLAGS=['COMPARATOR_REPRESENTATIVE_ONLY','COMPARATOR_DUPLICATE_GT_CONFLICT',
       'COMPARATOR_DUPLICATE_FIELDS_DIFFER']
SOURCE_TAGS=['COMPARATOR_PARENT_ROW','ORIGINAL_VARIANT',
             'COMPARATOR_DUPLICATE_COUNT','COMPARATOR_DUPLICATE_SOURCE_ROWS',
             'COMPARATOR_DUPLICATE_GT_VALUES']
EXTRA_FIELDS=['Sample_ID','Variant_type','Allele_key','VCF_ID',
              'Caller_FORMAT','Caller_sample_values','Source_INFO',
              *SOURCE_TAGS,*FLAGS,'Duplicate_source_evidence_VCF',
              'VEP_run_warning_lines','VEP_run_warning_status']

class Metrics:
    """Exact medians from frequency tables; no list of annotation rows is held."""
    def __init__(self):
        self.hist={k:Counter() for k in ['DP','AF','ALT_DEPTH']}
        self.missing=Counter();self.low=Counter()

    def add(self,sample_fields):
        ad=sample_fields.get('AD','.').split(',')
        values={'DP':sample_fields.get('DP','.'),'AF':sample_fields.get('AF','.'),
                'ALT_DEPTH':ad[1] if len(ad)==2 else '.'}
        for name,value in values.items():
            if value=='.':self.missing[name]+=1;continue
            try:number=float(value) if name=='AF' else int(value)
            except ValueError:fail('Invalid caller metric '+name+': '+value)
            if not math.isfinite(number) or number<0 or (name=='AF' and number>1):
                fail('Out of range caller metric '+name)
            self.hist[name][number]+=1
            if name=='DP' and number<10:self.low['DP_below_10']+=1
            if name=='ALT_DEPTH' and number<3:self.low['alternate_depth_below_3']+=1

    @staticmethod
    def median(hist):
        total=sum(hist.values())
        if not total:return None
        left=(total-1)//2;right=total//2;seen=0;lo=None
        for value,n in sorted(hist.items()):
            if lo is None and seen+n>left:lo=value
            if seen+n>right:return (lo+value)/2
            seen+=n
        fail('Metric frequency accounting failed.')

    def result(self):
        return dict(medians={k:self.median(v) for k,v in self.hist.items()},
                    reported_counts={k:sum(v.values()) for k,v in self.hist.items()},
                    missing_counts={k:self.missing[k] for k in self.hist},
                    **{k:self.low[k] for k in ['DP_below_10','alternate_depth_below_3']})

def warning_record(manifest):
    path=manifest.get('warning_file')
    text=Path(path).read_text(errors='replace') if path else ''
    lines=[s for s in text.splitlines() if s.strip()]
    if len(lines)!=manifest['warning_nonempty_lines']:
        fail('VEP warning file line count differs from the completed VEP manifest.')
    protein_context=('$check_alt' in text and 'TranscriptVariationAllele.pm' in text
                     and 'SeqUtils.pm' in text and 'uninitialized' in text)
    return dict(path=path,sha256=sha(path) if path else None,nonempty_lines=len(lines),
        text=text,scope='variant_type_run',
        status='Warnings present; affected allele unresolved' if lines else 'No nonempty warning lines observed',
        protein_HGVS_context_supported_by_code_review=protein_context,
        affected_allele_identified=False if lines else None,
        note=('Installed code inspected in this analysis places these messages in protein HGVS processing. '
              'Affected allele and transcript remain unidentified; output field correctness is not established.'
              if protein_context else ('Warnings retained for interpretation; affected allele not identified.' if lines else '')))

def gzip_table_check(path,fields,expected_rows):
    """Read the complete gzip stream to check its footer and physical row count.

    Source VCF fields have no embedded newlines. csv.writer uses one newline per
    table row, including fields requiring quote escaping. A single header is
    parsed independently, followed by a complete chunked decompression check.
    """
    with gzip.open(path,'rt',newline='') as h:
        if next(csv.reader(h,delimiter='\t'))!=fields:fail('Exported table header differs.')
    newlines=0
    with gzip.open(path,'rb') as h:
        for chunk in iter(lambda:h.read(8*1024*1024),b''):newlines+=chunk.count(b'\n')
    if newlines!=expected_rows+1:fail('Exported table row count differs: '+str(path))

def export_type(source,annotated,dest,sample,kind,expected,warning,evidence):
    header(source,sample,False)
    schema=header(annotated,sample,True)['csq_fields']
    if len(schema)!=len(set(schema)):fail('Repeated CSQ column names.')
    pick_index=schema.index('PICK');consequence_index=schema.index('Consequence');width=len(schema)
    fields=BASE_FIELDS+EXTRA_FIELDS+['VEP_'+k for k in schema]
    if len(fields)!=len(set(fields)):fail('Repeated output table column names.')
    prefix=f'{sample}_ONT_clair3_comparator_{kind}_PASS_VEP'
    targets={suffix:dest/(prefix+'_'+suffix+'.tsv.gz')
             for suffix in ['all_annotations','preferred_annotations']}
    partials={k:Path(str(v)+'.partial.'+str(os.getpid())) for k,v in targets.items()}
    metrics=Metrics();flag_counts=Counter();n=all_rows=preferred_rows=0
    start=time.monotonic()
    with ExitStack() as stack:
        streams={k:stack.enter_context(gzip.open(v,'xt',compresslevel=1,newline=''))
                 for k,v in partials.items()}
        writers={k:csv.writer(h,delimiter='\t',lineterminator='\n') for k,h in streams.items()}
        for writer in writers.values():writer.writerow(fields)
        for before,after in zip_longest(records(source),records(annotated)):
            if before is None or after is None:fail('Input and annotated VCF record counts differ.')
            f,sf,alts=before;g,_,_=after
            if f[:7]!=g[:7] or f[8:]!=g[8:]:fail('Changed or reordered allele/caller fields at '+f[0]+':'+f[1])
            if f[6]!='PASS' or len(alts)!=1:fail('Only biallelic PASS input is expected.')
            observed_kind='SNV' if len(f[3])==len(f[4])==1 else 'INDEL' if len(f[3])!=len(f[4]) else 'OTHER'
            if observed_kind!=kind:fail('Record type differs from table type.')
            info=parse_info(f[7]);out_info=parse_info(g[7])
            if 'CSQ' in info or any(k not in out_info or out_info[k]!=v for k,v in info.items()):
                fail('Changed source INFO evidence at '+f[0]+':'+f[1])
            csq=out_info.get('CSQ')
            if not csq or csq=='.':fail('Missing CSQ annotation.')
            base=[f[0],f[1],f[3],f[4],f[5],f[6],sf.get('GT','.'),sf.get('GQ','.'),
                  sf.get('DP','.'),sf.get('AF','.'),sf.get('AD','.')]
            base+=[sample,kind,':'.join([f[0],f[1],f[3],f[4]]),f[2],f[8],f[9],f[7]]
            base+=[info.get(k,'.') for k in SOURCE_TAGS]
            base+=['1' if k in info else '0' for k in FLAGS]
            base+=[str(evidence) if 'COMPARATOR_REPRESENTATIVE_ONLY' in info else '.',
                   str(warning['nonempty_lines']),warning['status']]
            picks=0
            for entry in csq.split(','):
                values=entry.split('|')
                if len(values)>width:fail('CSQ entry exceeds declared schema width.')
                values+=['']*(width-len(values))
                if not values[0] or not values[consequence_index]:
                    fail('CSQ allele or consequence is empty.')
                row=base+values
                writers['all_annotations'].writerow(row);all_rows+=1
                if values[pick_index]=='1':
                    writers['preferred_annotations'].writerow(row);picks+=1;preferred_rows+=1
            if picks!=1:fail(f'Expected exactly one PICK annotation at {f[0]}:{f[1]}; found {picks}.')
            metrics.add(sf);n+=1
            for key in FLAGS:
                if key in info:flag_counts[key]+=1
            if n%100000==0:
                print(f'{kind}: {n:,} alleles; {all_rows:,} annotation rows; '
                      f'{(time.monotonic()-start)/60:.1f} min; free {shutil.disk_usage(dest).free/1024**3:.1f} GiB',flush=True)
    if n!=expected or preferred_rows!=expected:fail('Exported allele/preferred counts differ from the VEP manifest.')
    print(f'{kind}: checking compressed table integrity and row counts...',flush=True)
    for suffix,rows_count in [('all_annotations',all_rows),('preferred_annotations',preferred_rows)]:
        gzip_table_check(partials[suffix],fields,rows_count)
    for suffix in targets:partials[suffix].rename(targets[suffix])
    return dict(variant_records=n,annotation_rows=all_rows,preferred_rows=preferred_rows,
        records_unchanged=True,one_PICK_per_record=True,comparator_flag_counts=dict(flag_counts),
        metrics=metrics.result(),fields=fields,
        files={k:str(v) for k,v in targets.items()},
        sha256={k:sha(v) for k,v in targets.items()},
        elapsed_seconds=round(time.monotonic()-start,2),warning=warning,
        gzip_integrity_and_row_counts='PASSED')

def main():
    csv.field_size_limit(2**31-1)
    c=env_paths();stage=Path(os.environ['COMPARATOR_VEP_STAGE'])
    manifest_path=stage/'vep_manifest.json';v=json.loads(manifest_path.read_text())
    if v['status']!='completed' or v['sample']!=c['SAMPLE']:fail('Completed sample matched comparator VEP manifest required.')
    cat_path=Path(v['catalogue_manifest'])
    if sha(cat_path)!=v['catalogue_manifest_sha256']:fail('Catalogue manifest checksum changed.')
    cat=json.loads(cat_path.read_text())
    if cat['status']!='completed' or not cat['ready_for_annotation'] or cat['remaining_duplicate_keys']:
        fail('Completed unique annotation catalogue required.')
    if sha(cat['unique_vcf'])!=cat['unique_sha256']:fail('Unique source catalogue checksum changed.')
    for key in ['duplicate_evidence','reference_unresolved']:
        if sha(cat[key+'_vcf'])!=cat[key+'_sha256']:fail('Linked comparator evidence checksum changed.')
    type_manifests={};warnings={};configuration_inputs={}
    for kind in ['SNV','INDEL']:
        p=Path(v['type_manifests'][kind]);m=json.loads(p.read_text())
        if m['status']!='completed' or m['sample']!=c['SAMPLE'] or m['variant_type']!=kind:
            fail('Completed sample matched type manifest required.')
        if m['validation']['records']!=v['annotated_record_counts'][kind] or m['validation']['records']!=cat['type_counts'][kind]:
            fail('VEP and catalogue counts differ.')
        if Path(m['input_vcf'])!=Path(cat['files'][kind]) or Path(m['annotated_vcf'])!=Path(v['files'][kind]):
            fail('Source/annotation paths differ across manifests.')
        for path_key,sha_key in [('input_vcf','input_sha256'),('annotated_vcf','annotated_sha256')]:
            if sha(m[path_key])!=m[sha_key]:fail('VCF checksum changed: '+m[path_key])
            if count_index(c['BCFTOOLS'],m[path_key])!=cat['type_counts'][kind]:fail('VCF indexed count differs.')
        warnings[kind]=warning_record(m);type_manifests[kind]=m
        configuration_inputs[kind]=dict(manifest_sha256=sha(p),input_sha256=m['input_sha256'],
            annotated_sha256=m['annotated_sha256'],warning_sha256=warnings[kind]['sha256'])
    dest=Path(os.environ['COMPARATOR_TABLE_STAGE'])
    config=dict(package_version='5.0',sample=c['SAMPLE'],vep_manifest=str(manifest_path),
        vep_manifest_sha256=sha(manifest_path),catalogue_manifest_sha256=sha(cat_path),
        type_inputs=configuration_inputs,compression_level=1,
        additional_fields=EXTRA_FIELDS,software=c['version_text'])
    dest.mkdir(parents=True,exist_ok=True);config_path=dest/'table_configuration.json'
    if config_path.exists():
        if json.loads(config_path.read_text())!=config:fail('Existing table configuration differs; outputs retained.')
    else:
        if any(dest.iterdir()):fail('Existing table output directory lacks a matching configuration.')
        dump(config_path,config)
    print('Comparator table export started:',datetime.now(timezone.utc).isoformat(),flush=True)
    print('Free space at start (GiB):',round(shutil.disk_usage(dest).free/1024**3,2),flush=True)
    completed={}
    for kind in ['SNV','INDEL']:
        td=dest/kind;done=td/'table_manifest.json';m=type_manifests[kind]
        if done.exists():
            previous=json.loads(done.read_text())
            if previous['status']!='completed' or previous['inputs']!=configuration_inputs[kind]:fail('Existing completed table inputs differ.')
            for suffix,path in previous['files'].items():
                if sha(path)!=previous['sha256'][suffix]:fail('Existing completed table checksum changed.')
            completed[kind]=previous
            print(f'{kind}: existing validated tables retained.',flush=True);continue
        td.mkdir(exist_ok=False)
        result=export_type(m['input_vcf'],m['annotated_vcf'],td,c['SAMPLE'],kind,
                           cat['type_counts'][kind],warnings[kind],cat['duplicate_evidence_vcf'])
        if sha(m['input_vcf'])!=m['input_sha256'] or sha(m['annotated_vcf'])!=m['annotated_sha256']:
            fail('Source or annotated VCF changed during table export.')
        result.update(status='completed',sample=c['SAMPLE'],variant_type=kind,
            inputs=configuration_inputs[kind],completed_utc=datetime.now(timezone.utc).isoformat())
        dump(done,result);completed[kind]=result
        x=result['metrics'];med=x['medians']
        print(f'{kind} variant records {result["variant_records"]} annotation rows {result["annotation_rows"]} '
              f'preferred rows {result["preferred_rows"]} records unchanged YES',flush=True)
        print('Median DP',med['DP'],'median VAF',med['AF'],'median alt depth',med['ALT_DEPTH'],flush=True)
        print('DP <10',x['DP_below_10'],'alt depth <3',x['alternate_depth_below_3'],
              'missing DP',x['missing_counts']['DP'],'missing alt depth',x['missing_counts']['ALT_DEPTH'],flush=True)
        print('Warning lines',warnings[kind]['nonempty_lines'],'scope: variant type run',flush=True)
    summary_fields=['Sample','Variant_type','Variant_records','Annotation_rows','Preferred_rows',
        'Median_DP','Median_sample_VAF','Median_alternate_depth','DP_below_10',
        'Alternate_depth_below_3','Missing_DP','Missing_alternate_depth','VEP_run_warning_lines']
    summary=dest/'annotation_table_summary.tsv';partial=dest/('annotation_table_summary.tsv.partial.'+str(os.getpid()))
    with partial.open('x',newline='') as h:
        writer=csv.writer(h,delimiter='\t',lineterminator='\n');writer.writerow(summary_fields)
        for kind,r in completed.items():
            x=r['metrics'];med=x['medians']
            vals=[c['SAMPLE'],kind,r['variant_records'],r['annotation_rows'],r['preferred_rows'],
                med['DP'],med['AF'],med['ALT_DEPTH'],x['DP_below_10'],x['alternate_depth_below_3'],
                x['missing_counts']['DP'],x['missing_counts']['ALT_DEPTH'],r['warning']['nonempty_lines']]
            writer.writerow(['.' if value is None else value for value in vals])
    if summary.exists():
        if summary.read_bytes()!=partial.read_bytes():fail('Existing summary differs.')
        partial.unlink()
    else:partial.rename(summary)
    dump(dest/'tables_manifest.json',dict(status='completed',sample=c['SAMPLE'],package_version='5.0',
        vep_manifest=str(manifest_path),vep_manifest_sha256=sha(manifest_path),
        type_manifests={k:str(dest/k/'table_manifest.json') for k in completed},
        record_counts={k:r['variant_records'] for k,r in completed.items()},
        files={k:r['files'] for k,r in completed.items()},summary_tsv=str(summary),
        duplicate_evidence_vcf=cat['duplicate_evidence_vcf'],
        reference_unresolved_vcf=cat['reference_unresolved_vcf'],
        reference_unresolved_alleles=cat['reference_unresolved_alleles'],
        total_retained_source_allele_records=cat['total_retained_source_allele_records'],
        warning_review={k:r['warning'] for k,r in completed.items()},
        free_bytes_after=shutil.disk_usage(dest).free,completed_utc=datetime.now(timezone.utc).isoformat()))
    print('Comparator annotation tables checks: PASSED',flush=True)
    print('Comparator tables:',dest,flush=True)

if __name__=='__main__':
    try:main()
    except (ValueError,OSError,EOFError,KeyError,subprocess.SubprocessError) as error:
        print('Comparator annotation table export stopped:',error,file=sys.stderr)
        sys.exit(1)
