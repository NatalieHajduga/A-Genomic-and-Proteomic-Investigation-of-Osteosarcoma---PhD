"""COMPARATOR v4: VEP 116.0 annotation with streaming reconciliation.

Annotation options match the supplied cancer script. This helper validates
input identity, original caller fields, INFO provenance, CSQ completeness and
one PICK per biallelic record. Only completed and checksum verified types can
be reused. No existing annotation is overwritten.
"""
from collections import Counter
from datetime import datetime,timezone
import gzip
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
from comparator_records import sha,dump,record_fields,records,env_paths,run,count_index,fail

VEP_VERSION='116.0'
BASE_OPTIONS=['--format','vcf','--vcf','--compress_output','bgzip',
 '--cache','--offline','--cache_version','116','--assembly','GRCh38',
 '--species','homo_sapiens','--fork','4','--everything','--check_existing',
 '--flag_pick_allele','--no_progress']

def parse_info(value):
    data={}
    if value=='.':return data
    for entry in value.split(';'):
        if not entry:continue
        key,sep,val=entry.partition('=')
        if key in data:fail('Repeated INFO field: '+key)
        data[key]=val if sep else None
    return data

def header(path,sample,annotated):
    columns=None;csq=None;vep=[]
    with gzip.open(path,'rt') as h:
        for line in h:
            if line.startswith('##VEP='):vep.append(line.rstrip())
            if line.startswith('##INFO=<ID=CSQ,'):
                if csq is not None:fail('More than one CSQ declaration.')
                match=re.search(r'Format:\s*([^"\n]+)',line)
                if not match:fail('CSQ field description is absent.')
                csq=match.group(1).strip().split('|')
            if line.startswith('#CHROM'):
                columns=line.rstrip().split('\t');break
    if columns is None or len(columns)!=10 or columns[9:]!=[sample]:fail('VCF sample or columns differ.')
    if annotated and (not csq or 'PICK' not in csq):fail('CSQ declaration with PICK field required.')
    if not annotated and csq is not None:fail('VEP input already has a CSQ annotation.')
    return dict(columns=columns,csq_fields=csq,vep_headers=vep)

def validate(input_path,output_path,sample,expected):
    hi=header(input_path,sample,False);ho=header(output_path,sample,True)
    pick_index=ho['csq_fields'].index('PICK');width=len(ho['csq_fields'])
    counts=Counter();flags=Counter()
    for source,result in zip_longest(records(input_path),records(output_path)):
        if source is None or result is None:fail('VEP input and output record counts differ.')
        f,d,alts=source;g,e,out_alts=result
        if len(alts)!=1 or f[6]!='PASS':fail('Expected biallelic PASS annotation input.')
        if f[:7]!=g[:7] or f[8:]!=g[8:]:
            fail(f'VEP changed or reordered allele/caller fields at {f[0]}:{f[1]}.')
        original=parse_info(f[7]);annotated=parse_info(g[7])
        if 'CSQ' in original:fail('Input already contains CSQ data.')
        if any(k not in annotated or annotated[k]!=v for k,v in original.items()):
            fail(f'VEP changed source INFO evidence at {f[0]}:{f[1]}.')
        csq=annotated.get('CSQ')
        if not csq or csq=='.':fail(f'CSQ annotation missing at {f[0]}:{f[1]}.')
        preferred=0
        for annotation in csq.split(','):
            fields=annotation.split('|')
            if len(fields)>width:fail('CSQ entry exceeds declared field count.')
            if len(fields)<=pick_index:fields+=['']*(pick_index+1-len(fields))
            preferred+=fields[pick_index]=='1';counts['CSQ_entries']+=1
        if preferred!=1:fail(f'Expected one PICK entry at {f[0]}:{f[1]}; observed {preferred}.')
        counts['records']+=1;counts['records_with_one_PICK']+=1
        for key in ['COMPARATOR_REPRESENTATIVE_ONLY','COMPARATOR_DUPLICATE_GT_CONFLICT']:
            if key in original:flags[key]+=1
    if counts['records']!=expected:fail('Annotated count differs from catalogue manifest.')
    return dict(**counts,source_alleles_and_caller_fields='PASSED',source_INFO_provenance='PASSED',
                CSQ_completeness='PASSED',one_PICK_per_record='PASSED',
                comparator_flag_counts=dict(flags),CSQ_fields=ho['csq_fields'],VEP_headers=ho['vep_headers'])

def command(c,input_path,output_path,stats,warnings):
    return [c['CONDA'],'run','--no-capture-output','-p',c['VEP_ENV'],'vep',
            '--input_file',str(input_path),'--output_file',str(output_path),
            *BASE_OPTIONS,'--dir_cache',c['CACHE'],'--fasta',c['REF'],
            '--stats_file',str(stats),'--warning_file',str(warnings)]

def annotate(cmd,log_path,output_path,label):
    start=time.monotonic();last_report=start
    with log_path.open('w') as log:
        proc=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT)
        try:
            while proc.poll() is None:
                try:proc.wait(timeout=60)
                except subprocess.TimeoutExpired:pass
                now=time.monotonic()
                if proc.poll() is None and now-last_report>=300:
                    size=output_path.stat().st_size if output_path.exists() else 0
                    free=shutil.disk_usage(output_path.parent).free
                    print(f'{label} VEP running: {(now-start)/60:.1f} min; compressed output {size/1024**3:.2f} GiB; free {free/1024**3:.1f} GiB',flush=True)
                    last_report=now
            status=proc.returncode
        finally:
            if proc.poll() is None:proc.terminate();proc.wait()
    print(f'{label} VEP exit code: {status}',flush=True)
    if status:fail(f'{label} VEP failed; inspect {log_path}')
    return time.monotonic()-start

def main():
    c=env_paths();c.update({k:os.environ[k] for k in ['CONDA','CACHE','CATALOGUE_STAGE']})
    c['VEP_ENV']=os.environ['COMPARATOR_VEP_ENVIRONMENT'];c['VEP_STAGE']=os.environ['COMPARATOR_VEP_STAGE']
    catalogue_path=Path(c['CATALOGUE_STAGE'])/'catalogue_manifest.json'
    cat=json.loads(catalogue_path.read_text())
    if cat['status']!='completed' or not cat['ready_for_annotation'] or cat['sample']!=c['SAMPLE']:
        fail('Completed comparator unique catalogue required.')
    if cat['remaining_duplicate_keys']!=0 or cat['type_counts'].get('OTHER',0)!=0:
        fail('Expected a catalogue with no duplicate keys or unresolved OTHER annotation inputs.')
    if sha(cat['unique_vcf'])!=cat['unique_sha256']:fail('Unique catalogue checksum changed.')
    for path_key,sha_key in [('duplicate_evidence_vcf','duplicate_evidence_sha256'),
                             ('reference_unresolved_vcf','reference_unresolved_sha256')]:
        if sha(cat[path_key])!=cat[sha_key]:fail('Comparator source evidence checksum changed.')
    norm=json.loads(Path(cat['source_manifest']).read_text())
    if sha(cat['source_manifest'])!=cat['source_manifest_sha256']:fail('Source normalisation manifest changed.')
    ref_sha=sha(c['REF'])
    if ref_sha!=norm['reference_sha256']:fail('Annotation FASTA differs from normalisation reference.')
    if not Path(c['CONDA']).is_file() or not Path(c['VEP_ENV']).is_dir():fail('Existing Conda and VEP environment required.')
    cache_info=Path(c['CACHE'])/'homo_sapiens/116_GRCh38/info.txt'
    if not cache_info.is_file():fail('Human GRCh38 release 116 cache info.txt is missing.')
    help_run=subprocess.run([c['CONDA'],'run','--no-capture-output','-p',c['VEP_ENV'],'vep','--help'],capture_output=True,text=True)
    help_text=help_run.stdout+'\n'+help_run.stderr
    if help_run.returncode:fail('VEP help/version check failed: '+help_text[-3000:])
    version=re.search(r'ensembl[-_]vep\s*[:=]\s*(\d+(?:\.\d+)?)',help_text,re.I)
    if not version or version.group(1)!=VEP_VERSION:fail('VEP 116.0 was expected; inspect the installed environment version.')
    input_hashes={}
    for kind in ['SNV','INDEL']:
        source=Path(cat['files'][kind]);header(source,c['SAMPLE'],False)
        if count_index(c['BCFTOOLS'],source)!=cat['type_counts'][kind]:fail('Catalogue type index count differs.')
        input_hashes[kind]=sha(source)
    root=Path(c['VEP_STAGE']);root.mkdir(parents=True,exist_ok=True)
    implicit_ini=Path.home()/'.vep/vep.ini'
    fingerprint=dict(package_version='4.0',sample=c['SAMPLE'],catalogue_manifest=str(catalogue_path),
        catalogue_manifest_sha256=sha(catalogue_path),input_sha256=input_hashes,
        reference=str(c['REF']),reference_sha256=ref_sha,vep_version=VEP_VERSION,
        conda=c['CONDA'],vep_environment=c['VEP_ENV'],cache=str(Path(c['CACHE']).resolve()),
        cache_info_sha256=sha(cache_info),annotation_options=BASE_OPTIONS,
        bcftools_version=c['version_text'],
        implicit_vep_ini=str(implicit_ini) if implicit_ini.exists() else None,
        implicit_vep_ini_sha256=sha(implicit_ini) if implicit_ini.exists() else None,
        ambient_VEP_environment_sha256={k:hashlib.sha256(os.environ[k].encode()).hexdigest()
                                        for k in sorted(os.environ) if k.startswith('VEP_')})
    cfg=root/'run_configuration.json'
    if cfg.exists():
        if json.loads(cfg.read_text())!=fingerprint:fail('Existing VEP run configuration differs; files retained.')
    else:
        if any(root.iterdir()):fail('Existing annotation directory lacks a matching run configuration.')
        dump(cfg,fingerprint)
    (root/'VEP_help_and_versions.txt').write_text(help_text)
    (root/'cache_info.txt').write_text(cache_info.read_text())
    print('Comparator VEP started:',datetime.now(timezone.utc).isoformat(),flush=True)
    print('VEP version:',version.group(1),'cache: human GRCh38 release 116; workers: 4',flush=True)
    print('Free space at start (GiB):',round(shutil.disk_usage(root).free/1024**3,2),flush=True)
    completed={}
    for kind in ['SNV','INDEL']:
        dest=root/kind;done=dest/'annotation_manifest.json';source=Path(cat['files'][kind])
        expected=cat['type_counts'][kind]
        if done.exists():
            previous=json.loads(done.read_text())
            if previous['status']!='completed' or previous['input_sha256']!=input_hashes[kind]:fail('Completed annotation input differs.')
            if sha(previous['annotated_vcf'])!=previous['annotated_sha256']:fail('Completed annotation checksum changed.')
            if not Path(previous['annotated_vcf']+'.tbi').is_file() or count_index(c['BCFTOOLS'],previous['annotated_vcf'])!=expected:
                fail('Completed annotation index differs or is absent.')
            print(f'{kind}: existing validated annotation retained ({expected} records).',flush=True)
            completed[kind]=previous;continue
        dest.mkdir(exist_ok=False)
        prefix=f"{c['SAMPLE']}_ONT_clair3_comparator_{kind}_PASS_VEP"
        output=dest/(prefix+'.vcf.gz');stats=dest/(prefix+'_summary.html')
        warnings=dest/(prefix+'_warnings.log');log=dest/(prefix+'_run.log')
        cmd=command(c,source,output,stats,warnings)
        dump(dest/'command.json',dict(argv=cmd,input_sha256=input_hashes[kind],expected_records=expected))
        print(f'{kind}: annotating {expected} unique alleles; log: {log}',flush=True)
        elapsed=annotate(cmd,log,output,kind)
        if not output.is_file() or not stats.is_file():fail('VEP output or HTML summary missing.')
        print(f'{kind}: checking all records, caller fields, evidence flags and CSQ annotations...',flush=True)
        result=validate(source,output,c['SAMPLE'],expected)
        if sha(source)!=input_hashes[kind]:fail('VEP input changed during annotation.')
        run([c['BCFTOOLS'],'index','-t',output])
        if count_index(c['BCFTOOLS'],output)!=expected:fail('VEP output index count differs.')
        warning_count=0
        if warnings.exists():
            with warnings.open(errors='replace') as h:warning_count=sum(bool(line.strip()) for line in h)
        current=dict(status='completed',sample=c['SAMPLE'],variant_type=kind,vep_version=VEP_VERSION,
            input_vcf=str(source),input_sha256=input_hashes[kind],annotated_vcf=str(output),annotated_sha256=sha(output),
            validation=result,annotation_elapsed_seconds=round(elapsed,2),
            warning_file=str(warnings) if warnings.exists() else None,warning_nonempty_lines=warning_count,
            warning_review='Review required' if warning_count else 'No nonempty warning file lines observed',
            stats_html=str(stats),run_log=str(log),completed_utc=datetime.now(timezone.utc).isoformat())
        dump(done,current);completed[kind]=current
        print(f'{kind} annotated records: {result["records"]}',flush=True)
        print(f'{kind} source/caller/evidence and one-PICK checks: PASSED',flush=True)
        print(f'{kind} warning lines: {warning_count}; annotation time: {elapsed/3600:.2f} hours',flush=True)
    overall=dict(status='completed',sample=c['SAMPLE'],package_version='4.0',
        catalogue_manifest=str(catalogue_path),catalogue_manifest_sha256=sha(catalogue_path),
        annotated_record_counts={k:completed[k]['validation']['records'] for k in completed},
        files={k:completed[k]['annotated_vcf'] for k in completed},
        type_manifests={k:str(root/k/'annotation_manifest.json') for k in completed},
        duplicate_evidence_vcf=cat['duplicate_evidence_vcf'],
        reference_unresolved_vcf=cat['reference_unresolved_vcf'],reference_unresolved_alleles=cat['reference_unresolved_alleles'],
        original_source_allele_records=cat['total_retained_source_allele_records'],
        warning_review_required=any(completed[k]['warning_nonempty_lines'] for k in completed),
        reference_sha256=ref_sha,free_bytes_after=shutil.disk_usage(root).free,
        completed_utc=datetime.now(timezone.utc).isoformat())
    dump(root/'vep_manifest.json',overall)
    print('Comparator VEP annotation checks: PASSED',flush=True)
    print('Comparator VEP outputs:',root,flush=True)

if __name__=='__main__':
    try:main()
    except (ValueError,OSError,EOFError,KeyError,subprocess.SubprocessError) as error:
        print('Comparator VEP stopped:',error,file=sys.stderr)
        sys.exit(1)
