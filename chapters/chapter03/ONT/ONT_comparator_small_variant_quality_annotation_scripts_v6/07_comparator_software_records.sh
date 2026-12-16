#!/usr/bin/env bash
# COMPARATOR: software, cache, reference and HAC model provenance.
# This stage records the installed software and current model files after the
# completed hFOB analysis. Existing analysis outputs are retained unchanged.
# Recorded current installations alone do not prove historical file identity.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_comparator_paths.sh"
export COMPARATOR_RECORD_SCRIPT="$SCRIPT_DIR/07_comparator_software_records.sh"
export COMPARATOR_CLAIR3_ENVIRONMENT="${COMPARATOR_CLAIR3_ENVIRONMENT:-$HOME/miniconda3/envs/clairs-to}"
export COMPARATOR_CLAIR3_MODEL="${COMPARATOR_CLAIR3_MODEL:-$COMPARATOR_CLAIR3_ENVIRONMENT/bin/models/r1041_e82_400bps_hac_v500}"
export COMPARATOR_RECORD_ROOT="${COMPARATOR_RECORD_ROOT:-$ONT/logs/${SAMPLE}_ONT_comparator_software_records}"
trap 'status=$?; printf "Comparator software records script exit code: %s\n" "$status"' EXIT
"$PYTHON" - <<'PY'
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

def digest(path):
    result=hashlib.sha256()
    with open(path,'rb') as h:
        for block in iter(lambda:h.read(8*1024*1024),b''):result.update(block)
    return result.hexdigest()

def save(path,data):path.write_text(json.dumps(data,indent=2)+'\n')

def main():
    sample=os.environ['SAMPLE'];ont=Path(os.environ['ONT'])
    if sample in {'MG63_P5','U2OS_P9','Saos2_P17','HOS_P5'}:
        raise ValueError('This script records comparator provenance only.')
    conda=Path(os.environ['CONDA']);bcf=Path(os.environ['BCFTOOLS'])
    env=Path(os.environ['COMPARATOR_CLAIR3_ENVIRONMENT'])
    model=Path(os.environ['COMPARATOR_CLAIR3_MODEL']);ref=Path(os.environ['REF'])
    cache=Path(os.environ['CACHE'])/'homo_sapiens/116_GRCh38/info.txt'
    summary_path=Path(os.environ['COMPARATOR_SUMMARY_STAGE'])/'summary_manifest.json'
    norm_path=Path(os.environ['NORM_STAGE'])/'normalisation_manifest.json'
    for path in [conda,bcf,ref,cache,summary_path,norm_path]:
        if not path.is_file():raise ValueError('Required input missing: '+str(path))
    if not env.is_dir() or not model.is_dir():raise ValueError('Existing Clair3 environment and model directory required.')
    model_files=sorted(p for p in model.rglob('*') if p.is_file())
    if not model_files:raise ValueError('HAC model directory has no files.')
    summary=json.loads(summary_path.read_text());norm=json.loads(norm_path.read_text())
    if summary['status']!='completed' or summary['sample']!=sample:
        raise ValueError('Completed comparator summary required.')
    table_path=Path(summary['configuration']['table_manifest'])
    if digest(table_path)!=summary['configuration']['table_manifest_sha256']:
        raise ValueError('Completed table manifest checksum changed.')
    now=datetime.now(timezone.utc)
    dest=Path(os.environ['COMPARATOR_RECORD_ROOT'])/now.strftime('%Y%m%dT%H%M%S_%fZ')
    dest.mkdir(parents=True,exist_ok=False)
    print('Comparator software records started:',now.isoformat(),flush=True)
    commands={};notes=[]
    def capture(name,argv,required=True,stdout_only=False):
        argv=[str(x) for x in argv]
        if not Path(argv[0]).is_file():
            if required:raise ValueError('Required executable missing: '+argv[0])
            commands[name]=dict(argv=argv,status='Executable not present',required=False)
            return ''
        result=subprocess.run(argv,capture_output=True,text=True,timeout=120)
        text=result.stdout+('\n'+result.stderr if result.stderr else '')
        target=dest/(name+'.txt');target.write_text(text)
        commands[name]=dict(argv=argv,returncode=result.returncode,output=str(target),required=required)
        if required and result.returncode:raise ValueError('Software query failed; inspect '+str(target))
        return result.stdout if stdout_only else text
    versions=capture('bcftools_version',[bcf,'--version'])
    print('\n'.join(versions.splitlines()[:2]),flush=True)
    package_text=capture('clair3_environment_packages',[conda,'list','--json','-p',env],stdout_only=True)
    packages=json.loads(package_text)
    clair3=[p for p in packages if p['name']=='clair3']
    if len(clair3)!=1:raise ValueError('Exactly one installed Clair3 package record required.')
    print('Clair3 package version:',clair3[0]['version'],flush=True)
    if clair3[0]['version']!='2.0.2':
        notes.append('Current Clair3 version differs from the previously reported calling version 2.0.2; review provenance.')
    vep_help=capture('vep_help_and_versions',[conda,'run','--no-capture-output','-p',os.environ['COMPARATOR_VEP_ENVIRONMENT'],'vep','--help'])
    match=re.search(r'ensembl[-_]vep\s*[:=]\s*(\d+(?:\.\d+)?)',vep_help,re.I)
    vep_version=match.group(1) if match else None
    print('Current VEP version:',vep_version or 'Not parsed; full query saved',flush=True)
    tables=json.loads(table_path.read_text());vep_manifest=Path(tables['vep_manifest'])
    if digest(vep_manifest)!=tables['vep_manifest_sha256']:
        raise ValueError('Completed VEP manifest checksum changed.')
    vep_config=vep_manifest.parent/'run_configuration.json'
    recorded_vep=json.loads(vep_config.read_text()) if vep_config.exists() else {}
    if vep_version!=recorded_vep.get('vep_version'):
        notes.append('Current VEP version differs from the recorded annotation version, or could not be parsed.')
    # Longphase is recorded when installed, even if --version prints help and
    # returns nonzero. Installation is distinguished from actual use in calling.
    longphase=capture('longphase_version_or_help',[env/'bin/longphase','--version'],False)
    if longphase:print('\n'.join(longphase.splitlines()[:10]),flush=True)
    capture('whatshap_version',[env/'bin/whatshap','--version'],False)
    capture('caller_samtools_version',[env/'bin/samtools','--version'],False)
    cache_text=cache.read_text();(dest/'vep_cache_info.txt').write_text(cache_text)
    cache_matches_recorded=(digest(cache)==recorded_vep.get('cache_info_sha256'))
    if not cache_matches_recorded:
        notes.append('Current VEP cache info differs from the annotation snapshot, or its earlier checksum is unavailable; both records are retained.')
    print('VEP cache: human GRCh38 release 116',flush=True)
    print('\n'.join(cache_text.splitlines()[:30]),flush=True)
    model_records=[]
    with (dest/'clair3_HAC_model_checksums.sha256').open('x') as h:
        for path in model_files:
            checksum=digest(path)
            model_records.append(dict(path=str(path),relative_path=str(path.relative_to(model)),
                                      size_bytes=path.stat().st_size,sha256=checksum))
            h.write(checksum+'  '+str(path)+'\n')
            print(checksum+'  '+str(path),flush=True)
    print('Checking alignment reference identity...',flush=True)
    reference_sha=digest(ref)
    if reference_sha!=norm['reference_sha256']:
        raise ValueError('Current FASTA checksum differs from the completed normalisation reference.')
    print('Reference identity with normalisation: PASSED',flush=True)
    # Preserve the caller configuration text where available. It is evidence of
    # the run settings, whereas a query of installed software is a later snapshot.
    caller_log=ont/'variants'/f'{sample}_ONT_clair3/run_clair3.log'
    config_lines=[]
    if caller_log.exists():
        for line in caller_log.read_text(errors='replace').splitlines():
            if any(term in line.upper() for term in ['MODEL','PLATFORM','LONGPHASE','WHATSHAP','GVCF','THREADS']):
                config_lines.append(line)
    (dest/'calling_configuration_excerpt.txt').write_text('\n'.join(config_lines)+'\n')
    header_path=ont/'reads'/f'{sample}_ONT_basecalled_header.txt'
    basecalling={}
    if header_path.exists():
        text=header_path.read_text(errors='replace')
        (dest/'basecalled_BAM_header.txt').write_text(text)
        basecalling=dict(source=str(header_path),sha256=digest(header_path),
                         model_identifiers=sorted(set(re.findall(r'basecall_model=([^\s]+)',text))))
    model_path_found=any(str(model) in line for line in config_lines)
    if not model_path_found:
        notes.append('Model files were checksummed at recording time; the exact directory path was not located in the saved calling log excerpt.')
    if not basecalling:notes.append('Saved basecalled BAM header was not present locally; previous basecalling records remain applicable.')
    save(dest/'software_records.json',dict(status='completed',sample=sample,recorded_utc=now.isoformat(),
        scope='Current software/resource snapshot with linked completed analysis provenance',
        clair3_package=clair3[0],previously_reported_calling_version='2.0.2',current_vep_version=vep_version,
        recorded_vep_version=recorded_vep.get('vep_version'),commands=commands,
        model_directory=str(model),model_files=model_records,model_path_found_in_calling_log=model_path_found,
        model_identity_limit='Current checksums do not independently prove historical model file identity.',
        reference=dict(path=str(ref),sha256=reference_sha,normalisation_match=True),
        cache_info=dict(path=str(cache),sha256=digest(cache),matches_recorded_annotation=cache_matches_recorded),basecalling=basecalling,
        completed_summary=dict(path=str(summary_path),sha256=digest(summary_path)),
        completed_tables=dict(path=str(table_path),sha256=digest(table_path)),
        completed_vep=dict(path=str(vep_manifest),sha256=digest(vep_manifest)),
        original_calling_log=dict(path=str(caller_log),sha256=digest(caller_log)) if caller_log.exists() else None,
        exploratory_records=summary['total_exploratory_records'],
        warning_review=summary['warning_review'],notes=notes,
        script=dict(path=os.environ['COMPARATOR_RECORD_SCRIPT'],sha256=digest(os.environ['COMPARATOR_RECORD_SCRIPT'])),
        python_executable=sys.executable,python_version=sys.version))
    for note in notes:print('Provenance note:',note,flush=True)
    print('Model files checksummed:',len(model_records),flush=True)
    print('Comparator software records: COMPLETED',flush=True)
    print('Software records:',dest,flush=True)

try:main()
except (ValueError,OSError,KeyError,subprocess.SubprocessError) as error:
    print('Comparator software recording stopped:',error,file=sys.stderr)
    sys.exit(1)
PY
