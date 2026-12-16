"""COMPARATOR v6: preferred consequence summaries with source evidence retained.

Selection matches the supplied cancer step: preferred BIOTYPE protein_coding
and IMPACT HIGH or MODERATE. No new quality, population or somatic filter is used.
"""
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from comparator_records import sha, dump, env_paths, fail
from comparator_tables import BASE_FIELDS, EXTRA_FIELDS, FLAGS, gzip_table_check

CRITERIA=dict(source='preferred_VEP_annotation',biotype='protein_coding',
              impacts=['HIGH','MODERATE'],additional_quality_filters=[],
              additional_population_filters=[],somatic_classification=False,
              final_prioritisation=False)

def write_summary(path,groups):
    with path.open('x',newline='') as h:
        writer=csv.writer(h,delimiter='\t',lineterminator='\n')
        writer.writerow(['Summary','Category','Variant_count'])
        for label,counter in groups:
            for category,n in sorted(counter.items(),key=lambda item:(-item[1],item[0])):
                writer.writerow([label,category,n])

def main():
    csv.field_size_limit(2**31-1)
    c=env_paths();sample=c['SAMPLE']
    tables_path=Path(os.environ['COMPARATOR_TABLE_STAGE'])/'tables_manifest.json'
    tables=json.loads(tables_path.read_text())
    if tables['status']!='completed' or tables['sample']!=sample:fail('Completed comparator tables required.')
    inputs={};manifests={}
    for kind in ['SNV','INDEL']:
        mp=Path(tables['type_manifests'][kind]);m=json.loads(mp.read_text())
        if m['status']!='completed' or m['sample']!=sample or m['variant_type']!=kind:
            fail('Table type or sample identity differs.')
        expected=tables['record_counts'][kind]
        if m['preferred_rows']!=expected or m['variant_records']!=expected or not m['one_PICK_per_record']:
            fail('Table manifest does not establish one preferred row per allele.')
        source=Path(m['files']['preferred_annotations'])
        if str(source)!=tables['files'][kind]['preferred_annotations']:
            fail('Preferred input paths differ across manifests.')
        if sha(source)!=m['sha256']['preferred_annotations']:fail('Preferred table checksum changed.')
        if m['warning']!=tables['warning_review'][kind]:fail('Warning context differs across manifests.')
        inputs[kind]=dict(preferred_table=str(source),sha256=m['sha256']['preferred_annotations'],
                          table_manifest=str(mp),table_manifest_sha256=sha(mp),expected_records=expected)
        manifests[kind]=m
    # Original evidence remains separately accessible, rather than being counted
    # as additional selected alleles in the unique annotation catalogue.
    for name in ['duplicate_evidence_vcf','reference_unresolved_vcf']:
        if not Path(tables[name]).is_file():fail('Linked comparator evidence is absent: '+tables[name])
    config=dict(package_version='6.0',sample=sample,table_manifest=str(tables_path),
        table_manifest_sha256=sha(tables_path),inputs=inputs,criteria=CRITERIA,
        helper_sha256=sha(__file__),software=c['version_text'])
    dest=Path(os.environ['COMPARATOR_SUMMARY_STAGE']);done=dest/'summary_manifest.json'
    if dest.exists():
        if not done.is_file():fail('Existing summary directory is incomplete; files retained.')
        previous=json.loads(done.read_text())
        if previous['status']!='completed' or previous['configuration']!=config:
            fail('Existing summary configuration differs; files retained.')
        for name,path in previous['files'].items():
            if sha(path)!=previous['sha256'][name]:fail('Existing summary checksum changed.')
        print('Existing validated comparator summaries retained.',flush=True)
        return
    dest.mkdir(parents=True,exist_ok=False);dump(dest/'summary_configuration.json',config)
    print('Comparator summaries started:',datetime.now(timezone.utc).isoformat(),flush=True)
    fields=None;counts=Counter();genes=defaultdict(set);representatives=defaultdict(set)
    conflicts=defaultdict(set);per_type={};files={};partials={}
    coding=dest/(sample+'_ONT_clair3_comparator_small_variants_protein_coding_HIGH_MODERATE.tsv.gz')
    coding_partial=Path(str(coding)+'.partial.'+str(os.getpid()))
    with gzip.open(coding_partial,'xt',compresslevel=1,newline='') as out:
        writer=None
        for kind in ['SNV','INDEL']:
            start=time.monotonic();source=Path(inputs[kind]['preferred_table'])
            impacts=Counter();consequences=Counter();biotypes=Counter();flag_counts=Counter();n=0
            with gzip.open(source,'rt',newline='') as h:
                reader=csv.DictReader(h,delimiter='\t')
                required=set(BASE_FIELDS+EXTRA_FIELDS+['VEP_IMPACT','VEP_BIOTYPE','VEP_Consequence',
                                                      'VEP_Gene','VEP_SYMBOL','VEP_PICK'])
                if reader.fieldnames is None or not required<=set(reader.fieldnames):fail('Required preferred table fields are absent.')
                if len(reader.fieldnames)!=len(set(reader.fieldnames)):fail('Repeated preferred column names.')
                if fields is None:
                    fields=reader.fieldnames
                    writer=csv.DictWriter(out,fieldnames=fields,delimiter='\t',lineterminator='\n')
                    writer.writeheader()
                elif fields!=reader.fieldnames:fail('SNV and INDEL annotation columns differ.')
                if fields!=manifests[kind]['fields']:fail('Preferred table header differs from its manifest.')
                for row in reader:
                    if None in row or any(value is None for value in row.values()):fail('Malformed preferred table row.')
                    if row['Sample_ID']!=sample or row['Variant_type']!=kind or row['FILTER']!='PASS' or row['VEP_PICK']!='1':
                        fail('Sample, type, FILTER or preferred annotation differs.')
                    key=tuple(row[k] for k in ['Chromosome','Position','REF','ALT'])
                    if int(key[1])<1 or ',' in key[3] or row['Allele_key']!=':'.join(key):fail('Invalid preferred allele identity.')
                    observed='SNV' if len(key[2])==len(key[3])==1 else 'INDEL' if len(key[2])!=len(key[3]) else 'OTHER'
                    if observed!=kind:fail('Preferred allele type differs.')
                    warning=manifests[kind]['warning']
                    if int(row['VEP_run_warning_lines'])!=warning['nonempty_lines'] or row['VEP_run_warning_status']!=warning['status']:
                        fail('Preferred row warning context differs from its run manifest.')
                    for flag in FLAGS:
                        if row[flag] not in {'0','1'}:fail('Invalid comparator evidence flag.')
                    impact=row['VEP_IMPACT'] or 'Unspecified';biotype=row['VEP_BIOTYPE'] or 'Unspecified'
                    impacts[impact]+=1;biotypes[biotype]+=1
                    for term in set(row['VEP_Consequence'].split('&')):consequences[term or 'Unspecified']+=1
                    if biotype==CRITERIA['biotype'] and impact in CRITERIA['impacts']:
                        writer.writerow(row);counts[kind]+=1
                        gene=(row['VEP_Gene'],row['VEP_SYMBOL'] or 'No_symbol');genes[gene].add(key)
                        if row['COMPARATOR_REPRESENTATIVE_ONLY']=='1':representatives[gene].add(key)
                        if row['COMPARATOR_DUPLICATE_GT_CONFLICT']=='1':conflicts[gene].add(key)
                        for flag in FLAGS:
                            if row[flag]=='1':flag_counts[flag]+=1
                    n+=1
                    if n%500000==0:print(f'{kind}: {n:,} preferred alleles; {counts[kind]:,} exploratory coding alleles; '
                                         f'{(time.monotonic()-start)/60:.1f} min',flush=True)
            if n!=inputs[kind]['expected_records']:fail('Preferred row count differs from completed tables.')
            if sum(impacts.values())!=n or sum(biotypes.values())!=n:fail('Summary count reconciliation failed.')
            summary=dest/(sample+'_ONT_clair3_comparator_'+kind+'_consequence_summary.tsv')
            partial=Path(str(summary)+'.partial.'+str(os.getpid()))
            write_summary(partial,[('Impact',impacts),('Consequence',consequences),('Biotype',biotypes)])
            files[kind+'_consequence_summary']=str(summary);partials[partial]=summary
            per_type[kind]=dict(variant_records=n,impact_counts=dict(impacts),biotype_counts=dict(biotypes),
                consequence_counts=dict(consequences),exploratory_protein_coding_records=counts[kind],
                selected_comparator_flag_counts=dict(flag_counts),warning=manifests[kind]['warning'])
            print(kind,'impact counts',dict(impacts),'exploratory protein-coding records',counts[kind],flush=True)
    selected_total=sum(counts.values());gzip_table_check(coding_partial,fields,selected_total)
    files['exploratory_protein_coding']=str(coding);partials[coding_partial]=coding
    gene_target=dest/(sample+'_ONT_clair3_comparator_protein_coding_HIGH_MODERATE_gene_summary.tsv')
    gene_partial=Path(str(gene_target)+'.partial.'+str(os.getpid()))
    with gene_partial.open('x',newline='') as h:
        writer=csv.writer(h,delimiter='\t',lineterminator='\n')
        writer.writerow(['Ensembl_gene_ID','Gene_symbol','Distinct_variants',
                         'Representative_alleles','Genotype_conflict_alleles'])
        for gene,keys in sorted(genes.items(),key=lambda item:(-len(item[1]),item[0])):
            writer.writerow([*gene,len(keys),len(representatives[gene]),len(conflicts[gene])])
    files['gene_summary']=str(gene_target);partials[gene_partial]=gene_target
    metric_target=dest/'variant_summary_metrics.tsv';metric_partial=Path(str(metric_target)+'.partial.'+str(os.getpid()))
    with metric_partial.open('x',newline='') as h:
        writer=csv.writer(h,delimiter='\t',lineterminator='\n')
        writer.writerow(['Sample','Variant_type','Preferred_alleles','HIGH','MODERATE','LOW','MODIFIER',
                         'Unspecified','Exploratory_protein_coding_alleles','VEP_run_warning_lines'])
        for kind,r in per_type.items():
            writer.writerow([sample,kind,r['variant_records'],*[r['impact_counts'].get(k,0)
                for k in ['HIGH','MODERATE','LOW','MODIFIER','Unspecified']],
                r['exploratory_protein_coding_records'],r['warning']['nonempty_lines']])
    files['summary_metrics']=str(metric_target);partials[metric_partial]=metric_target
    for kind,entry in inputs.items():
        if sha(entry['preferred_table'])!=entry['sha256'] or sha(entry['table_manifest'])!=entry['table_manifest_sha256']:
            fail('Input changed during summarisation.')
    if sha(tables_path)!=config['table_manifest_sha256']:fail('Completed table manifest changed during summarisation.')
    for partial,target in partials.items():partial.rename(target)
    nonempty_ids={gene for gene,symbol in genes if gene and gene!='.'}
    result=dict(status='completed',sample=sample,package_version='6.0',configuration=config,
        counts_by_type=per_type,total_exploratory_records=selected_total,
        annotated_gene_groups=len(genes),distinct_nonempty_Ensembl_gene_IDs=len(nonempty_ids),
        gene_groups_without_Ensembl_ID=sum(not gene or gene=='.' for gene,symbol in genes),
        files=files,sha256={name:sha(path) for name,path in files.items()},
        duplicate_evidence_vcf=tables['duplicate_evidence_vcf'],
        reference_unresolved_vcf=tables['reference_unresolved_vcf'],
        reference_unresolved_alleles=tables['reference_unresolved_alleles'],
        total_retained_source_allele_records=tables['total_retained_source_allele_records'],
        warning_review=tables['warning_review'],completed_utc=datetime.now(timezone.utc).isoformat())
    dump(done,result)
    print('Total exploratory records',selected_total,'distinct annotated gene groups',len(genes),flush=True)
    print('Distinct nonempty Ensembl gene IDs:',len(nonempty_ids),flush=True)
    print('Comparator descriptive summary checks: PASSED',flush=True)
    print('Comparator summaries:',dest,flush=True)

if __name__=='__main__':
    try:main()
    except (ValueError,OSError,EOFError,KeyError,subprocess.SubprocessError) as error:
        print('Comparator descriptive summaries stopped:',error,file=sys.stderr)
        sys.exit(1)
