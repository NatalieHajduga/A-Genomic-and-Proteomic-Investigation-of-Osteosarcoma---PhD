# Chapter 3: Illumina short-read analysis

These resources process paired-end whole genome sequencing data and produce small variant and structural variant evidence. The upstream Snakemake workflow performs read QC, alignment, duplicate marking, base quality recalibration, tumour-only GATK calling and VEP annotation. The R/PowerShell workflow prepares and filters small variant tables, adds protein accession annotations and generates descriptive summaries. Manta analyses structural variants independently from the final indexed BAMs.

## Order of execution

Configure the upstream resources and batch inputs before launching stage 1. Once the final BAMs and annotated small variant calls are ready, the configured post-processing route (2) and Manta route (3) can proceed independently. The tables list automatic calls beneath their manual entry point; the launcher runs these helpers as part of its workflow.

### 1. Upstream WGS processing

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| I1.1 | [run_batch.sh](<sr_hg38_wgs_pipeline/run_batch.sh>) | Manual entry point: launch the selected batch | Launched a selected batch configuration with Conda, resource limits and timestamped run logging. |
| I1.2 | [.env_paths.sh](<sr_hg38_wgs_pipeline/.env_paths.sh>) | Automatically sourced by run_batch.sh | Set the recorded Conda, cache and temporary-directory locations for the upstream workflow. |
| I1.3 | [Snakefile](<sr_hg38_wgs_pipeline/Snakefile>) | Automatically evaluated by Snakemake | Defined FASTQ QC, BWA alignment, merging, duplicate marking, base recalibration, tumour-only Mutect2 calling/filtering, VEP annotation and QC targets. |
| I1.4 | [functions.py](<sr_hg38_wgs_pipeline/SCRIPTS/functions.py>) | Automatically included by Snakefile; contains Snakemake DSL | Provided Snakemake input functions, sample/read-group validation, mode checks and conditional command arguments; included Snakemake syntax. |

### 2. Configured small variant filtering and summaries

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| I2.1 | [run_configured_analysis.ps1](<sr_hg38_wgs_configured_analysis_v5_20260911/run_configured_analysis.ps1>) | Manual entry point: launches configured analysis | Launched the configured R analysis with sample selection, dry-run and resume options. |
| I2.2 | [run_configured_analysis.R](<sr_hg38_wgs_configured_analysis_v5_20260911/run_configured_analysis.R>) | Automatic orchestrator, called by the PowerShell launcher | Orchestrated preparation, both filters, configured branch selection, UniProt mapping, MAF summaries and plots. |
| I2.3 | [prepare_inputs_v5.ps1](<sr_hg38_wgs_configured_analysis_v5_20260911/prepare_inputs_v5.ps1>) | Automatic preparation wrapper, called by the R runner | Called the v4 preparation script with PowerShell 7 native argument handling. |
| I2.4 | [prepare_v4_inputs.ps1](<sr_hg38_wgs_postprocessing_v4_20260911/prepare_v4_inputs.ps1>) | Automatically called by the v5 preparation wrapper | Queried PASS VCF alleles with Docker/BCFtools and paired them with VEP inputs using an external sample manifest. |
| I2.5 | [build_variant_table_v4.R](<sr_hg38_wgs_postprocessing_v4_20260911/build_variant_table_v4.R>) | Automatically called by v4 input preparation | Converted PASS bcftools queries into validated allele, depth and allele-fraction input tables. |
| I2.6 | [snvfiltering_v5_tumour_only_minimal.R](<sr_hg38_wgs_postprocessing_v4_20260911/snvfiltering_v5_tumour_only_minimal.R>) | Automatically called after input preparation; SNV-only branch | Applied the supplied Masood SNV-only criteria and wrote primary and historical flag-excluded sensitivity tables. |
| I2.7 | [filtering_tumour_only_snv_indel_v4_production.R](<sr_hg38_wgs_postprocessing_v4_20260911/filtering_tumour_only_snv_indel_v4_production.R>) | Automatically called after preparation; broader SNV/indel/MNV branch | Applied the supplied Alex exact-allele SNV/indel/MNV filters and produced auditable candidates, MAFs and sensitivity outputs. |
| I2.8 | [render_basic_maf_summary_v5.R](<sr_hg38_wgs_configured_analysis_v5_20260911/render_basic_maf_summary_v5.R>) | Automatically called when the required MAF has been generated | Rendered descriptive MAF summary panels. |
| I2.9 | [custom_driver_multihit_oncoplot_v5.R](<sr_hg38_wgs_configured_analysis_v5_20260911/custom_driver_multihit_oncoplot_v5.R>) | Automatically called after the corresponding merged MAF has been generated | Plotted distinct events in configured sample/gene cells without collapsing multiple hits. |

### 3. Manta structural variant branch

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| I3.0 | [00_sv_paths.sh](<Illumina_structural_variant_scripts/00_sv_paths.sh>) | Configure first; sourced by the package wrappers | Defined sample, reference and structural-calling paths and shared checks. |
| I3.1 | [01_manta_calling.sh](<Illumina_structural_variant_scripts/01_manta_calling.sh>) | Run in the listed order | Called structural variants from each indexed Illumina BAM independently using Manta. |
| I3.2 | [02_sv_output_checks.sh](<Illumina_structural_variant_scripts/02_sv_output_checks.sh>) | Run in the listed order | Checked structural call outputs, sample identity and record counts by filter/type. |
| I3.3 | [03_pass_separation.sh](<Illumina_structural_variant_scripts/03_pass_separation.sh>) | Run in the listed order | Extracted and verified the indexed Manta PASS call set. |
| I3.4 | [04_export_manta_results.sh](<Illumina_structural_variant_scripts/04_export_manta_results.sh>) | Run in the listed order | Exported verified Manta callsets and supporting records to the analysis drive. |

## How to run the resources

### Upstream WGS workflow

Prepare paired-end FASTQ files, the sample/read-group manifests, the GRCh38 reference and associated GATK population/known-site resources, and the VEP 116 cache. Configure `config.yaml`, the chosen batch overlay, `.env_paths.sh` and the project path in `run_batch.sh`. Use Snakemake 9.23 or later with Conda and the package's `ENVS/` definitions.

Launch the selected batch from the configured pipeline directory:

```bash
bash run_batch.sh configs/config.Saos2_p26.yaml
```

Snakemake schedules its rules according to their input dependencies. Final recalibrated BAMs feed the independent Manta branch, while filtered and annotated small variant calls feed downstream preparation.

### Configured small variant analysis

Prepare a tab-separated manifest containing `pipeline_id`, `biological_name`, `include_downstream`, `identity_status`, `vcf_path` and `vep_path`. Configure `config.analysis.yaml`, the executable paths and the preparation wrapper. The workflow uses PowerShell 7, console R, Docker/BCFtools, tidyverse, yaml and maftools. Set the D: output and temporary paths to the configured project location.

From the configured v5 folder, validate the configuration and then launch the selected thesis samples:

```powershell
.\run_configured_analysis.ps1 -DryRun -SampleId Saos2_p26,HoS_p9,U2os_p16,Mg63_p11,Hfob_p2
.\run_configured_analysis.ps1 -SampleId Saos2_p26,HoS_p9,U2os_p16,Mg63_p11,Hfob_p2
```

The runner prepares PASS VCF/VEP pairs, runs both filters and generates the configured branch summaries. The broader Alex filter's `03_TumourOnlyCandidate_WGS_Filtered_Nonsyn.tsv` retains eligible flagged-gene candidates and supplies the primary ONT–Illumina comparison. Its `06_SensitivityOnly_Filtered_Nonsyn_FlagGenesExcluded.tsv` supplies the flag-exclusion sensitivity analysis. The supplied plotting configuration selects `historical_55_removed` for osteosarcoma summaries.

### Manta structural analysis

Configure `00_sv_paths.sh` with the final indexed BAM, reference and sample identifier. Activate the Manta environment and run the numbered scripts in its table. For example, from the repository root:

```bash
export SAMPLE=Saos2_p26
bash chapters/chapter03/Illumina/Illumina_structural_variant_scripts/01_manta_calling.sh
bash chapters/chapter03/Illumina/Illumina_structural_variant_scripts/02_sv_output_checks.sh
bash chapters/chapter03/Illumina/Illumina_structural_variant_scripts/03_pass_separation.sh
bash chapters/chapter03/Illumina/Illumina_structural_variant_scripts/04_export_manta_results.sh
```

Use the same reference as the input alignment. The PASS structural calls and filtered small variant tables are then available for the combined genomic comparisons and Chapter 5 integration.
