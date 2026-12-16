# Illumina execution order

Configure the source paths, reference resources, batch/sample manifests and environments first. The upstream and downstream workflows run in different recorded environments. Original filenames are preserved. Rows marked **automatic** describe calls made by a launcher; do not run them again as extra steps after the launcher has already completed them.

## 1. Upstream WGS processing

Use `run_batch.sh` as the entry point with the appropriate batch overlay. The following rows describe its call/include chain. Configure `config.yaml`, the selected `configs/` overlay, its sample manifests and the `ENVS/` definitions before launch. Historical mixed batches also include non-thesis samples; see the workflow notes before selecting a batch.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| I1.1 | [run_batch.sh](<sr_hg38_wgs_pipeline/run_batch.sh>) | Manual entry point: launch the selected batch | Launched a selected batch configuration with Conda, resource limits and timestamped run logging. |
| I1.2 | [.env_paths.sh](<sr_hg38_wgs_pipeline/.env_paths.sh>) | Automatically sourced by run_batch.sh | Set the recorded Conda, cache and temporary-directory locations for the upstream workflow. |
| I1.3 | [Snakefile](<sr_hg38_wgs_pipeline/Snakefile>) | Automatically evaluated by Snakemake | Defined FASTQ QC, BWA alignment, merging, duplicate marking, base recalibration, tumour-only Mutect2 calling/filtering, VEP annotation and QC targets. |
| I1.4 | [functions.py](<sr_hg38_wgs_pipeline/SCRIPTS/functions.py>) | Automatically included by Snakefile; contains Snakemake DSL | Provided Snakemake input functions, sample/read-group validation, mode checks and conditional command arguments; included Snakemake syntax. |

Snakemake schedules rules by their input dependencies; do not execute rules by their position in the file. The principal data-processing sequence was FASTQ QC/alignment, lane merging, duplicate marking, base recalibration, then tumour-only Mutect2 calling. Orientation and contamination assessments supplied the filtering stage. Passing calls then entered VEP. QC summaries were generated from their required inputs alongside this chain. Read the actual rule definitions for the full dependency graph.

After final BAMs are available, the small variant/post-processing route (2) and independent Manta structural variant route (3) can proceed separately. Neither route requires the other's final results.

## 2. Configured small variant filtering and summaries

The manual entry point is `run_configured_analysis.ps1`, with `config.analysis.yaml` and the thesis sample selection. Its R runner invokes the preparation and filtering helpers below. Internal steps are listed in dependency order; some plot helpers are called more than once, so this list is not a one-call-per-file transcript.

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

The two filters use the same prepared inputs. Neither uses the other's filtered variant table. The runner then selects its configured flag branch, adds metadata/UniProt information and generates derived summaries and figures. If performing individual stages manually, follow this same dependency order instead of also launching the complete configured runner.

The preserved osteosarcoma plotting configuration selects the historical 55-gene exclusion branch. The thesis's primary ONT–Illumina comparison instead uses eligible candidates with those genes retained. Select the correct output as documented in [the Illumina workflow notes](../../../docs/chapter03_illumina_workflow.md). The external downstream input manifest and Docker image are required for preparation and are not supplied here.

## 3. Manta structural variant branch

Starts from final indexed Illumina BAMs from stage 1. It can run independently of stage 2.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| I3.0 | [00_sv_paths.sh](<Illumina_structural_variant_scripts/00_sv_paths.sh>) | Configure first; sourced by the package wrappers | Defined sample, reference and structural-calling paths and shared checks. |
| I3.1 | [01_manta_calling.sh](<Illumina_structural_variant_scripts/01_manta_calling.sh>) | Run in the listed order | Called structural variants from each indexed Illumina BAM independently using Manta. |
| I3.2 | [02_sv_output_checks.sh](<Illumina_structural_variant_scripts/02_sv_output_checks.sh>) | Run in the listed order | Checked structural call outputs, sample identity and record counts by filter/type. |
| I3.3 | [03_pass_separation.sh](<Illumina_structural_variant_scripts/03_pass_separation.sh>) | Run in the listed order | Extracted and verified the indexed Manta PASS call set. |
| I3.4 | [04_export_manta_results.sh](<Illumina_structural_variant_scripts/04_export_manta_results.sh>) | Run in the listed order | Exported verified Manta callsets and supporting records to the analysis drive. |

Both completed caller datasets are required for the structural cross-platform comparison. No ONT inputs are used during Illumina variant calling.
