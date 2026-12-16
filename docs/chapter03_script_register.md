# Chapter 3 script register in execution order

Read [the execution guide](../EXECUTION_ORDER.md) for branch prerequisites and automatically called helpers. Rows follow that guide. They describe the supplied workflow; reconstructed ONT sources are not a verbatim historical command transcript. Configuration files are listed separately at the end.

## ONT

| Order | Chapter | Script | Role | Brief function |
| --- | --- | --- | --- | --- |
| 1.00 | 3 | `ONT_basecalling_fastq_scripts/00_fastq_paths.sh` | Configure first; sourced by the package wrappers | Defined sample, software and input/output paths for basecalled BAM and FASTQ processing. |
| 1.01 | 3 | `ONT_basecalling_fastq_scripts/01_dorado_basecalling.bat` | Run at this stage after preceding required inputs exist | Basecalled POD5 signals with Dorado HAC on Windows using the recorded model and GPU options. |
| 1.02 | 3 | `ONT_basecalling_fastq_scripts/02_basecalled_bam_qc.sh` | Run at this stage after preceding required inputs exist | Inspected the BAM header, checked integrity and counted records in the unaligned basecalled BAM. |
| 1.03 | 3 | `ONT_basecalling_fastq_scripts/03_bam_to_fastq.sh` | Run at this stage after preceding required inputs exist | Converted primary BAM records to compressed FASTQ while preserving read names. |
| 1.04 | 3 | `ONT_basecalling_fastq_scripts/04_fastq_validation.sh` | Run at this stage after preceding required inputs exist | Checked FASTQ compression, record structure and agreement with BAM primary record counts. |
| 2.00 | 3 | `ONT_read_quality_scripts/00_read_qc_paths.sh` | Configure first; sourced by the package wrappers | Defined sample, software and report locations for read QC. |
| 2.01 | 3 | `ONT_read_quality_scripts/01_nanoplot_unfiltered.sh` | Run at this stage after preceding required inputs exist | Summarised unfiltered read yield, lengths and qualities using NanoPlot. |
| 2.02 | 3 | `ONT_read_quality_scripts/02_chopper_filtering.sh` | Run at this stage after preceding required inputs exist | Retained reads meeting mean quality Q10 and minimum length 1,000 bp. |
| 2.03 | 3 | `ONT_read_quality_scripts/03_nanoplot_filtered.sh` | Run at this stage after preceding required inputs exist | Repeated NanoPlot assessment after read filtering. |
| 2.04 | 3 | `ONT_read_quality_scripts/04_read_qc_summary.sh` | Run at this stage after preceding required inputs exist | Summarised before/after NanoStats and read/base retention; a documented reproduction summary. |
| 3.00 | 3 | `ONT_alignment_scripts/00_alignment_paths.sh` | Configure first; sourced by the package wrappers | Defined reference, filtered reads, aligner, sorting and output paths. |
| 3.01 | 3 | `ONT_alignment_scripts/01_reference_record.sh` | Run at this stage after preceding required inputs exist | Recorded reference identity, checksum and alignment software versions. |
| 3.02 | 3 | `ONT_alignment_scripts/02_minimap2_alignment.sh` | Run at this stage after preceding required inputs exist | Aligned filtered ONT reads using map-ont and coordinate-sorted alignments with SAMtools. |
| 3.03 | 3 | `ONT_alignment_scripts/03_aligned_bam_qc.sh` | Run at this stage after preceding required inputs exist | Checked aligned BAM integrity, sorting declaration, read groups and alignment counts. |
| 3.04 | 3 | `ONT_alignment_scripts/04_bam_indexing.sh` | Run at this stage after preceding required inputs exist | Indexed the BAM and checked regional access and reference-sequence statistics. |
| 4.00 | 3 | `ONT_alignment_quality_scripts/00_coverage_paths.sh` | Configure first; sourced by the package wrappers | Defined coverage tools, mapping-quality comparisons and exclusion flag mask. |
| 4.01 | 3 | `ONT_alignment_quality_scripts/01_alignment_flagstat.sh` | Run at this stage after preceding required inputs exist | Reported alignment classes and primary mapping proportion. |
| 4.02 | 3 | `ONT_alignment_quality_scripts/02_samtools_coverage.sh` | Run at this stage after preceding required inputs exist | Calculated chromosome coverage and mean depth at MAPQ 0 and MAPQ 20. |
| 4.03 | 3 | `ONT_alignment_quality_scripts/03_mosdepth.sh` | Run at this stage after preceding required inputs exist | Calculated windowed MAPQ-20 depth and depth-threshold coverage with mosdepth. |
| 4.04 | 3 | `ONT_alignment_quality_scripts/04_coverage_depth_summaries.sh` | Run at this stage after preceding required inputs exist | Summarised chromosome depth, autosomal weighted depth and depth-threshold percentages. |
| 5S.00 | 3 | `ONT_structural_variant_scripts/00_sv_paths.sh` | Configure first; sourced by the package wrappers | Defined sample, reference and structural-calling paths and shared checks. |
| 5S.01 | 3 | `ONT_structural_variant_scripts/01_sniffles2_calling.sh` | Run at this stage after preceding required inputs exist | Called ONT structural variants with Sniffles2 and retained supporting read identifiers. |
| 5S.02 | 3 | `ONT_structural_variant_scripts/02_sv_output_checks.sh` | Run at this stage after preceding required inputs exist | Checked structural call outputs, sample identity and record counts by filter/type. |
| 5S.03 | 3 | `ONT_structural_variant_scripts/03_pass_gt_separation.sh` | Run at this stage after preceding required inputs exist | Separated PASS and GT-filtered structural variant records while preserving original records. |
| 5S.04 | 3 | `ONT_structural_variant_scripts/sv_record_processing.py` | Called/imported helper; keep beside the wrappers | Implemented structural record summaries, filter separation and preservation checks. |
| 6S.00 | 3 | `ONT_structural_annotation_scripts/00_annotation_paths.sh` | Configure first; sourced by the package wrappers | Defined AnnotSV software, resources, VCF paths and the sample-specific correction plan. |
| 6S.01 | 3 | `ONT_structural_annotation_scripts/01_initial_annotation.sh` | Run at this stage after preceding required inputs exist | Annotated the original PASS structural variant input with AnnotSV. |
| 6S.02 | 3 | `ONT_structural_annotation_scripts/02_prepare_annotation_input.sh` | Run at this stage after preceding required inputs exist | Prepared a separate annotation input using the reviewed symbolic representation corrections. |
| 6S.03 | 3 | `ONT_structural_annotation_scripts/03_corrected_annotation.sh` | Run at this stage after preceding required inputs exist | Repeated AnnotSV annotation on the corrected representation input. |
| 6S.04 | 3 | `ONT_structural_annotation_scripts/04_annotation_checks.sh` | Run at this stage after preceding required inputs exist | Reconciled annotation rows with original VCF identifiers and documented omitted records. |
| 6S.05 | 3 | `ONT_structural_annotation_scripts/05_gc_reference_index_check.sh` | Optional diagnostic; only for the recorded AnnotSV index investigation | Investigated the AnnotSV GC reference index warning without replacing the original index. |
| 6S.06 | 3 | `ONT_structural_annotation_scripts/annotation_records.py` | Called/imported helper; keep beside the wrappers | Applied and audited reviewed annotation-input corrections and original-record reconciliation. |
| 6S.07 | 3 | `ONT_structural_annotation_scripts/run_annotsv.sh` | Called/imported helper; keep beside the wrappers | Applied the shared GRCh38/RefSeq AnnotSV command and retained its log. |
| 5N.00 | 3 | `ONT_small_variant_scripts/00_paths.sh` | Configure first; sourced by the package wrappers | Defined ClairS-TO, reference, sample and annotation paths. |
| 5N.01 | 3 | `ONT_small_variant_scripts/01_clairs_to_calling.sh` | Run at this stage after preceding required inputs exist | Performed tumour-only SNV/indel calling with the ClairS-TO SS model and explicit VERDICT option. |
| 5N.02 | 3 | `ONT_small_variant_scripts/02_small_variant_qc.sh` | Run at this stage after preceding required inputs exist | Assessed small variant files, summarised filters and extracted indexed PASS records. |
| 5N.03 | 3 | `ONT_small_variant_scripts/03_small_variant_normalisation.sh` | Run at this stage after preceding required inputs exist | Normalised PASS alleles against the reference and recorded changed representations. |
| 5N.04 | 3 | `ONT_small_variant_scripts/04_vep_annotation.sh` | Run at this stage after preceding required inputs exist | Annotated SNVs and indels using offline VEP 116, retaining all annotations and a PICK flag. |
| 5N.05 | 3 | `ONT_small_variant_scripts/05_annotation_tables.sh` | Run at this stage after preceding required inputs exist | Reconciled VCF alleles and exported complete and preferred VEP tables. |
| 5N.06 | 3 | `ONT_small_variant_scripts/06_variant_summaries.sh` | Run at this stage after preceding required inputs exist | Summarised consequences and genes and exported the exploratory protein-coding HIGH/MODERATE subset. |
| 5N.07 | 3 | `ONT_small_variant_scripts/07_software_records.sh` | Provenance recording; can be collected alongside processing | Recorded software, VEP cache and calling-model provenance. |
| 7.00 | 3 | `ONT_variant_summarisation_prioritisation_scripts/00_summary_paths.sh` | Configure first; sourced by the package wrappers | Defined variant review inputs, criteria and output locations. |
| 7.01 | 3 | `ONT_variant_summarisation_prioritisation_scripts/01_variant_summary_input_check.sh` | Run at this stage after preceding required inputs exist | Checked sample identity, PASS records and annotation-table consistency before catalogue review. |
| 7.02 | 3 | `ONT_variant_summarisation_prioritisation_scripts/02_summarise_and_prioritise.sh` | Run at this stage after preceding required inputs exist | Launched the variant review helper using the recorded review rules. |
| 7.03 | 3 | `ONT_variant_summarisation_prioritisation_scripts/variant_review.py` | Called/imported helper; keep beside the wrappers | Built small and structural variant review catalogues with annotation, technical flags and gene links. |
| 5C.00 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/00_comparator_paths.sh` | Configure first; sourced by the package wrappers | Defined the separate hFOB germline catalogue stages, plans and software paths. |
| 5C.01 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/02_comparator_small_variant_qc.sh` | Run at this stage after preceding required inputs exist | Checked the existing Clair3 comparator output and extracted PASS records. |
| 5C.02 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/03_comparator_small_variant_normalisation.sh` | Run at this stage after preceding required inputs exist | Normalised comparator alleles while retaining reviewed unresolved-reference evidence separately. |
| 5C.03 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/03b_comparator_allele_catalogue.sh` | Run at this stage after preceding required inputs exist | Created a unique comparator allele catalogue with reviewed duplicate evidence links. |
| 5C.04 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/04_comparator_vep_annotation.sh` | Run at this stage after preceding required inputs exist | Annotated unique comparator alleles with VEP and checked preservation of caller evidence. |
| 5C.05 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/05_comparator_annotation_tables.sh` | Run at this stage after preceding required inputs exist | Exported complete/preferred comparator annotations with source and warning context. |
| 5C.06 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/06_comparator_variant_summaries.sh` | Run at this stage after preceding required inputs exist | Generated comparator consequence and gene summaries and an exploratory coding subset. |
| 5C.07 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/07_comparator_software_records.sh` | Provenance recording; can be collected alongside processing | Recorded comparator software, reference, cache and HAC-model provenance. |
| 5C.08 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/08_comparator_variant_catalogue.sh` | Run at this stage after preceding required inputs exist | Launched the comparator review catalogue with the separate comparator criteria. |
| 5C.09 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_catalogue.py` | Called/imported helper; keep beside the wrappers | Constructed unique normalised alleles while retaining duplicate records and genotype conflict context. |
| 5C.10 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_records.py` | Called/imported helper; keep beside the wrappers | Implemented comparator VCF QC, normalisation, reference review and source-evidence preservation. |
| 5C.11 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_review_rules.py` | Called/imported helper; keep beside the wrappers | Provided the shared rule functions required by the comparator review catalogue. |
| 5C.12 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_summaries.py` | Called/imported helper; keep beside the wrappers | Counted preferred consequences and distinct gene-associated alleles. |
| 5C.13 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_tables.py` | Called/imported helper; keep beside the wrappers | Streamed complete/preferred annotations to compressed tables and verified their records. |
| 5C.14 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_variant_review.py` | Called/imported helper; keep beside the wrappers | Assembled the comparator small/SV review catalogue and source-evidence links. |
| 5C.15 | 3 | `ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_vep.py` | Called/imported helper; keep beside the wrappers | Ran and reconciled comparator VEP annotation with preserved source fields. |

## Illumina

| Order | Chapter | Script | Role | Brief function |
| --- | --- | --- | --- | --- |
| I1.1 | 3 | `sr_hg38_wgs_pipeline/run_batch.sh` | Manual entry point: launch the selected batch | Launched a selected batch configuration with Conda, resource limits and timestamped run logging. |
| I1.2 | 3 | `sr_hg38_wgs_pipeline/.env_paths.sh` | Automatically sourced by run_batch.sh | Set the recorded Conda, cache and temporary-directory locations for the upstream workflow. |
| I1.3 | 3 | `sr_hg38_wgs_pipeline/Snakefile` | Automatically evaluated by Snakemake | Defined FASTQ QC, BWA alignment, merging, duplicate marking, base recalibration, tumour-only Mutect2 calling/filtering, VEP annotation and QC targets. |
| I1.4 | 3 | `sr_hg38_wgs_pipeline/SCRIPTS/functions.py` | Automatically included by Snakefile; contains Snakemake DSL | Provided Snakemake input functions, sample/read-group validation, mode checks and conditional command arguments; included Snakemake syntax. |
| I2.1 | 3 | `sr_hg38_wgs_configured_analysis_v5_20260911/run_configured_analysis.ps1` | Manual entry point: launches configured analysis | Launched the configured R analysis with sample selection, dry-run and resume options. |
| I2.2 | 3 | `sr_hg38_wgs_configured_analysis_v5_20260911/run_configured_analysis.R` | Automatic orchestrator, called by the PowerShell launcher | Orchestrated preparation, both filters, configured branch selection, UniProt mapping, MAF summaries and plots. |
| I2.3 | 3 | `sr_hg38_wgs_configured_analysis_v5_20260911/prepare_inputs_v5.ps1` | Automatic preparation wrapper, called by the R runner | Called the v4 preparation script with PowerShell 7 native argument handling. |
| I2.4 | 3 | `sr_hg38_wgs_postprocessing_v4_20260911/prepare_v4_inputs.ps1` | Automatically called by the v5 preparation wrapper | Queried PASS VCF alleles with Docker/BCFtools and paired them with VEP inputs using an external sample manifest. |
| I2.5 | 3 | `sr_hg38_wgs_postprocessing_v4_20260911/build_variant_table_v4.R` | Automatically called by v4 input preparation | Converted PASS bcftools queries into validated allele, depth and allele-fraction input tables. |
| I2.6 | 3 | `sr_hg38_wgs_postprocessing_v4_20260911/snvfiltering_v5_tumour_only_minimal.R` | Automatically called after input preparation; SNV-only branch | Applied the supplied Masood SNV-only criteria and wrote primary and historical flag-excluded sensitivity tables. |
| I2.7 | 3 | `sr_hg38_wgs_postprocessing_v4_20260911/filtering_tumour_only_snv_indel_v4_production.R` | Automatically called after preparation; broader SNV/indel/MNV branch | Applied the supplied Alex exact-allele SNV/indel/MNV filters and produced auditable candidates, MAFs and sensitivity outputs. |
| I2.8 | 3 | `sr_hg38_wgs_configured_analysis_v5_20260911/render_basic_maf_summary_v5.R` | Automatically called when the required MAF has been generated | Rendered descriptive MAF summary panels. |
| I2.9 | 3 | `sr_hg38_wgs_configured_analysis_v5_20260911/custom_driver_multihit_oncoplot_v5.R` | Automatically called after the corresponding merged MAF has been generated | Plotted distinct events in configured sample/gene cells without collapsing multiple hits. |
| I3.0 | 3 | `Illumina_structural_variant_scripts/00_sv_paths.sh` | Configure first; sourced by the package wrappers | Defined sample, reference and structural-calling paths and shared checks. |
| I3.1 | 3 | `Illumina_structural_variant_scripts/01_manta_calling.sh` | Run in the listed order | Called structural variants from each indexed Illumina BAM independently using Manta. |
| I3.2 | 3 | `Illumina_structural_variant_scripts/02_sv_output_checks.sh` | Run in the listed order | Checked structural call outputs, sample identity and record counts by filter/type. |
| I3.3 | 3 | `Illumina_structural_variant_scripts/03_pass_separation.sh` | Run in the listed order | Extracted and verified the indexed Manta PASS call set. |
| I3.4 | 3 | `Illumina_structural_variant_scripts/04_export_manta_results.sh` | Run in the listed order | Exported verified Manta callsets and supporting records to the analysis drive. |

## Combined ONT–Illumina

| Order | Chapter | Script | Role | Brief function |
| --- | --- | --- | --- | --- |
| C1.1 | 3 | `ONT_platform_comparison_filtering/01_filter_ont_candidates.sh` | Manual entry point | Launched shared-criteria selection of ONT candidates for platform comparison. |
| C1.2 | 3 | `ONT_platform_comparison_filtering/filter_ont_candidates.py` | Called automatically by the shell wrapper | Applied matched functional/support/frequency criteria and retained both 55-gene branches. |
| C2.1 | 3 | `ONT_Illumina_structural_variant_comparison_scripts/01_compare_simple_sv.py` | Manual comparison entry point | Matched ONT and Illumina DEL/DUP/INS calls one-to-one using position, size and overlap rules. |
| C2.2 | 3 | `ONT_Illumina_structural_variant_comparison_scripts/02_compare_bnd_sv_v2.py` | Manual comparison entry point | Reconciled reciprocal Manta breakends using CIPOS and compared junctions across platforms. |
| C2.3 | 3 | `ONT_Illumina_structural_variant_comparison_scripts/03_screen_inversion_junctions.py` | Manual comparison entry point; imports helper code from both preceding files | Screened ONT inversions for nearby Illumina LL/RR junction support. |

## Required configuration files

These are rule definitions and reviewed processing instructions used by the code, rather than genomic result exports. They must remain beside the scripts that read them. The correction and duplicate plans contain the identifiers/allele representations to which their instructions apply.

| Group | File | Role |
| --- | --- | --- |
| ONT | `ONT_structural_annotation_scripts/HOS_P5_AnnotSV_corrections.tsv` | Reviewed sample-specific annotation representation corrections |
| ONT | `ONT_structural_annotation_scripts/MG63_P5_AnnotSV_corrections.tsv` | Reviewed sample-specific annotation representation corrections |
| ONT | `ONT_structural_annotation_scripts/Saos2_P17_AnnotSV_corrections.tsv` | Reviewed sample-specific annotation representation corrections |
| ONT | `ONT_structural_annotation_scripts/U2OS_P9_AnnotSV_corrections.tsv` | Reviewed sample-specific annotation representation corrections |
| ONT | `ONT_structural_annotation_scripts/hFOB1.19_P3_AnnotSV_corrections.tsv` | Reviewed sample-specific annotation representation corrections |
| ONT | `ONT_variant_summarisation_prioritisation_scripts/review_criteria.json` | Machine-readable processing or review criteria |
| ONT | `ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_review_criteria.json` | Machine-readable processing or review criteria |
| ONT | `ONT_comparator_small_variant_quality_annotation_scripts_v6/hFOB1.19_P3_comparator_duplicate_plan.tsv` | Reviewed comparator reference/duplicate handling instructions |
| ONT | `ONT_comparator_small_variant_quality_annotation_scripts_v6/hFOB1.19_P3_comparator_reference_plan.tsv` | Reviewed comparator reference/duplicate handling instructions |
| Illumina | `Illumina_structural_variant_scripts/environment.yml` | Manta environment definition |
| combined | `ONT_platform_comparison_filtering/comparison_policy.json` | Machine-readable processing or review criteria |
| combined | `ONT_platform_comparison_filtering/historical_55_genes.tsv` | Recorded historical gene-list selection rule |

### Additional Illumina configurations

| Configuration | Purpose |
| --- | --- |
| `sr_hg38_wgs_pipeline/config.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/ENVS/bwa.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/ENVS/gatk4.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/ENVS/qc.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/ENVS/samtools.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/ENVS/vep.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/ENVS/workflow.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/configs/config.Saos2_p26.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/configs/config.U2os_p16_Mg63_p11_S_1145.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/configs/config.H1975_Hfob_p2_HoS_p9.yaml` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/sample_sheets/master.Saos2_p26.tsv` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/sample_sheets/mutect.Saos2_p26.tsv` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/sample_sheets/master.U2os_p16_Mg63_p11_S_1145.tsv` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/sample_sheets/mutect.U2os_p16_Mg63_p11_S_1145.tsv` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/sample_sheets/master.H1975_Hfob_p2_HoS_p9.tsv` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_pipeline/sample_sheets/mutect.H1975_Hfob_p2_HoS_p9.tsv` | Recorded software, resource, batch or sample input configuration; no sequence measurements. |
| `sr_hg38_wgs_configured_analysis_v5_20260911/config.analysis.yaml` | Recorded downstream paths, sample groups, gene panels, flag branches and plotting settings. |
