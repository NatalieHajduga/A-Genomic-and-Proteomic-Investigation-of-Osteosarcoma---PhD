# ONT execution order

Configure sample identifiers, paths, software and required plan files before starting. Follow the numbered stages below; original source names remain unchanged. Numbers describe dependency order for reproduction, not a recovered timestamped command history. A **sourced configuration** or **called/imported helper** is read by another script and is not an additional manual step.

Stages 1–4 are shared. After alignment, structural variant analysis (5S–6S) and cancer small variant analysis (5N) form separate branches. The final cancer review (7) needs both annotated branches. The comparator route (5C) replaces cancer small variant calling for hFOB; its final review also reads the structural results. Coverage/QC outputs do not replace caller inputs.

## 1. Basecalling and FASTQ generation

Windows Dorado basecalling is followed by BAM QC, FASTQ conversion and validation.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| 1.00 | [00_fastq_paths.sh](<ONT_basecalling_fastq_scripts/00_fastq_paths.sh>) | Configure first; sourced by the package wrappers | Defined sample, software and input/output paths for basecalled BAM and FASTQ processing. |
| 1.01 | [01_dorado_basecalling.bat](<ONT_basecalling_fastq_scripts/01_dorado_basecalling.bat>) | Run at this stage after preceding required inputs exist | Basecalled POD5 signals with Dorado HAC on Windows using the recorded model and GPU options. |
| 1.02 | [02_basecalled_bam_qc.sh](<ONT_basecalling_fastq_scripts/02_basecalled_bam_qc.sh>) | Run at this stage after preceding required inputs exist | Inspected the BAM header, checked integrity and counted records in the unaligned basecalled BAM. |
| 1.03 | [03_bam_to_fastq.sh](<ONT_basecalling_fastq_scripts/03_bam_to_fastq.sh>) | Run at this stage after preceding required inputs exist | Converted primary BAM records to compressed FASTQ while preserving read names. |
| 1.04 | [04_fastq_validation.sh](<ONT_basecalling_fastq_scripts/04_fastq_validation.sh>) | Run at this stage after preceding required inputs exist | Checked FASTQ compression, record structure and agreement with BAM primary record counts. |

## 2. Read quality and filtering

Starts from the FASTQ output of stage 1.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| 2.00 | [00_read_qc_paths.sh](<ONT_read_quality_scripts/00_read_qc_paths.sh>) | Configure first; sourced by the package wrappers | Defined sample, software and report locations for read QC. |
| 2.01 | [01_nanoplot_unfiltered.sh](<ONT_read_quality_scripts/01_nanoplot_unfiltered.sh>) | Run at this stage after preceding required inputs exist | Summarised unfiltered read yield, lengths and qualities using NanoPlot. |
| 2.02 | [02_chopper_filtering.sh](<ONT_read_quality_scripts/02_chopper_filtering.sh>) | Run at this stage after preceding required inputs exist | Retained reads meeting mean quality Q10 and minimum length 1,000 bp. |
| 2.03 | [03_nanoplot_filtered.sh](<ONT_read_quality_scripts/03_nanoplot_filtered.sh>) | Run at this stage after preceding required inputs exist | Repeated NanoPlot assessment after read filtering. |
| 2.04 | [04_read_qc_summary.sh](<ONT_read_quality_scripts/04_read_qc_summary.sh>) | Run at this stage after preceding required inputs exist | Summarised before/after NanoStats and read/base retention; a documented reproduction summary. |

## 3. Reference alignment and BAM indexing

Starts from filtered ONT reads. Complete BAM indexing before regional downstream analysis.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| 3.00 | [00_alignment_paths.sh](<ONT_alignment_scripts/00_alignment_paths.sh>) | Configure first; sourced by the package wrappers | Defined reference, filtered reads, aligner, sorting and output paths. |
| 3.01 | [01_reference_record.sh](<ONT_alignment_scripts/01_reference_record.sh>) | Run at this stage after preceding required inputs exist | Recorded reference identity, checksum and alignment software versions. |
| 3.02 | [02_minimap2_alignment.sh](<ONT_alignment_scripts/02_minimap2_alignment.sh>) | Run at this stage after preceding required inputs exist | Aligned filtered ONT reads using map-ont and coordinate-sorted alignments with SAMtools. |
| 3.03 | [03_aligned_bam_qc.sh](<ONT_alignment_scripts/03_aligned_bam_qc.sh>) | Run at this stage after preceding required inputs exist | Checked aligned BAM integrity, sorting declaration, read groups and alignment counts. |
| 3.04 | [04_bam_indexing.sh](<ONT_alignment_scripts/04_bam_indexing.sh>) | Run at this stage after preceding required inputs exist | Indexed the BAM and checked regional access and reference-sequence statistics. |

## 4. Alignment quality and coverage

Uses the aligned, indexed BAM from stage 3. These assessment scripts do not generate a different alignment for the caller branches.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| 4.00 | [00_coverage_paths.sh](<ONT_alignment_quality_scripts/00_coverage_paths.sh>) | Configure first; sourced by the package wrappers | Defined coverage tools, mapping-quality comparisons and exclusion flag mask. |
| 4.01 | [01_alignment_flagstat.sh](<ONT_alignment_quality_scripts/01_alignment_flagstat.sh>) | Run at this stage after preceding required inputs exist | Reported alignment classes and primary mapping proportion. |
| 4.02 | [02_samtools_coverage.sh](<ONT_alignment_quality_scripts/02_samtools_coverage.sh>) | Run at this stage after preceding required inputs exist | Calculated chromosome coverage and mean depth at MAPQ 0 and MAPQ 20. |
| 4.03 | [03_mosdepth.sh](<ONT_alignment_quality_scripts/03_mosdepth.sh>) | Run at this stage after preceding required inputs exist | Calculated windowed MAPQ-20 depth and depth-threshold coverage with mosdepth. |
| 4.04 | [04_coverage_depth_summaries.sh](<ONT_alignment_quality_scripts/04_coverage_depth_summaries.sh>) | Run at this stage after preceding required inputs exist | Summarised chromosome depth, autosomal weighted depth and depth-threshold percentages. |

## 5S. Structural variant calling

Uses the aligned, indexed BAM. PASS structural calls feed stage 6S and the platform comparison.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| 5S.00 | [00_sv_paths.sh](<ONT_structural_variant_scripts/00_sv_paths.sh>) | Configure first; sourced by the package wrappers | Defined sample, reference and structural-calling paths and shared checks. |
| 5S.01 | [01_sniffles2_calling.sh](<ONT_structural_variant_scripts/01_sniffles2_calling.sh>) | Run at this stage after preceding required inputs exist | Called ONT structural variants with Sniffles2 and retained supporting read identifiers. |
| 5S.02 | [02_sv_output_checks.sh](<ONT_structural_variant_scripts/02_sv_output_checks.sh>) | Run at this stage after preceding required inputs exist | Checked structural call outputs, sample identity and record counts by filter/type. |
| 5S.03 | [03_pass_gt_separation.sh](<ONT_structural_variant_scripts/03_pass_gt_separation.sh>) | Run at this stage after preceding required inputs exist | Separated PASS and GT-filtered structural variant records while preserving original records. |
| 5S.04 | [sv_record_processing.py](<ONT_structural_variant_scripts/sv_record_processing.py>) | Called/imported helper; keep beside the wrappers | Implemented structural record summaries, filter separation and preservation checks. |

## 6S. Structural annotation

Uses PASS structural calls. Representation corrections apply to a separate annotation input; retain the original calls.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| 6S.00 | [00_annotation_paths.sh](<ONT_structural_annotation_scripts/00_annotation_paths.sh>) | Configure first; sourced by the package wrappers | Defined AnnotSV software, resources, VCF paths and the sample-specific correction plan. |
| 6S.01 | [01_initial_annotation.sh](<ONT_structural_annotation_scripts/01_initial_annotation.sh>) | Run at this stage after preceding required inputs exist | Annotated the original PASS structural variant input with AnnotSV. |
| 6S.02 | [02_prepare_annotation_input.sh](<ONT_structural_annotation_scripts/02_prepare_annotation_input.sh>) | Run at this stage after preceding required inputs exist | Prepared a separate annotation input using the reviewed symbolic representation corrections. |
| 6S.03 | [03_corrected_annotation.sh](<ONT_structural_annotation_scripts/03_corrected_annotation.sh>) | Run at this stage after preceding required inputs exist | Repeated AnnotSV annotation on the corrected representation input. |
| 6S.04 | [04_annotation_checks.sh](<ONT_structural_annotation_scripts/04_annotation_checks.sh>) | Run at this stage after preceding required inputs exist | Reconciled annotation rows with original VCF identifiers and documented omitted records. |
| 6S.05 | [05_gc_reference_index_check.sh](<ONT_structural_annotation_scripts/05_gc_reference_index_check.sh>) | Optional diagnostic; only for the recorded AnnotSV index investigation | Investigated the AnnotSV GC reference index warning without replacing the original index. |
| 6S.06 | [annotation_records.py](<ONT_structural_annotation_scripts/annotation_records.py>) | Called/imported helper; keep beside the wrappers | Applied and audited reviewed annotation-input corrections and original-record reconciliation. |
| 6S.07 | [run_annotsv.sh](<ONT_structural_annotation_scripts/run_annotsv.sh>) | Called/imported helper; keep beside the wrappers | Applied the shared GRCh38/RefSeq AnnotSV command and retained its log. |

## 5N. Cancer small variant calling and annotation

Uses the aligned, indexed BAM in the cancer models. This branch can be processed independently of 5S–6S. Configure the recorded sample-specific VERDICT setting.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| 5N.00 | [00_paths.sh](<ONT_small_variant_scripts/00_paths.sh>) | Configure first; sourced by the package wrappers | Defined ClairS-TO, reference, sample and annotation paths. |
| 5N.01 | [01_clairs_to_calling.sh](<ONT_small_variant_scripts/01_clairs_to_calling.sh>) | Run at this stage after preceding required inputs exist | Performed tumour-only SNV/indel calling with the ClairS-TO SS model and explicit VERDICT option. |
| 5N.02 | [02_small_variant_qc.sh](<ONT_small_variant_scripts/02_small_variant_qc.sh>) | Run at this stage after preceding required inputs exist | Assessed small variant files, summarised filters and extracted indexed PASS records. |
| 5N.03 | [03_small_variant_normalisation.sh](<ONT_small_variant_scripts/03_small_variant_normalisation.sh>) | Run at this stage after preceding required inputs exist | Normalised PASS alleles against the reference and recorded changed representations. |
| 5N.04 | [04_vep_annotation.sh](<ONT_small_variant_scripts/04_vep_annotation.sh>) | Run at this stage after preceding required inputs exist | Annotated SNVs and indels using offline VEP 116, retaining all annotations and a PICK flag. |
| 5N.05 | [05_annotation_tables.sh](<ONT_small_variant_scripts/05_annotation_tables.sh>) | Run at this stage after preceding required inputs exist | Reconciled VCF alleles and exported complete and preferred VEP tables. |
| 5N.06 | [06_variant_summaries.sh](<ONT_small_variant_scripts/06_variant_summaries.sh>) | Run at this stage after preceding required inputs exist | Summarised consequences and genes and exported the exploratory protein-coding HIGH/MODERATE subset. |
| 5N.07 | [07_software_records.sh](<ONT_small_variant_scripts/07_software_records.sh>) | Provenance recording; can be collected alongside processing | Recorded software, VEP cache and calling-model provenance. |

## 7. Cancer variant review

Requires completed small variant annotation (5N) and structural calls/annotation (5S–6S).

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| 7.00 | [00_summary_paths.sh](<ONT_variant_summarisation_prioritisation_scripts/00_summary_paths.sh>) | Configure first; sourced by the package wrappers | Defined variant review inputs, criteria and output locations. |
| 7.01 | [01_variant_summary_input_check.sh](<ONT_variant_summarisation_prioritisation_scripts/01_variant_summary_input_check.sh>) | Run at this stage after preceding required inputs exist | Checked sample identity, PASS records and annotation-table consistency before catalogue review. |
| 7.02 | [02_summarise_and_prioritise.sh](<ONT_variant_summarisation_prioritisation_scripts/02_summarise_and_prioritise.sh>) | Run at this stage after preceding required inputs exist | Launched the variant review helper using the recorded review rules. |
| 7.03 | [variant_review.py](<ONT_variant_summarisation_prioritisation_scripts/variant_review.py>) | Called/imported helper; keep beside the wrappers | Built small and structural variant review catalogues with annotation, technical flags and gene links. |

## 5C. hFOB comparator small variants and review

Separate comparator route: starts from completed Clair3 calls. The original Clair3 calling wrapper is not in this repository. Steps 02–06 prepare small variant evidence; step 08 also requires completed comparator structural calls/AnnotSV results. This route does not run after the cancer review on the same sample.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| 5C.00 | [00_comparator_paths.sh](<ONT_comparator_small_variant_quality_annotation_scripts_v6/00_comparator_paths.sh>) | Configure first; sourced by the package wrappers | Defined the separate hFOB germline catalogue stages, plans and software paths. |
| 5C.01 | [02_comparator_small_variant_qc.sh](<ONT_comparator_small_variant_quality_annotation_scripts_v6/02_comparator_small_variant_qc.sh>) | Run at this stage after preceding required inputs exist | Checked the existing Clair3 comparator output and extracted PASS records. |
| 5C.02 | [03_comparator_small_variant_normalisation.sh](<ONT_comparator_small_variant_quality_annotation_scripts_v6/03_comparator_small_variant_normalisation.sh>) | Run at this stage after preceding required inputs exist | Normalised comparator alleles while retaining reviewed unresolved-reference evidence separately. |
| 5C.03 | [03b_comparator_allele_catalogue.sh](<ONT_comparator_small_variant_quality_annotation_scripts_v6/03b_comparator_allele_catalogue.sh>) | Run at this stage after preceding required inputs exist | Created a unique comparator allele catalogue with reviewed duplicate evidence links. |
| 5C.04 | [04_comparator_vep_annotation.sh](<ONT_comparator_small_variant_quality_annotation_scripts_v6/04_comparator_vep_annotation.sh>) | Run at this stage after preceding required inputs exist | Annotated unique comparator alleles with VEP and checked preservation of caller evidence. |
| 5C.05 | [05_comparator_annotation_tables.sh](<ONT_comparator_small_variant_quality_annotation_scripts_v6/05_comparator_annotation_tables.sh>) | Run at this stage after preceding required inputs exist | Exported complete/preferred comparator annotations with source and warning context. |
| 5C.06 | [06_comparator_variant_summaries.sh](<ONT_comparator_small_variant_quality_annotation_scripts_v6/06_comparator_variant_summaries.sh>) | Run at this stage after preceding required inputs exist | Generated comparator consequence and gene summaries and an exploratory coding subset. |
| 5C.07 | [07_comparator_software_records.sh](<ONT_comparator_small_variant_quality_annotation_scripts_v6/07_comparator_software_records.sh>) | Provenance recording; can be collected alongside processing | Recorded comparator software, reference, cache and HAC-model provenance. |
| 5C.08 | [08_comparator_variant_catalogue.sh](<ONT_comparator_small_variant_quality_annotation_scripts_v6/08_comparator_variant_catalogue.sh>) | Run at this stage after preceding required inputs exist | Launched the comparator review catalogue with the separate comparator criteria. |
| 5C.09 | [comparator_catalogue.py](<ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_catalogue.py>) | Called/imported helper; keep beside the wrappers | Constructed unique normalised alleles while retaining duplicate records and genotype conflict context. |
| 5C.10 | [comparator_records.py](<ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_records.py>) | Called/imported helper; keep beside the wrappers | Implemented comparator VCF QC, normalisation, reference review and source-evidence preservation. |
| 5C.11 | [comparator_review_rules.py](<ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_review_rules.py>) | Called/imported helper; keep beside the wrappers | Provided the shared rule functions required by the comparator review catalogue. |
| 5C.12 | [comparator_summaries.py](<ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_summaries.py>) | Called/imported helper; keep beside the wrappers | Counted preferred consequences and distinct gene-associated alleles. |
| 5C.13 | [comparator_tables.py](<ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_tables.py>) | Called/imported helper; keep beside the wrappers | Streamed complete/preferred annotations to compressed tables and verified their records. |
| 5C.14 | [comparator_variant_review.py](<ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_variant_review.py>) | Called/imported helper; keep beside the wrappers | Assembled the comparator small/SV review catalogue and source-evidence links. |
| 5C.15 | [comparator_vep.py](<ONT_comparator_small_variant_quality_annotation_scripts_v6/comparator_vep.py>) | Called/imported helper; keep beside the wrappers | Ran and reconciled comparator VEP annotation with preserved source fields. |

Required correction plans, rule JSON files and comparator plans stay in their original package folders. For software/path requirements and source limitations, read [the Chapter 3 workflow](../../../docs/chapter03_workflow.md) and [script register](../../../docs/chapter03_script_register.md).
