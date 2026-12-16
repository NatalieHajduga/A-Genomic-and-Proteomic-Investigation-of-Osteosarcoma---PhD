# Thesis analysis script summary

The working register covers Chapter 3 sequencing, Chapter 4 proteomics and the recovered Chapter 5 integration sources. It distinguishes source workflow representation from proof of exact historical script execution. Detailed Chapter 3 filenames/functions are listed in chapter03_script_register.md.

[See the numbered execution guides](../EXECUTION_ORDER.md) for file order, branches and internal helper calls.

## Chapter 3: sequencing

| Chapter | Group | Package / stage | Brief function |
| --- | --- | --- | --- |
| 3 | ONT | `ONT_basecalling_fastq_scripts` | Basecalling and FASTQ generation. |
| 3 | ONT | `ONT_read_quality_scripts` | Read quality and filtering. |
| 3 | ONT | `ONT_alignment_scripts` | Reference alignment and BAM indexing. |
| 3 | ONT | `ONT_alignment_quality_scripts` | Alignment quality and coverage. |
| 3 | ONT | `ONT_structural_variant_scripts` | Structural variant calling. |
| 3 | ONT | `ONT_structural_annotation_scripts` | Structural variant annotation. |
| 3 | ONT | `ONT_small_variant_scripts` | Tumour-only small variant calling and annotation. |
| 3 | ONT | `ONT_variant_summarisation_prioritisation_scripts` | Cancer variant review catalogues. |
| 3 | ONT | `ONT_comparator_small_variant_quality_annotation_scripts_v6` | hFOB small variant processing and review. |
| 3 | Illumina | `sr_hg38_wgs_pipeline` | FASTQ QC, alignment, duplicate handling, recalibration, Mutect2 calling/filtering and VEP. |
| 3 | Illumina | `sr_hg38_wgs_postprocessing_v4_20260911` | PASS input preparation and supplied Masood SNV / Alex SNV-indel-MNV filtering. |
| 3 | Illumina | `sr_hg38_wgs_configured_analysis_v5_20260911` | Configured analysis, flag branches, UniProt mapping, MAF summaries and oncoplots. |
| 3 | Illumina | `Illumina_structural_variant_scripts` | Manta structural variant workflow. |
| 3 | combined | `ONT_platform_comparison_filtering` | ONT candidate preparation for platform comparison. |
| 3 | combined | `ONT_Illumina_structural_variant_comparison_scripts` | Cross-platform structural variant comparison. |

The Illumina upstream and downstream sources were located in the later two uploads. See chapter03_illumina_workflow.md for their provenance and the distinction between primary flag-retained candidates and historical flag-excluded plots. The exact cross-platform small-allele overlap was later recovered in Chapter 5 prepare_chapter5_overlap.py. The original Clair3 calling command, vector-screen scripts and selected-locus read/depth scripts remain unlocated.

## Chapter 4: proteomics

### Selected scripts

| Chapter | Original script | Brief function | Evidence |
| --- | --- | --- | --- |
| 4 | `summarise_cell_line_protein_inventory_cellline_master.py` | Retained protein groups with positive measurements in all three biological replicates and calculated median, mean, sample SD and CV. | Method match; generic template configured for hFOB. |
| 4 | `summarise_cell_line_protein_inventory_hFOB.py` | Generated the SaOS-2 protein group summary, despite its filename. | Numerical match to the SaOS-2 summary calculations. Its any-positive rule differs from the final all-three criterion, but retained the same rows for the supplied SaOS-2 data. |
| 4 | `abundance_plots_master.py` and `abundance_plots.py` | Produced within cell line abundance distributions, rankings, top-N plots, replicate correlations and abundance-versus-CV plots. | Method/figure match; hFOB template and SaOS-2 adaptation. These initial plots need not all have appeared in the thesis. |
| 4 | `combine_cell_line_protein_inventories.py` | Combined cell line inventories into abundance, CV and detection matrices, with counts and overlap summaries. | Numerical match to saved abundance, CV and detection matrices. |
| 4 | `generate_BR_level_PCA_matrix.py` | Converted separate biological replicate median columns into the combined replicate abundance matrix used for PCA. | Numerical match to the saved replicate matrix. |
| 4 | `plot_03_median_abundance_vs_%CV_scatterplot.py` | Plotted protein group abundance against biological replicate CV, with a 20% reference line. | Method/figure match: Figure 4-5. |
| 4 | `plot_01_log10-transformed_median_abundance_values_across_cell lines.py` | Compared distributions of log10 median abundance using cell line boxplots. | Method/figure match: Figure 4-6. |
| 4 | `plot_02_median_protein_abundance-across_the_cellline_panel.py` | Displayed the pooled distribution of valid cell line median abundance measurements. | Method/figure match: Figure 4-7. |
| 4 | `plot_04_data_completeness_histogram.py` | Counted protein group entries detected in one to five cell lines. | Method/figure match: Figure 4-8. |
| 4 | `Plot_05_QC_PCA_BR_level_protein_abundance.py` | Performed exploratory replicate PCA after coverage filtering, log10 transformation, median imputation and feature standardisation. | Numerical match to saved variance results and the thesis's reported PC1/PC2 percentages; Figure 4-9. |
| 4 | `plot_BR_PCA_explained_variance.py` | Plotted individual and cumulative variance explained by the replicate PCA components. | Method/figure match: Figure 4-10; input variance values were reproduced. |
| 4 | `plot_06_protein_group_count_plot.py` | Displayed shared and cell line-specific protein group accession sets as a Venn diagram. | Method/figure match: Figure 4-11. |
| 4 | `plot_07_rank_abundance_dynamic_range_curve.py` | Ranked entries using log10 of the mean available cell line median abundance. | Method/figure match: Figure 4-12. Historical axis wording describes the calculation imprecisely. |
| 4 | `plot_08_top_30_most_abundant_proteins.py` | Collapsed entries by gene label, selected the 30 highest-ranked entries and plotted a standardised clustered heatmap. | Numerical match for the corrected adaptation's tables, and method/figure match to Figure 4-13. Original has a redundant final save using an undefined variable. |
| 4 | `healthy_vs_cancer_abundance_analysis(2).py` | Calculated exploratory abundance ratios between hFOB and the grouped OS cell line summary, ranked candidates and plotted their abundance patterns. | Method/figure match: Figures 4-14 to 4-16. No inferential test or automatic gene collapse was performed by this script. |

Only scripts supported by the reviewed methods, figures or numerical results are included in the working repository. Exploratory utilities, alternative approaches, unconfirmed versions and newly written adaptations remain outside the repository. The researcher identified the flattening utility as an abandoned preparation approach.


## Chapter 5: genomic and proteomic integration

| Chapter | Order | Script | Brief function |
| --- | --- | --- | --- |
| 5 | 1 | `prepare_chapter5_overlap.py` | Matched ONT/Illumina small variant alleles and linked them to retained protein groups by gene label and accession. |
| 5 | 2 | `prepare_chapter5_sv.py` | Read Chapter 3 structural comparison tables, reconciled counts and recorded protein searches at selected loci. |
| 5 | 3 | `integrate_chapter5_sv_events.py` | Linked structural event assignments to ONT AnnotSV records and retained protein groups, with archived comparison checks. |
| 5 | 4 | `catalogue_chapter5_large_sv.py` | Built large structural event–gene catalogues, representative transcript/coding overlap and protein associations at multiple size thresholds. |
| 5 | 5 | `prepare_unmatched_illumina_sv.py` | Prepared unmatched Illumina interval/junction tables, VCF subsets and an annotation-input archive. |
| 5 | 6 | `screen_unmatched_sv_refseq.py` | Screened unmatched ONT/Illumina calls against RefSeq coding/transcript models and matched associated genes to retained protein groups. |

The three structural comparison scripts are shared with Chapter 3. Required archive payloads and unlocated later source stages are explained in chapter05_script_register.md.
