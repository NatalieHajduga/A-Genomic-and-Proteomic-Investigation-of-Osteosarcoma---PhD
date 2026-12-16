# Chapter 4 execution order

## 0. External preparation

Progenesis identification, refinement, alignment and normalisation were software steps. Biological replicate medians were prepared externally from the technical injections. These inputs must exist before the Python scripts below. No abandoned flattening utility has been reintroduced.

Original filenames are retained. The numbering below describes dependencies, not the historical filenames or an exact execution log. Configure input paths and cell-line labels on a working copy. Scripts for different models are alternatives applied to their corresponding inputs; they are not consecutive transformations of one cell line.

## 1. Within-cell-line summaries and initial plots

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| P1.1a | [summarise_cell_line_protein_inventory_cellline_master.py](<scripts/summarise_cell_line_protein_inventory_cellline_master.py>) | hFOB summary / master route | Summarises the configured hFOB replicate-median input; this master uses the all-three-positive retention rule. |
| P1.1b | [summarise_cell_line_protein_inventory_hFOB.py](<scripts/summarise_cell_line_protein_inventory_hFOB.py>) | SaOS-2 alternative route | Summarises SaOS-2 despite the hFOB filename; its any-positive rule retained the same rows in the supplied SaOS-2 reference data. |
| P1.2a | [abundance_plots_master.py](<scripts/abundance_plots_master.py>) | After the hFOB summary; initial descriptive plots | Plots the hFOB summary produced by the matching inventory script. |
| P1.2b | [abundance_plots.py](<scripts/abundance_plots.py>) | After the SaOS-2 summary; initial descriptive plots | Plots the SaOS-2 summary produced by the matching inventory script. |

Use the appropriate configured inventory input for each cell line before combining the panel. The retained source collection contains a master and a SaOS-2 adaptation; it does not establish the exact original source copy used for every model. Initial within-line plots are not inputs to the combined analysis.

## 2. Build the two panel matrices

These are independent input-preparation branches. The inventory combiner uses completed within-line inventories; the replicate-matrix builder reads the replicate-median tables directly and does not require the combiner's output.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| P2a | [combine_cell_line_protein_inventories.py](<scripts/combine_cell_line_protein_inventories.py>) | After the within-line inventories | Combines completed within-cell-line summaries into abundance, CV and presence matrices. |
| P2b | [generate_BR_level_PCA_matrix.py](<scripts/generate_BR_level_PCA_matrix.py>) | After external replicate-median preparation; independent of P2a | Builds the biological replicate abundance matrix directly from wide replicate-median input tables. |

## 3. Panel figures and exploratory candidates

The following files are listed in thesis figure order after their inputs are ready. They are mostly independent plots, not a chain in which each figure feeds the next. The important exception is the PCA variance plot, which requires the PCA script's variance output.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| P3.1 | [plot_03_median_abundance_vs_%CV_scatterplot.py](<scripts/plot_03_median_abundance_vs_%CV_scatterplot.py>) | After P2a (combined inventory matrices) | Uses the combined abundance and CV matrices for Figure 4-5. |
| P3.2 | [plot_01_log10-transformed_median_abundance_values_across_cell lines.py](<scripts/plot_01_log10-transformed_median_abundance_values_across_cell lines.py>) | After P2a (combined inventory matrices) | Uses the combined abundance matrix for Figure 4-6. |
| P3.3 | [plot_02_median_protein_abundance-across_the_cellline_panel.py](<scripts/plot_02_median_protein_abundance-across_the_cellline_panel.py>) | After P2a (combined inventory matrices) | Uses the combined abundance matrix for Figure 4-7. |
| P3.4 | [plot_04_data_completeness_histogram.py](<scripts/plot_04_data_completeness_histogram.py>) | After P2a (combined inventory matrices) | Uses the combined abundance matrix for Figure 4-8. |
| P3.5 | [Plot_05_QC_PCA_BR_level_protein_abundance.py](<scripts/Plot_05_QC_PCA_BR_level_protein_abundance.py>) | After P2b (biological replicate matrix) | Uses the biological replicate matrix and writes PCA coordinates and variance results for Figure 4-9. |
| P3.6 | [plot_BR_PCA_explained_variance.py](<scripts/plot_BR_PCA_explained_variance.py>) | After P3.5 (PCA variance table) | Reads the variance table written by the PCA script for Figure 4-10. |
| P3.7 | [plot_06_protein_group_count_plot.py](<scripts/plot_06_protein_group_count_plot.py>) | After P2a (combined inventory matrices) | Uses the combined presence/absence matrix for Figure 4-11. |
| P3.8 | [plot_07_rank_abundance_dynamic_range_curve.py](<scripts/plot_07_rank_abundance_dynamic_range_curve.py>) | After P2a (combined inventory matrices) | Uses the combined abundance matrix for Figure 4-12. |
| P3.9 | [plot_08_top_30_most_abundant_proteins.py](<scripts/plot_08_top_30_most_abundant_proteins.py>) | After P2a (combined inventory matrices) | Uses the combined abundance matrix for Figure 4-13; the preserved source has a redundant trailing save referring to an undefined variable. |
| P3.10 | [healthy_vs_cancer_abundance_analysis(2).py](<scripts/healthy_vs_cancer_abundance_analysis(2).py>) | After P2a (combined inventory matrices) | Uses the combined abundance matrix for exploratory candidate ratios and plots in Figures 4-14 to 4-16. |

Read [the Chapter 4 notes](../../docs/chapter04_notes.md) for source limitations and interpretation. The guide changes neither the historical calculations nor the supplied filtering rules. STRING analysis was performed through software; the unused STRING plotting scripts remain excluded.
