# Chapter 4: protein group profiling

These scripts summarise protein group abundance in individual cell lines, assess biological replicate variation and combine the cell line summaries for descriptive analysis. They generate abundance distributions, replicate PCA, protein group overlap, ranked abundance plots and exploratory candidate comparisons between the osteosarcoma models and hFOB 1.19.

The inputs are protein group tables containing median normalised abundance for each biological replicate, calculated across its technical injections. Protein identification, refinement, alignment and normalisation are performed in Progenesis before these Python analyses.

## Order of execution

Use the appropriate summary and initial plotting script for each configured cell line. The inventory combiner and biological replicate matrix builder then form separate preparation branches. Most panel plots use the combined inventory matrices; PCA uses the biological replicate matrix, and the variance plot uses the PCA output.

### 1. Within-cell-line summaries and initial plots

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| P1.1a | [summarise_cell_line_protein_inventory_cellline_master.py](<scripts/summarise_cell_line_protein_inventory_cellline_master.py>) | hFOB summary / master route | Summarises the configured hFOB replicate-median input; this master uses the all-three-positive retention rule. |
| P1.1b | [summarise_cell_line_protein_inventory_hFOB.py](<scripts/summarise_cell_line_protein_inventory_hFOB.py>) | SaOS-2 alternative route | Summarises SaOS-2 despite the hFOB filename; its any-positive rule retained the same rows in the supplied SaOS-2 reference data. |
| P1.2a | [abundance_plots_master.py](<scripts/abundance_plots_master.py>) | After the hFOB summary; initial descriptive plots | Plots the hFOB summary produced by the matching inventory script. |
| P1.2b | [abundance_plots.py](<scripts/abundance_plots.py>) | After the SaOS-2 summary; initial descriptive plots | Plots the SaOS-2 summary produced by the matching inventory script. |

### 2. Build the two panel matrices

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| P2a | [combine_cell_line_protein_inventories.py](<scripts/combine_cell_line_protein_inventories.py>) | After the within-line inventories | Combines completed within-cell-line summaries into abundance, CV and presence matrices. |
| P2b | [generate_BR_level_PCA_matrix.py](<scripts/generate_BR_level_PCA_matrix.py>) | After external replicate-median preparation; independent of P2a | Builds the biological replicate abundance matrix directly from wide replicate-median input tables. |

### 3. Panel figures and exploratory candidates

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
| P3.9 | [plot_08_top_30_most_abundant_proteins.py](<scripts/plot_08_top_30_most_abundant_proteins.py>) | After P2a (combined inventory matrices) | Uses the combined abundance matrix for Figure 4-13. |
| P3.10 | [healthy_vs_cancer_abundance_analysis(2).py](<scripts/healthy_vs_cancer_abundance_analysis(2).py>) | After P2a (combined inventory matrices) | Uses the combined abundance matrix for exploratory candidate ratios and plots in Figures 4-14 to 4-16. |

## How to run the resources

Install the Chapter 4 Python requirements from the repository root:

```bash
python -m pip install -r requirements-chapter04.txt
```

Prepare each cell line's replicate-median CSV with its `Accession`, `Description` and replicate abundance columns. Configure the input/output folder and cell-line column names in the appropriate inventory script. The supplied master uses hFOB inputs and the all-three-positive criterion; the hFOB-named adaptation uses SaOS-2 inputs. Select the retention rule required by the analysis when configuring a working copy.

For example, run the hFOB summary and its initial plots from the repository root:

```bash
python chapters/chapter04/scripts/summarise_cell_line_protein_inventory_cellline_master.py
python chapters/chapter04/scripts/abundance_plots_master.py
```

Once the cell line inventories are prepared, run the matrix builders:

```bash
python chapters/chapter04/scripts/combine_cell_line_protein_inventories.py
python chapters/chapter04/scripts/generate_BR_level_PCA_matrix.py
```

Then run the selected panel scripts using the input matrices shown in the execution table. Quote script paths containing spaces, percent signs or parentheses. For example:

```bash
python "chapters/chapter04/scripts/plot_03_median_abundance_vs_%CV_scatterplot.py"
python chapters/chapter04/scripts/Plot_05_QC_PCA_BR_level_protein_abundance.py
python chapters/chapter04/scripts/plot_BR_PCA_explained_variance.py
```

Several plots read files from `C:\protein_data\combined_cell_line_analysis`; configure those paths to the analysis location. The Venn script reads its input relative to the current working directory, so launch it from the directory containing the presence/absence matrix or configure its input path. Supply the PCA variance output before running the variance plot.

Outputs include within-line inventories, abundance/CV/presence matrices, PCA tables and figures. Cross-cell-line abundance patterns and candidate ratios are descriptive because the source Progenesis projects were aligned and normalised independently.
