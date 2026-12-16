# Chapter 4 workflow notes

[Files listed in execution order](../chapters/chapter04/00_EXECUTION_ORDER.md).

The documented workflow used externally prepared biological replicate median tables for within cell line summaries. The inventory combiner generated cell line abundance, CV and detection matrices. The separate `generate_BR_level_PCA_matrix.py` script built the biological replicate matrix directly from wide replicate-median tables. The replicate PCA script then applied its own coverage filter, log10 transformation, median imputation and feature standardisation.

The figure-specific scripts map to the analyses listed in the register. These are descriptive comparisons of independently processed Progenesis projects. Missing measurements do not establish biological absence, and complete accession strings do not resolve individual members of a protein group.

## Known source details

- The hFOB-named summary script is configured for Saos2 and retains rows with any positive replicate median. The generic master requires all three. These rules are distinct, although they retained the same rows in the supplied SaOS-2 reference data.
- The within cell line plotting scripts use a 30% CV reference. The panel CV plot uses 20%. Neither reference is an exclusion filter. Replicate correlations use untransformed abundance values.
- The inventory combiner's broad filename search can select incompatible files if they are mixed into the input directory. Its fallback when Cell_line is missing has an indentation issue; reviewed inputs contained that column.
- The rank-abundance script calculates log10 of the mean available cell line median abundance. Its historical axis wording suggests mean log10, which is a different operation.
- The top-30 heatmap script writes its main figure and tables before a redundant final save that refers to undefined output_plot. The source was preserved unchanged; that trailing command is not required to generate the primary outputs.
- The top-30 heatmap fills missing values with the row median before row standardisation. The later candidate heatmap retains missing values and displays them in grey. The PCA uses a separate imputation procedure.
- The candidate-ranking script uses numerical abundance ratios, not inferential testing. Historical output filenames containing differential do not establish differential expression.

Selected numerical checks reproduced the supplied SaOS-2 summary calculations, combined abundance/CV/detection matrices, biological replicate matrix and PCA variance results. Plotting was not verified pixel by pixel. The optional venn and adjustText packages were unavailable in the review environment, so full original Venn and labelled PCA rendering was not tested. Package versions pinned in requirements describe the review environment, not proof of the original execution environment.
