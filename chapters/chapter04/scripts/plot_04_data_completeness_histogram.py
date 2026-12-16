import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

# ============================================================
# 2. Data loading
# ============================================================

df_median_linear = pd.read_csv(
    "all_cell_lines_median_abundance_matrix.csv",
    index_col=0
)

# ============================================================
# 3. Data cleaning and numeric conversion
# ============================================================

# Remove common formatting artefacts if present
df_median_linear = df_median_linear.replace(",", "", regex=True)

# Convert all abundance values to numeric
df_median_linear = df_median_linear.apply(
    pd.to_numeric,
    errors="coerce"
)

print(df_median_linear.dtypes)
print(df_median_linear.head())

# ============================================================
# 4. Valid signal detection
# ============================================================

# A valid signal is defined as a non-missing abundance value > 0
valid_signal_matrix = df_median_linear.notna() & (df_median_linear > 0)

# Count how many cell lines each protein/protein group is quantified in
valid_counts_per_row = valid_signal_matrix.sum(axis=1)

# Summarise the number of protein/protein groups detected in 1, 2, 3, 4, or 5 cell lines
completeness_summary = valid_counts_per_row.value_counts().sort_index()

print(completeness_summary)

# ============================================================
# 5. Optional: force display of all completeness categories
# ============================================================

# This ensures that missing categories, such as 0 or 5 valid cell lines,
# still appear on the x-axis.
completeness_summary = completeness_summary.reindex(
    range(1, 6),
    fill_value=0
)

print(completeness_summary)

# ============================================================
# 6. Completeness profile barplot
# ============================================================

plt.figure(figsize=(8, 5))

# Prepare plotting dataframe
plot_df = completeness_summary.rename_axis(
    "Cell_lines_detected"
).reset_index(name="Protein_group_count")

# Sequential colours: greater completeness = darker colour
completeness_palette = {
    1: "#A9BED1",
    2: "#8FAAC2",
    3: "#7596B3",
    4: "#5D82A1",
    5: "#456E90"
}

fig, ax = plt.subplots(figsize=(8, 5))

sns.barplot(
    data=plot_df,
    x="Cell_lines_detected",
    y="Protein_group_count",
    hue="Cell_lines_detected",
    palette=completeness_palette,
    legend=False,
    edgecolor="#3F4650",
    linewidth=0.8,
    ax=ax
)
plt.title(
    "Protein-Group Detection Completeness\n"
    "Across the Cell-Line Panel",
    fontsize=16,
    fontweight="bold",
    pad=15
)

plt.xlabel(
    "Number of Cell Lines with Positive Abundance",
    fontsize=14
)

plt.ylabel(
    "Number of Protein-Group Entries",
    fontsize=14
)

plt.xticks(fontsize=12)
plt.yticks(fontsize=12)

plt.grid(
    axis="y",
    linestyle=":",
    alpha=0.6
)

# ============================================================
# 7. Bar value annotation
# ============================================================

max_value = completeness_summary.values.max()

for index, value in enumerate(completeness_summary.values):
    plt.text(
        index,
        value + (max_value * 0.01),
        str(value),
        ha="center",
        fontsize=11,
        fontweight="bold"
    )

plt.savefig(
    r"C:\protein_data\combined_cell_line_analysis\tests\Quality control assessment of proteinprotein groups.png",
    dpi=300,
    bbox_inches="tight"
)

plt.tight_layout()
plt.show()
