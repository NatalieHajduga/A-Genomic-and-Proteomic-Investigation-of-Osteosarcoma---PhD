import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ============================================================
# 2. Data loading
# ============================================================

df_median_linear = pd.read_csv(
    "all_cell_lines_median_abundance_matrix.csv",
    index_col=0
)

# ============================================================
# 3. Select cell-line abundance columns only
# ============================================================

cell_line_columns = ["HoS", "MG63", "Saos2", "U2OS", "HFOB"]

cell_line_columns = [
    col for col in cell_line_columns
    if col in df_median_linear.columns
]

df_median_linear = df_median_linear[cell_line_columns]

print("Cell-line columns retained:")
print(cell_line_columns)

print("Cell-line-only abundance matrix:")
print(df_median_linear.shape)

# ============================================================
# 4. Data cleaning and numeric conversion
# ============================================================

df_median_linear = df_median_linear.replace(",", "", regex=True)

df_median_linear = df_median_linear.apply(
    pd.to_numeric,
    errors="coerce"
)

# ============================================================
# 5. Global abundance calculation
# ============================================================

# Replace zero values with NaN before calculating global abundance
df_median_linear = df_median_linear.replace(0, np.nan)

# Calculate mean abundance across the five cell lines for each protein/protein group
global_medians = df_median_linear.mean(
    axis=1,
    skipna=True
)

# Log10-transform global abundance values
global_medians_log10 = np.log10(global_medians).dropna()

print("Number of protein groups included:")
print(len(global_medians_log10))

# ============================================================
# 5. Global abundance calculation
# ============================================================

# Replace zero values with NaN before calculating global abundance
df_median_linear = df_median_linear.replace(0, np.nan)

# Calculate mean abundance across the five cell lines for each protein/protein group
global_medians = df_median_linear.mean(
    axis=1,
    skipna=True
)

# Log10-transform global abundance values
global_medians_log10 = np.log10(global_medians).dropna()

print("Number of protein groups included:")
print(len(global_medians_log10))

# ============================================================
# 6. Rank-abundance ordering
# ============================================================

sorted_abundances = global_medians_log10.sort_values(
    ascending=False
).values

ranks = np.arange(
    1,
    len(sorted_abundances) + 1
)

# ============================================================
# 7. Rank-abundance dynamic range plot
# ============================================================

plt.figure(figsize=(8, 6))

plt.plot(
    ranks,
    sorted_abundances,
    color="#16a085",
    linewidth=2.5,
    label="Quantified proteome"
)

# ============================================================
# 8. Plot formatting
# ============================================================

plt.title(
    "Rank-Abundance Dynamic Range of Quantified\nProtein Groups",
    fontsize=16,
    fontweight="bold",
    pad=15
)

plt.xlabel(
    "Protein Group Rank Ordered by Abundance",
    fontsize=14,
    fontweight="bold"
)

plt.ylabel(
    "Mean Log10 Median Abundance\nAcross Cell Lines",
    fontsize=14,
    fontweight="bold"
)

plt.xticks(fontsize=12)
plt.yticks(fontsize=12)

plt.grid(
    True,
    linestyle=":",
    alpha=0.5
)

plt.legend(fontsize=11)

plt.tight_layout()

plt.savefig(
    r"C:\protein_data\combined_cell_line_analysis\tests\Rank-Abundance Dynamic Range of Quantified ProteinsProtein Groups.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()
