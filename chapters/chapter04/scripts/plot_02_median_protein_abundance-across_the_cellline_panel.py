import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

# ============================================================
# USER SETTINGS
# ============================================================

folder = r"C:\protein_data\combined_cell_line_analysis"

output_folder = os.path.join(folder, "tests")
os.makedirs(output_folder, exist_ok=True)

sns.set_theme(style="whitegrid", context="paper")


# ============================================================
# LOAD DATA
# ============================================================

df_median_linear = pd.read_csv(
    os.path.join(folder, "all_cell_lines_median_abundance_matrix.csv"),
    index_col=0
)

# Remove non-cell-line metadata columns
metadata_cols = [
    "Protein_label",
    "Protein_name",
    "Gene_name",
    "Description",
]

df_median_linear = df_median_linear.drop(
    columns=[col for col in metadata_cols if col in df_median_linear.columns]
)

# Convert all abundance values to numeric
# Non-numeric values are converted to NaN
df_median_linear = df_median_linear.apply(
    lambda col: pd.to_numeric(
        col.astype(str).str.replace(",", "", regex=False).str.strip(),
        errors="coerce"
    )
)

# Create Log10 version
# Replace zeros and negative values with NaN because log10 is undefined for them
df_median_log10 = np.log10(df_median_linear.where(df_median_linear > 0))


# ============================================================
# PLOT: GLOBAL PROTEOME DYNAMIC RANGE
# ============================================================

all_values = df_median_log10.to_numpy().ravel()
all_values = all_values[~np.isnan(all_values)]

fig, ax = plt.subplots(figsize=(8, 5))

sns.histplot(
    all_values,
    kde=True,
    ax=ax,
    color="#8396AA",
    edgecolor="white",
    linewidth=0.5,
    alpha=0.9,
    stat="percent",
    bins=50,
    line_kws={
        "color": "#4D4D4D",
        "linewidth": 1.5
    }
)

# Recolour the KDE curve separately
if ax.lines:
    ax.lines[-1].set_color("#30343B")
    ax.lines[-1].set_linewidth(2)

ax.set_title("Distribution of Median Protein Abundance\n Across the Cell-Line Panel",
             fontsize=16,
             fontweight="bold"
             )

ax.set_xlabel("Log10 Median Abundance",
             fontsize=14,
             fontweight="bold"
             )
ax.set_ylabel("Percentage of Valid Cell-Line-Level\n Measurements (%)",
             fontsize=14,
             fontweight="bold"
             )

plt.tight_layout()

output_path = os.path.join(output_folder, "Distribution of median protein abundance across the cell-line panel.png")
plt.savefig(output_path, dpi=300, bbox_inches="tight")

plt.show()
