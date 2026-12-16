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
df_median_log10 = np.log10(
    df_median_linear.where(df_median_linear > 0)
    )

# Apply thesis-formatted cell-line names to figure labels
cell_line_display_names = {
    "HoS": "HOS",
    "MG63": "MG-63",
    "Saos2": "SaOS-2",
    "U2OS": "U2OS",
    "HFOB": "hFOB 1.19"
}

cell_line_order = [
    "HOS",
    "MG-63",
    "SaOS-2",
    "U2OS",
    "hFOB 1.19"
]

cell_line_palette = {
    "HOS": "#A1C9F4",       # pastel blue
    "MG-63": "#FFB482",     # pastel orange
    "SaOS-2": "#8DE5A1",    # pastel green
    "U2OS": "#FF9F9B",      # pastel red
    "hFOB 1.19": "#D0BBFF"  # pastel purple
}

df_median_log10 = df_median_log10.rename(
    columns=cell_line_display_names
)

df_median_log10 = df_median_log10[cell_line_order]

# ============================================================
# PLOT: MEDIAN LOG10 SCALE ALIGNMENT ACROSS CELL LINES
# ============================================================

fig, ax = plt.subplots(figsize=(10, 5))

sns.boxplot(
    data=df_median_log10,
    ax=ax,
    palette=[
        cell_line_palette[cell_line]
        for cell_line in cell_line_order
    ],
    saturation=1,
    flierprops={
        "markersize": 2,
        "markerfacecolor": "black",
        "markeredgecolor": "black"
    }
)

ax.tick_params(axis="x")
for label in ax.get_xticklabels():
    label.set_ha("right")

ax.set_title("log10 median abundance distribution\nacross individual cell lines",
             fontsize=16,
             fontweight="bold"
             )

ax.set_ylabel("Log10 Median Abundance",
             fontsize=14,
             fontweight="bold"
             )

ax.set_xlabel("Cell Lines",
             fontsize=14,
             fontweight="bold"
             )

plt.tight_layout()

output_path = os.path.join(output_folder, "log10 median abundance distribution across individual cell lines.png")
plt.savefig(output_path, dpi=300, bbox_inches="tight")

plt.xticks(fontsize=12)
plt.yticks(fontsize=12)
plt.show()
