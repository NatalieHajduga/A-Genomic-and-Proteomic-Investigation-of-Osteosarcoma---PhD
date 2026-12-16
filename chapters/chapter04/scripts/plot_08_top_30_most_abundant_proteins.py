# ============================================================
# 1. Load packages and set file paths
# ============================================================

import os
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt

input_file = r"C:\protein_data\combined_cell_line_analysis\all_cell_lines_median_abundance_matrix.csv"
output_folder = r"C:\protein_data\combined_cell_line_analysis"

heatmap_file = os.path.join(output_folder, "top30_collapsed_by_gene_heatmap.png")
top30_file = os.path.join(output_folder, "top30_collapsed_by_gene.csv")
collapsed_file = os.path.join(output_folder, "collapsed_by_gene_abundance_matrix.csv")


# ============================================================
# 2. Load data
# ============================================================

df = pd.read_csv(input_file)

abundance_cols = ["HFOB", "HoS", "Saos2", "MG63", "U2OS"]


# ============================================================
# 3. Collapse repeated grouped accessions by gene name
# ============================================================

collapsed = (
    df.groupby("Gene_name", as_index=False)
      .agg({
          "Protein_name": "first",
          "Accession": lambda x: ";".join(
              sorted(set(";".join(x.dropna().astype(str)).split(";")))
          ),
          **{col: "max" for col in abundance_cols}
      })
)


# ============================================================
# 4. Select the top 30 most abundant proteins
# ============================================================

collapsed["Mean_abundance"] = collapsed[abundance_cols].mean(axis=1, skipna=True)

top30 = (
    collapsed
    .sort_values("Mean_abundance", ascending=False)
    .head(30)
    .copy()
)


# ============================================================
# 5. Prepare heatmap matrix
# ============================================================

top30["Label"] = (
    top30["Protein_name"].astype(str)
    + " ("
    + top30["Gene_name"].astype(str)
    + ")"
)

mat = top30.set_index("Label")[abundance_cols]

# Fill missing values using each protein's row median
mat = mat.apply(lambda row: row.fillna(row.median()), axis=1)


# ============================================================
# 6. Row Z-score normalization
# ============================================================

mat_z = mat.sub(mat.mean(axis=1), axis=0)
mat_z = mat_z.div(mat.std(axis=1), axis=0)

mat_z = mat_z.replace([np.inf, -np.inf], 0).fillna(0)


# ============================================================
# 7. Plot clustered heatmap
# ============================================================

# Correct names for figure display only
cell_line_display_names = {
    "HFOB": "hFOB 1.19",
    "HoS": "HOS",
    "Saos2": "SaOS-2",
    "MG63": "MG-63",
    "U2OS": "U2OS"
}

mat_z_plot = mat_z.rename(
    columns=cell_line_display_names
)

# Correct formatting in displayed protein labels only
mat_z_plot.index = (
    mat_z_plot.index
    .astype(str)
    .str.replace("_ ", ", ", regex=False)
)

sns.set_context("notebook")
sns.set_style("white")

g = sns.clustermap(
    mat_z_plot,
    cmap="RdYlBu_r",
    center=0,
    vmin=-2,
    vmax=2,
    row_cluster=True,
    col_cluster=True,
    linewidths=0.5,
    linecolor="white",
    figsize=(8, 11.5),
    cbar_kws={
        "label": "Relative abundance\n(row z-score)"
    }
)

# Format cell-line labels
plt.setp(
    g.ax_heatmap.get_xticklabels(),
    rotation=45,
    ha="right",
    rotation_mode="anchor",
    fontsize=10
)

# Keep protein-group labels horizontal
plt.setp(
    g.ax_heatmap.get_yticklabels(),
    rotation=0,
    fontsize=9
)

g.cax.set_ylabel(
    "Relative Abundance\n(Row Z-Score)",
    fontsize=12,
    fontweight="bold"
)

# Add the title at figure level
g.fig.suptitle(
    "Relative Abundance of the Top 30 Gene-Collapsed\nProtein-Group Entries",
    fontsize=16,
    fontweight="bold",
    y=0.99
)

# Move the heatmap and dendrogram down so they do not overlap the title
g.fig.subplots_adjust(top=0.94, bottom=0.08)

g.ax_heatmap.set_xlabel(
    "Cancer Cell Lines",
    fontsize=14,
    fontweight="bold",
    labelpad=15
)

g.ax_heatmap.set_ylabel(
    "Gene-Collapsed Protein-Group Entry",
    fontsize=14,
    fontweight="bold",
    labelpad=15
)

# Provide additional space below the heatmap
g.fig.subplots_adjust(
    bottom=0.12,
    top=0.94
)



# ============================================================
# 8. Save outputs
# ============================================================

g.fig.savefig(heatmap_file, dpi=300, bbox_inches="tight")
plt.show()

top30.to_csv(top30_file, index=False)
collapsed.to_csv(collapsed_file, index=False)

print("Saved files:")
print(heatmap_file)
print(top30_file)
print(collapsed_file)

g.savefig(
    output_plot,
    dpi=300,
    bbox_inches="tight",
    pad_inches=0.2
)
