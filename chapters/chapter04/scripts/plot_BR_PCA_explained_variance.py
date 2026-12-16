import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ============================================================
# SETTINGS
# ============================================================

input_file = r"C:\protein_data\combined_cell_line_analysis\tests\QC_PCA_BR_level_variance_explained.csv"

output_folder = r"C:\protein_data\combined_cell_line_analysis\tests"
os.makedirs(output_folder, exist_ok=True)

output_plot = os.path.join(
    output_folder,
    "QC_PCA_BR_level_explained_variance.png"
)

# ============================================================
# LOAD VARIANCE EXPLAINED DATA
# ============================================================

variance_df = pd.read_csv(input_file)

print("\nLoaded variance explained file:")
print(variance_df)

# ============================================================
# STANDARDISE COLUMN NAMES IF NEEDED
# ============================================================

# Expected columns from the PCA script:
# Principal_component
# Variance_explained_percent

if "Principal_component" not in variance_df.columns:
    if "PC" in variance_df.columns:
        variance_df = variance_df.rename(columns={"PC": "Principal_component"})
    else:
        raise ValueError(
            "Could not find a principal component column. "
            "Expected 'Principal_component' or 'PC'."
        )

if "Variance_explained_percent" not in variance_df.columns:
    raise ValueError(
        "Could not find 'Variance_explained_percent' column."
    )

# ============================================================
# ADD CUMULATIVE VARIANCE
# ============================================================

variance_df["Cumulative_variance_percent"] = (
    variance_df["Variance_explained_percent"].cumsum()
)

# ============================================================
# PLOT EXPLAINED VARIANCE
# ============================================================

plt.figure(figsize=(8, 5))

plt.bar(
    variance_df["Principal_component"],
    variance_df["Variance_explained_percent"],
    label="Individual variance",
    color="#5D7186",
    edgecolor="#30343B",
    linewidth=0.7
)

plt.plot(
    variance_df["Principal_component"],
    variance_df["Cumulative_variance_percent"],
    marker="o",
    markersize=5,
    markerfacecolor="white",
    markeredgecolor="#30343B",
    linewidth=2,
    label="Cumulative variance",
    color="#30343B"
)

handles, labels = plt.gca().get_legend_handles_labels()

order = [
    labels.index("Individual variance"),
    labels.index("Cumulative variance")
]

plt.legend(
    [handles[i] for i in order],
    [labels[i] for i in order],
    frameon=True,
    fontsize=10
)

plt.xlabel("Principal component", fontsize=14)
plt.ylabel("Variance explained (%)", fontsize=14)

plt.title(
    "Explained Variance of Biological-Replicate-Level PCA",
    fontsize=16,
    pad=15
)

plt.xticks(rotation=45, ha="right", fontsize=10)
plt.yticks(fontsize=10)

plt.grid(
    True,
    linestyle=":",
    color="#B0B0B0",
    alpha=0.6,
    axis="y"
)

plt.tight_layout()

plt.savefig(
    output_plot,
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("\nSaved explained variance plot:")
print(output_plot)
