import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from adjustText import adjust_text

# ============================================================
# SETTINGS
# ============================================================

input_file = r"C:\protein_data\combined_cell_line_analysis\all_cell_lines_BR_abundance_matrix.csv"

output_folder = r"C:\protein_data\combined_cell_line_analysis\tests"
os.makedirs(output_folder, exist_ok=True)

output_plot = os.path.join(
    output_folder,
    "QC_PCA_BR_level_protein_abundance.png"
)

expected_cell_lines = ["HoS", "MG63", "Saos2", "U2OS", "HFOB"]

# ============================================================
# 1. LOAD BR-LEVEL ABUNDANCE MATRIX
# ============================================================

df = pd.read_csv(input_file)

print("\nLoaded BR abundance matrix:")
print(df.shape)
print(df.head())

# ============================================================
# 2. REMOVE ANNOTATION COLUMNS
# ============================================================

annotation_columns = [
    "Accession",
    "Description",
    "Protein_name",
    "Gene_name",
    "Protein_label"
]

sample_columns = [
    col for col in df.columns
    if col not in annotation_columns
]

print("\nDetected sample columns:")
print(sample_columns)

print(f"\nNumber of BR sample columns: {len(sample_columns)}")

# Check that BR columns were actually found
if len(sample_columns) == 0:
    raise ValueError(
        "No BR sample columns detected. Check the input matrix."
    )

# Optional: check BR columns per cell line
print("\nBR columns per cell line:")
for cell_line in expected_cell_lines:
    matching_cols = [
        col for col in sample_columns
        if col.startswith(cell_line + "_")
    ]
    print(f"{cell_line}: {len(matching_cols)} -> {matching_cols}")

# ============================================================
# 3. NUMERIC CLEANING
# ============================================================

abundance_df = df[sample_columns].copy()

abundance_df = abundance_df.replace(",", "", regex=True)

abundance_df = abundance_df.apply(
    pd.to_numeric,
    errors="coerce"
)

# Use accession as protein index if available
if "Accession" in df.columns:
    abundance_df.index = df["Accession"].astype(str)

print("\nNumeric abundance matrix:")
print(abundance_df.shape)

print("\nMissing values per sample:")
print(abundance_df.isna().sum())

# ============================================================
# 4. VALID-SIGNAL FILTERING
# ============================================================

valid_signal_matrix = abundance_df.notna() & (abundance_df > 0)

valid_counts_per_protein = valid_signal_matrix.sum(axis=1)

# For BR-level PCA, a percentage-based threshold is usually better.
# Example: retain proteins quantified in at least 50% of BR samples.
minimum_valid_samples = int(np.ceil(0.5 * abundance_df.shape[1]))

filtered_df = abundance_df.loc[
    valid_counts_per_protein >= minimum_valid_samples
].copy()

print(
    f"\nProteins retained with valid signal in at least "
    f"{minimum_valid_samples} BR samples:"
)
print(filtered_df.shape)

if filtered_df.shape[0] == 0:
    raise ValueError(
        "No proteins retained after filtering. Lower minimum_valid_samples."
    )

# ============================================================
# 5. LOG10 TRANSFORMATION
# ============================================================

log10_df = np.log10(
    filtered_df.replace(0, np.nan)
)

print("\nLog10-transformed matrix:")
print(log10_df.shape)

# ============================================================
# 6. MISSING-VALUE IMPUTATION
# ============================================================

# Impute missing values using each protein's median across BR samples
imputed_df = log10_df.T.fillna(log10_df.median(axis=1)).T

remaining_missing = imputed_df.isna().sum().sum()

print("\nRemaining missing values after imputation:")
print(remaining_missing)

if remaining_missing > 0:
    raise ValueError(
        "Missing values remain after imputation. "
        "This usually means some proteins had no valid abundance values."
    )

# ============================================================
# 7. PCA INPUT PREPARATION
# ============================================================

# Transpose so rows = BR samples, columns = proteins
X = imputed_df.T

print("\nPCA input matrix:")
print(X.shape)
print(X.index.tolist())

# ============================================================
# 8. SAMPLE METADATA
# ============================================================

metadata = pd.DataFrame(index=X.index)
metadata["Sample"] = metadata.index

metadata["Cell_line"] = metadata["Sample"].str.extract(
    r"^(HoS|MG63|Saos2|U2OS|HFOB)",
    expand=False
)

metadata["BR"] = metadata["Sample"].str.extract(
    r"(BR\d+)",
    expand=False
)

print("\nSample metadata:")
print(metadata)

if metadata["Cell_line"].isna().any():
    print("\nWarning: some samples do not have recognised cell-line names:")
    print(metadata[metadata["Cell_line"].isna()])

if metadata["BR"].isna().any():
    print("\nWarning: some samples do not have recognised BR labels:")
    print(metadata[metadata["BR"].isna()])

# ============================================================
# 9. SCALING
# ============================================================

scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

print("\nScaled PCA input:")
print(f"NaNs: {np.isnan(X_scaled).sum()}")
print(f"Infinite values: {np.isinf(X_scaled).sum()}")

# ============================================================
# 10. PCA
# ============================================================

pca = PCA()
pca_coordinates = pca.fit_transform(X_scaled)

variance_explained = pca.explained_variance_ratio_ * 100

print("\nVariance explained:")
for i, value in enumerate(variance_explained, start=1):
    print(f"PC{i}: {value:.2f}%")

pca_df = pd.DataFrame({
    "PC1": pca_coordinates[:, 0],
    "PC2": pca_coordinates[:, 1],
    "Sample": X.index
})

pca_df = pca_df.merge(
    metadata,
    left_on="Sample",
    right_index=True,
    how="left"
)

# Thesis-formatted cell-line names
cell_line_display_names = {
    "HoS": "HOS",
    "MG63": "MG-63",
    "Saos2": "SaOS-2",
    "U2OS": "U2OS",
    "HFOB": "hFOB 1.19"
}

pca_df["Cell_line"] = pca_df["Cell_line"].replace(
    cell_line_display_names
)

pca_df["Display_sample"] = pca_df["Sample"].copy()

for original_name, display_name in cell_line_display_names.items():
    pca_df["Display_sample"] = pca_df["Display_sample"].str.replace(
        original_name,
        display_name,
        n=1,
        regex=False
    )

print("\nPCA coordinates:")
print(pca_df)

# Save PCA coordinates
pca_df.to_csv(
    os.path.join(output_folder, "QC_PCA_BR_level_coordinates.csv"),
    index=False
)

# Save variance explained
variance_df = pd.DataFrame({
    "Principal_component": [f"PC{i}" for i in range(1, len(variance_explained) + 1)],
    "Variance_explained_percent": variance_explained
})

variance_df.to_csv(
    os.path.join(output_folder, "QC_PCA_BR_level_variance_explained.csv"),
    index=False
)

# ============================================================
# 11. PCA PLOT
# ============================================================

plt.figure(figsize=(8, 6))

cell_line_order = [
    "HOS",
    "MG-63",
    "SaOS-2",
    "U2OS",
    "hFOB 1.19"
]

cell_line_palette = {
    "HOS": "#A1C9F4",
    "MG-63": "#FFB482",
    "SaOS-2": "#8DE5A1",
    "U2OS": "#FF9F9B",
    "hFOB 1.19": "#D0BBFF"
}

sns.scatterplot(
    data=pca_df,
    x="PC1",
    y="PC2",
    hue="Cell_line",
    style="BR",
    hue_order=cell_line_order,
    palette=cell_line_palette,
    s=150,
    alpha=0.9,
    edgecolor="#4D4D4D",
    linewidth=0.6
)

texts = []

for _, row in pca_df.iterrows():
    texts.append(
        plt.text(
            row["PC1"],
            row["PC2"],
            row["Display_sample"],
            fontsize=8
        )
    )

adjust_text(
    texts,
    arrowprops=dict(
        arrowstyle="-",
        lw=0.5
    )
)

plt.xlabel(
    f"Principal Component 1 ({variance_explained[0]:.1f}% variance)",
    fontsize=12
)

plt.ylabel(
    f"Principal Component 2 ({variance_explained[1]:.1f}% variance)",
    fontsize=12
)

plt.title(
    "QC PCA of BR-Level Protein Group Abundance",
    fontsize=12,
    pad=15
)

plt.legend(
    title="Cell line / BR",
    fontsize=9,
    title_fontsize=10,
    loc="best",
    frameon=True
)

plt.xticks(fontsize=12)
plt.yticks(fontsize=12)

plt.grid(
    True,
    linestyle=":",
    alpha=0.6
)

plt.tight_layout()

plt.savefig(
    output_plot,
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("\nSaved PCA plot:")
print(output_plot)
