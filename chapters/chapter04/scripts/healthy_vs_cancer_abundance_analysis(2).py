
# ============================================================
# HEALTHY VS CANCER ABUNDANCE ANALYSIS — COMPACT VERSION
# ============================================================

import os
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import textwrap

# -----------------------------
# SETTINGS
# -----------------------------

folder = r"C:\protein_data\combined_cell_line_analysis"
output_folder = os.path.join(folder, "healthy_vs_cancer_abundance_analysis")
os.makedirs(output_folder, exist_ok=True)

input_file = os.path.join(folder, "all_cell_lines_median_abundance_matrix.csv")

healthy_terms = ["hfob"]
cancer_terms = ["u2os", "mg63", "saos2", "hos"]

top_n = 20
sns.set_theme(style="whitegrid", context="paper")

direction_palette = {
    "Grouped Osteosarcoma Higher": "#D55E00",
    "hFOB 1.19 Higher": "#0072B2",
    "Equal": "#808080"
}


# -----------------------------
# LOAD DATA
# -----------------------------

df = pd.read_csv(input_file)
df.columns = (
    df.columns
    .str.replace("\ufeff", "", regex=False)
    .str.replace("\r", "", regex=False)
    .str.replace("\n", "", regex=False)
    .str.strip()
)


# -----------------------------
# IDENTIFY CELL-LINE COLUMNS
# -----------------------------

annotation_cols = [
    "Accession", "Description", "Protein_name", "Gene_name", "Protein_label",
    "Number_of_cell_lines_present", "Cell_lines_present"
]

cell_cols = [c for c in df.columns if c not in annotation_cols]

def clean_name(x):
    return str(x).lower().replace("-", "").replace("_", "").replace(" ", "")

def match_cols(columns, terms):
    terms = [clean_name(t) for t in terms]
    return [c for c in columns if any(t in clean_name(c) for t in terms)]

healthy_cols = match_cols(cell_cols, healthy_terms)
cancer_cols = match_cols(cell_cols, cancer_terms)

print("Healthy columns:", healthy_cols)
print("Cancer columns:", cancer_cols)

if not healthy_cols:
    raise ValueError("No healthy columns found.")
if not cancer_cols:
    raise ValueError("No cancer columns found.")

df[cell_cols] = df[cell_cols].apply(pd.to_numeric, errors="coerce")


# -----------------------------
# CREATE UNIQUE PLOT LABELS
# -----------------------------

label_col = "Protein_label" if "Protein_label" in df.columns else "Description"
df["Plot_label"] = df[label_col].fillna(df["Accession"]).astype(str)

dup = df["Plot_label"].duplicated(keep=False)
df.loc[dup, "Plot_label"] = (
    df.loc[dup, "Plot_label"] + " | " + df.loc[dup, "Accession"].astype(str)
)

counter = df.groupby("Plot_label").cumcount()
df["Plot_label"] = np.where(
    counter > 0,
    df["Plot_label"] + "_" + counter.astype(str),
    df["Plot_label"]
)


# -----------------------------
# HEALTHY VS CANCER ABUNDANCE
# -----------------------------

df["Healthy_abundance"] = df[healthy_cols].median(axis=1, skipna=True)
df["Cancer_abundance"] = df[cancer_cols].median(axis=1, skipna=True)

df["Healthy_present"] = df["Healthy_abundance"].notna().astype(int)
df["Cancer_present"] = df["Cancer_abundance"].notna().astype(int)

df["Detection_pattern"] = np.select(
    [
        (df["Healthy_present"] == 1) & (df["Cancer_present"] == 1),
        (df["Healthy_present"] == 1) & (df["Cancer_present"] == 0),
        (df["Healthy_present"] == 0) & (df["Cancer_present"] == 1)
    ],
    [
        "Present in both",
        "Healthy-only",
        "Cancer-only"
    ],
    default="Absent in both"
)

valid = (df["Healthy_abundance"] > 0) & (df["Cancer_abundance"] > 0)

df["log2FC_Cancer_vs_Healthy"] = np.nan
df.loc[valid, "log2FC_Cancer_vs_Healthy"] = np.log2(
    df.loc[valid, "Cancer_abundance"] / df.loc[valid, "Healthy_abundance"]
)

df["Relative_direction"] = pd.Series(
    index=df.index,
    dtype="object"
)

df.loc[
    df["log2FC_Cancer_vs_Healthy"] > 0,
    "Relative_direction"
] = "Grouped Osteosarcoma Higher"

df.loc[
    df["log2FC_Cancer_vs_Healthy"] < 0,
    "Relative_direction"
] = "hFOB 1.19 Higher"

df.loc[
    df["log2FC_Cancer_vs_Healthy"] == 0,
    "Relative_direction"
] = "Equal"

df["log10_Healthy_abundance"] = np.log10(df["Healthy_abundance"].replace(0, np.nan))
df["log10_Cancer_abundance"] = np.log10(df["Cancer_abundance"].replace(0, np.nan))


# -----------------------------
# SAVE TABLE
# -----------------------------

keep_cols = [
    c for c in [
        "Accession", "Description", "Protein_name", "Gene_name", "Protein_label",
        "Plot_label", "Healthy_abundance", "Cancer_abundance",
        "log2FC_Cancer_vs_Healthy", "log10_Healthy_abundance",
        "log10_Cancer_abundance", "Healthy_present", "Cancer_present",
        "Detection_pattern"
    ]
    if c in df.columns
]

df[keep_cols].to_csv(
    os.path.join(output_folder, "healthy_vs_cancer_abundance_comparison_table.csv"),
    index=False
)


# -----------------------------
# PLOT 1: SCATTER
# -----------------------------

scatter_df = df.dropna(
    subset=["log10_Healthy_abundance", "log10_Cancer_abundance"]
).copy()

plt.figure(figsize=(7, 6))

ax = sns.scatterplot(
    data=scatter_df,
    x="log10_Healthy_abundance",
    y="log10_Cancer_abundance",
    hue="Relative_direction",
    palette=direction_palette,
    s=50,
    alpha=0.8,
    edgecolor="white",
    linewidth=0.5
)
min_val = min(
    scatter_df["log10_Healthy_abundance"].min(),
    scatter_df["log10_Cancer_abundance"].min()
)

max_val = max(
    scatter_df["log10_Healthy_abundance"].max(),
    scatter_df["log10_Cancer_abundance"].max()
)

ax.plot(
    [min_val, max_val],
    [min_val, max_val],
    linestyle="--",
    color="#4D4D4D",
    linewidth=1.2
)

plt.xlabel(
    "Log10 hFOB 1.19 Median Abundance",
    fontsize=14,
    fontweight="bold"
)

plt.ylabel(
    "Log10 Grouped Osteosarcoma\nMedian Abundance",
    fontsize=14,
    fontweight="bold"
)

plt.title(
    "hFOB 1.19 Versus Grouped Osteosarcoma\nProtein-Group Abundance",
    fontsize=16,
    fontweight="bold"
)

ax.legend(
    title="Legend",
    frameon=True,
    fontsize=9,
    title_fontsize=10
)

plt.xticks(fontsize=14)
plt.yticks(fontsize=14)
plt.tight_layout()
plt.savefig(os.path.join(output_folder, "healthy_vs_cancer_abundance_scatter.png"), dpi=300)
plt.show()


# -----------------------------
# PLOT 2: TOP LOG2FC BAR PLOT
# -----------------------------

# Create short labels while respecting protein groups
df["Short_label"] = df["Gene_name"].fillna("").astype(str)

missing_gene = df["Short_label"].str.strip() == ""

df.loc[missing_gene, "Short_label"] = df.loc[missing_gene, "Protein_label"].astype(str)

dup = df["Short_label"].duplicated(keep=False)

df.loc[dup, "Short_label"] = (
    df.loc[dup, "Short_label"]
    + " | "
    + df.loc[dup, "Accession"].astype(str).str[:20]
)

fc_df = df.dropna(subset=["log2FC_Cancer_vs_Healthy"]).copy()

top_fc = pd.concat([
    fc_df.sort_values("log2FC_Cancer_vs_Healthy", ascending=False).head(top_n),
    fc_df.sort_values("log2FC_Cancer_vs_Healthy", ascending=True).head(top_n)
])

top_fc = (
    top_fc
    .drop_duplicates(subset=["Short_label"])
    .sort_values("log2FC_Cancer_vs_Healthy")
)

plt.figure(figsize=(9, max(7, top_fc.shape[0] * 0.25)))

ax = sns.barplot(
    data=top_fc,
    x="log2FC_Cancer_vs_Healthy",
    y="Short_label",
    hue="Relative_direction",
    palette=direction_palette,
    dodge=False,
    order=top_fc["Short_label"].tolist()
)

ax.axvline(0, color="#4D4D4D", linewidth=1.2)
ax.axvline(1, color="#9E9E9E", linestyle="--", linewidth=1)
ax.axvline(-1, color="#9E9E9E", linestyle="--", linewidth=1)

plt.xlabel(
    "Log2 Abundance Ratio\n(Grouped Osteosarcoma/hFOB 1.19)",
    fontsize=14,
    fontweight="bold"
)

plt.ylabel(
    "Protein-Group Entry",
    fontsize=14,
    fontweight="bold"
)

plt.title(
    "Highest- and Lowest-Ranked\nProtein-Group Abundance Ratios",
    fontsize=16,
    fontweight="bold"
)

ax.legend(
    title="Legend",
    frameon=True,
    fontsize=9,
    title_fontsize=10
)

plt.xticks(fontsize=14)
plt.yticks(fontsize=8)

plt.tight_layout()
plt.savefig(
    os.path.join(output_folder, "top_differential_abundance_log2FC_barplot.png"),
    dpi=300,
    bbox_inches="tight"
)
plt.show()

# -----------------------------
# PLOT 3: HEATMAP
# -----------------------------

df["Short_label"] = df["Gene_name"].fillna("").astype(str)

missing_gene = df["Short_label"].str.strip() == ""

df.loc[missing_gene, "Short_label"] = df.loc[missing_gene, "Protein_label"].astype(str)

dup = df["Short_label"].duplicated(keep=False)

df.loc[dup, "Short_label"] = (
    df.loc[dup, "Short_label"]
    + " | "
    + df.loc[dup, "Accession"].astype(str).str[:20]
)

heatmap_matrix = (
    df[df["Plot_label"].isin(top_fc["Plot_label"])]
    .set_index("Short_label")[healthy_cols + cancer_cols]
)

log_heatmap = np.log10(heatmap_matrix.replace(0, np.nan))

z_heatmap = log_heatmap.sub(log_heatmap.mean(axis=1), axis=0)
z_heatmap = z_heatmap.div(log_heatmap.std(axis=1), axis=0)

cell_line_display_names = {
    "HFOB": "hFOB 1.19",
    "HoS": "HOS",
    "MG63": "MG-63",
    "Saos2": "SaOS-2",
    "U2OS": "U2OS"
}

z_heatmap = z_heatmap.rename(
    columns=cell_line_display_names
)

plt.figure(figsize=(8, max(6, z_heatmap.shape[0] * 0.22)))

cmap = sns.color_palette("RdYlBu_r", as_cmap=True)
cmap.set_bad("#D3D3D3")

sns.heatmap(
    z_heatmap,
    cmap=cmap,
    center=0,
    vmin=-2,
    vmax=2,
    linewidths=0.2,
    linecolor="lightgrey",
    cbar_kws={
        "label": "Relative Abundance\n(Row Z-Score)"
    }
)


plt.xlabel(
    "Cell-Line Model",
    fontsize=14,
    fontweight="bold"
)

plt.ylabel(
    "Protein-Group Entry",
    fontsize=14,
    fontweight="bold"
)

plt.title(
    "Relative Abundance Patterns of exploratory candidate \nProtein-Groups",
    fontsize=16,
    fontweight="bold"
)

plt.xticks(rotation=45, ha="right", fontsize=12, fontweight="bold")
plt.yticks(fontsize=8)

plt.tight_layout()
plt.savefig(
    os.path.join(output_folder, "top_differential_abundance_heatmap.png"),
    dpi=300,
    bbox_inches="tight"
)
plt.show()

print("\nAnalysis complete.")
print(f"Proteins/protein groups with log2FC calculated: {fc_df.shape[0]}")
print(f"Outputs saved to:\n{output_folder}")

