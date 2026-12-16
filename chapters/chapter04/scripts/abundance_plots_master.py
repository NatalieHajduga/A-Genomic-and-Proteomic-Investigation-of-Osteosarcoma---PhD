import pandas as pd
import numpy as np
import os
import matplotlib.pyplot as plt

folder = r"C:\protein_data\Hfob"

df = pd.read_csv(os.path.join(folder, "Hfob_identified_present_proteins.csv"))

br_cols = [
    "Hfob_BR1_median",
    "Hfob_BR2_median",
    "Hfob_BR3_median"
]

# Make sure abundance columns are numeric
for col in br_cols + ["Hfob_Cell_line_median_abundance", "Hfob_Cell_line_CV"]:
    df[col] = pd.to_numeric(df[col], errors="coerce")

# Avoid log10(0)
df["Hfob_log10_median_abundance"] = np.log10(df["Hfob_Cell_line_median_abundance"].replace(0, np.nan))

### Abundance distribution
plt.figure(figsize=(7, 5))
plt.hist(df["Hfob_log10_median_abundance"].dropna(), bins=50)
plt.xlabel("log10 cell-line median abundance")
plt.ylabel("Number of proteins")
plt.title("Distribution of protein abundance in Hfob")
plt.tight_layout()
plt.savefig(os.path.join(folder, "Hfob_abundance_distribution.png"), dpi=300)
plt.show()

### Ranked abundance plot
ranked = df.sort_values("Hfob_Cell_line_median_abundance", ascending=False).copy()
ranked["Rank"] = range(1, len(ranked) + 1)

plt.figure(figsize=(7, 5))
plt.plot(ranked["Rank"], np.log10(ranked["Hfob_Cell_line_median_abundance"].replace(0, np.nan)))
plt.xlabel("Protein rank")
plt.ylabel("log10 cell-line median abundance")
plt.title("Ranked protein abundance in hFOB")
plt.tight_layout()
plt.savefig(os.path.join(folder, "hFOB_ranked_abundance.png"), dpi=300)
plt.show()

### Top 30 most abundant proteins
top_n = 30

top = df.sort_values("Hfob_Cell_line_median_abundance", ascending=False).head(top_n).copy()

label_col = "Description"
if label_col not in top.columns:
    label_col = "Accession"

plt.figure(figsize=(8, 10))
plt.barh(top[label_col], top["Hfob_Cell_line_median_abundance"])
plt.xlabel("Cell-line median abundance")
plt.ylabel("Protein")
plt.title(f"Top {top_n} most abundant proteins in hFOB")
plt.gca().invert_yaxis()
plt.tight_layout()
plt.savefig(os.path.join(folder, "Hfob_top30_abundant_proteins.png"), dpi=300)
plt.show()

### BR correlation heatmap
corr = df[br_cols].corr(method="pearson")

plt.figure(figsize=(5, 4))
plt.imshow(corr)
plt.xticks(range(len(br_cols)), br_cols, rotation=45, ha="right")
plt.yticks(range(len(br_cols)), br_cols)
plt.colorbar(label="Pearson correlation")
plt.title("Correlation between biological replicates")

for i in range(len(br_cols)):
    for j in range(len(br_cols)):
        plt.text(j, i, f"{corr.iloc[i, j]:.2f}", ha="center", va="center")

plt.tight_layout()
plt.savefig(os.path.join(folder, "Hfob_BR_correlation_heatmap.png"), dpi=300)
plt.show()

### Median abundance versus CV
plt.figure(figsize=(7, 5))
plt.scatter(
    np.log10(df["Hfob_Cell_line_median_abundance"].replace(0, np.nan)),
    df["Hfob_Cell_line_CV"],
    alpha=0.5
)
plt.axhline(0.30, linestyle="--")
plt.xlabel("log10 cell-line median abundance")
plt.ylabel("Coefficient of Variation across biological replicates")
plt.title("Protein abundance versus replicate variability in hFOB")
plt.tight_layout()
plt.savefig(os.path.join(folder, "Hfob_abundance_vs_CV.png"), dpi=300)
plt.show()

