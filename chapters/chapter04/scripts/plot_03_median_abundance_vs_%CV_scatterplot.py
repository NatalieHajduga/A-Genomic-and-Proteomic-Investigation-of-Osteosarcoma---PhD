# ============================================================
# 1. Library imports
# ============================================================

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

df_cv = pd.read_csv(
    "all_cell_lines_CV_matrix.csv",
    index_col=0
)


# ============================================================
# 3. Data cleaning and numeric conversion
# ============================================================

df_median_linear = df_median_linear.replace(",", "", regex=True)
df_cv = df_cv.replace("%", "", regex=True)

df_median_linear = df_median_linear.apply(pd.to_numeric, errors="coerce")
df_cv = df_cv.apply(pd.to_numeric, errors="coerce")


# ============================================================
# 4. CV scale correction
# ============================================================

print("CV summary before scale correction:")
print(df_cv.describe())

if df_cv.max().max() <= 1:
    df_cv = df_cv * 100
    print("CV values converted from proportions to percentages.")
else:
    print("CV values already appear to be percentage values.")

print("\nCV summary after scale correction:")
print(df_cv.describe())


# ============================================================
# 5. Cell-line selection
# ============================================================

target_cell_lines = ["HoS", "MG63", "Saos2", "U2OS", "HFOB"]

# Names to display in figures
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
    "HOS": "#1f77b4",       # blue
    "MG-63": "#ff7f0e",     # orange
    "SaOS-2": "#2ca02c",    # green
    "U2OS": "#d62728",      # red
    "hFOB 1.19": "#9467bd"  # purple
}

target_cell_lines = [
    cell_line for cell_line in target_cell_lines
    if cell_line in df_median_linear.columns and cell_line in df_cv.columns
]

print("Cell lines included in plot:")
print(target_cell_lines)


# ============================================================
# 6. Reshaping into long-format QC dataframe
# ============================================================

qc_list = []

for cell_line in target_cell_lines:
    temp_df = pd.DataFrame({
        "Cell_Line": cell_line,
        "Median_Linear": df_median_linear[cell_line],
        "Percent_CV": df_cv[cell_line]
    })

    qc_list.append(temp_df)

qc_df = pd.concat(qc_list, axis=0)

# Convert source column names to thesis-formatted display names
qc_df["Cell_Line"] = qc_df["Cell_Line"].replace(
    cell_line_display_names
)


# ============================================================
# 7. Filtering invalid or missing values
# ============================================================

qc_df = qc_df.dropna()

qc_df = qc_df[
    (qc_df["Median_Linear"] > 0) &
    (qc_df["Percent_CV"] >= 0)
]

print("Final QC dataframe:")
print(qc_df.describe())

if qc_df.empty:
    raise ValueError("qc_df is empty after filtering.")


# ============================================================
# 8. QC scatterplot generation
# ============================================================

plt.figure(figsize=(8, 6))

sns.scatterplot(
    data=qc_df,
    x="Median_Linear",
    y="Percent_CV",
    hue="Cell_Line",
    hue_order=cell_line_order,
    palette=cell_line_palette,
    alpha=0.65,
    edgecolor=None,
    s=18
)

plt.axhline(
    y=20,
    color="#e74c3c",
    linestyle="--",
    linewidth=1.5,
    label="20% CV Target"
)

plt.xscale("log")
plt.ylim(0, 100)


# ============================================================
# 9. Plot formatting
# ============================================================

plt.title(
    "Median Abundance vs. %CV Across Cell Lines",
    fontsize=12,
    pad=15
)

plt.xlabel(
    "Median Linear Abundance (log-scaled axis)",
    fontsize=12
)

plt.ylabel(
    "Coefficient of Variation (%CV)",
    fontsize=12
)

plt.xticks(fontsize=12)
plt.yticks(fontsize=12)

plt.legend(
    fontsize=10,
    title="Cell line"
)

plt.grid(
    True,
    which="both",
    linestyle=":",
    alpha=0.5
)

plt.savefig(
    r"C:\protein_data\combined_cell_line_analysis\tests\Median Abundance vs. %CV Across Cell Lines.png",
    dpi=300,
    bbox_inches="tight"
)

plt.tight_layout()
plt.show()
