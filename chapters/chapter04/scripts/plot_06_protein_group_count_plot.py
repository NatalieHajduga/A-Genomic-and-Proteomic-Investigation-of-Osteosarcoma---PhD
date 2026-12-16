import matplotlib
import matplotlib.pyplot as plt
import pandas as pd

from matplotlib.colors import ListedColormap
from venn import venn


# ============================================================
# 1. File locations
# ============================================================

input_file = "all_cell_lines_presence_absence_matrix.csv"

output_plot = (
    r"C:\protein_data\combined_cell_line_analysis\tests"
    r"\Shared and cell-line-specific protein-group entries.png"
)


# ============================================================
# 2. Cell-line names and colours
# ============================================================

# Original column names in the input matrix
cell_line_display_names = {
    "HoS": "HOS",
    "MG63": "MG-63",
    "Saos2": "SaOS-2",
    "U2OS": "U2OS",
    "HFOB": "hFOB 1.19"
}

# Colours assigned to the displayed cell-line names
cell_line_palette = {
    "HOS": "#A1C9F4",
    "MG-63": "#FFB482",
    "SaOS-2": "#8DE5A1",
    "U2OS": "#FF9F9B",
    "hFOB 1.19": "#D0BBFF"
}


# ============================================================
# 3. Load the presence/absence matrix
# ============================================================

df_presence = pd.read_csv(
    input_file,
    index_col=0
)

# Retain only the required cell-line columns
cell_lines = [
    column
    for column in cell_line_display_names
    if column in df_presence.columns
]

print("Cell-line columns retained:")
print(cell_lines)


# ============================================================
# 4. Clean the binary presence/absence data
# ============================================================

df_presence = (
    df_presence[cell_lines]
    .apply(pd.to_numeric, errors="coerce")
    .fillna(0)
)

# Convert numeric values to Boolean presence/absence values
df_boolean = df_presence > 0


# ============================================================
# 5. Create protein-group sets
# ============================================================

# Display names are used as dictionary keys so that the Venn
# legend contains the correctly formatted cell-line names.
protein_sets = {}

for source_name in cell_lines:
    display_name = cell_line_display_names[source_name]

    protein_sets[display_name] = set(
        df_boolean.index[df_boolean[source_name]]
    )

print("\nProtein-group counts per cell line:")

for display_name, protein_set in protein_sets.items():
    print(f"{display_name}: {len(protein_set)}")

print("\nVenn legend labels:")
print(list(protein_sets.keys()))


# ============================================================
# 6. Create the custom Venn colour map
# ============================================================

display_order = list(protein_sets.keys())

venn_colormap = ListedColormap(
    [cell_line_palette[name] for name in display_order],
    name="cell_line_venn"
)

matplotlib.colormaps.register(
    venn_colormap,
    name="cell_line_venn",
    force=True
)


# ============================================================
# 7. Generate the five-set Venn diagram
# ============================================================

plt.figure(figsize=(9, 9))

venn(
    protein_sets,
    cmap="cell_line_venn",
    alpha=0.55,
    fontsize=10,
    legend_loc="upper right"
)

plt.title(
    "Shared and Cell-Line-Specific Protein-Group Entries",
    fontsize=13,
    pad=15
)

plt.tight_layout()


# ============================================================
# 8. Save and display the figure
# ============================================================

plt.savefig(
    output_plot,
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("\nSaved Venn diagram:")
print(output_plot)
