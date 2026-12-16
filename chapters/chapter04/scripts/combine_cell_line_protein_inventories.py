import pandas as pd
import os
import glob
import re

# ============================================================
# USER SETTINGS
# ============================================================

# Main folder containing your cell-line folders
root_folder = r"C:\protein_data"

# Pattern used to find each cell-line identified protein file
# This will search inside all subfolders.
file_pattern = "*identified*protein*.csv"

# Output folder
output_folder = os.path.join(root_folder, "combined_cell_line_analysis")
os.makedirs(output_folder, exist_ok=True)

# ============================================================
# HELPER FUNCTIONS
# ============================================================

def find_column(df, possible_terms):
    """
    Finds the first column containing any of the possible terms.
    Case-insensitive partial matching.
    """
    for term in possible_terms:
        for col in df.columns:
            if term.lower() in col.lower():
                return col
    return None

def clean_accession(value):
    """
    Cleans protein accession values.
    Useful if accessions contain spaces or hidden characters.
    """
    if pd.isna(value):
        return value
    return str(value).strip()

def extract_protein_name(description):
    """
    Extracts the protein name from a UniProt-style description.
    Example:
    'Transketolase OS=Homo sapiens OX=9606 GN=TKT PE=1 SV=1'
    becomes:
    'Transketolase'
    """
    if pd.isna(description):
        return ""

    description = str(description).strip()
    protein_name = re.split(r"\sOS=", description)[0].strip()

    return protein_name


def extract_gene_name(description):
    """
    Extracts the gene name from the GN= field in a UniProt-style description.
    Example:
    'Transketolase OS=Homo sapiens OX=9606 GN=TKT PE=1 SV=1'
    becomes:
    'TKT'
    """
    if pd.isna(description):
        return ""

    description = str(description).strip()
    match = re.search(r"\bGN=([A-Za-z0-9_.\-]+)", description)

    if match:
        return match.group(1)

    return ""


def make_protein_label(protein_name, gene_name):
    """
    Creates a readable protein label for plotting.
    Example:
    Protein_name = 'Transketolase'
    Gene_name = 'TKT'
    Protein_label = 'Transketolase (TKT)'
    """
    if pd.isna(protein_name):
        protein_name = ""
    else:
        protein_name = str(protein_name).strip()

    if pd.isna(gene_name):
        gene_name = ""
    else:
        gene_name = str(gene_name).strip()

    if gene_name != "":
        return f"{protein_name} ({gene_name})"
    else:
        return protein_name

# ============================================================
# FIND INPUT FILES
# ============================================================

search_path = os.path.join(root_folder, "**", file_pattern)
input_files = glob.glob(search_path, recursive=True)

# Exclude files already inside the combined output folder
input_files = [
    f for f in input_files
    if output_folder.lower() not in f.lower()
]

if not input_files:
    raise FileNotFoundError(
        f"No files found using pattern:\n{search_path}\n\n"
        "Check that your identified protein CSV files contain words like "
        "'identified' and 'protein' in the filename."
    )

print("\nFiles found:")
for f in input_files:
    print(f)

# ============================================================
# READ AND STANDARDISE FILES
# ============================================================

all_cell_line_tables = []

for file in input_files:
    print(f"\nReading: {file}")

    df = pd.read_csv(file)

    # Clean column names
    df.columns = (
        df.columns
        .str.replace("\ufeff", "", regex=False)
        .str.replace("\r", "", regex=False)
        .str.replace("\n", "", regex=False)
        .str.strip()
    )

    accession_col = find_column(df, ["accession"])
    description_col = find_column(df, ["description"])
    cell_line_col = find_column(df, ["cell_line"])
    median_abundance_col = find_column(df, ["cell_line_median_abundance", "median_abundance"])
    cv_col = find_column(df, ["cell_line_cv", "cv"])

    if accession_col is None:
        raise ValueError(
            f"No accession column found in:\n{file}\n\n"
            f"Columns were:\n{df.columns.tolist()}"
        )

    if description_col is None:
        print("   Warning: no Description column found.")
        description_col = accession_col

    if median_abundance_col is None:
        raise ValueError(
            f"No cell-line median abundance column found in:\n{file}\n\n"
            f"Columns were:\n{df.columns.tolist()}"
        )

    
     # If no Cell_line column exists, infer cell line from parent folder name
    if cell_line_col is None:
        cell_line_name = os.path.basename(os.path.dirname(file))
        print(f"   No Cell_line column found. Using folder name: {cell_line_name}")
    else:
        cell_line_name = str(df[cell_line_col].dropna().iloc[0])

        protein_names = df[description_col].apply(extract_protein_name)
        gene_names = df[description_col].apply(extract_gene_name)

    temp = pd.DataFrame({
        "Cell_line": cell_line_name,
        "Accession": df[accession_col].apply(clean_accession),
        "Description": df[description_col],
        "Protein_name": protein_names,
        "Gene_name": gene_names,
        "Protein_label": [
            make_protein_label(protein, gene)
            for protein, gene in zip(protein_names, gene_names)
        ],
        "Cell_line_median_abundance": pd.to_numeric(
            df[median_abundance_col],
            errors="coerce"
        )
    })

    
    if cv_col is not None:
        temp["Cell_line_CV"] = pd.to_numeric(df[cv_col], errors="coerce")
    else:
        temp["Cell_line_CV"] = pd.NA

    temp["Present"] = (
    temp["Cell_line_median_abundance"]
    .fillna(0)
    .gt(0)
    .astype(int)
)

    # Remove rows without accession
    temp = temp.dropna(subset=["Accession"])

    # Remove exact duplicates
    temp = temp.drop_duplicates()

    all_cell_line_tables.append(temp)
 

# ============================================================
# COMBINE INTO LONG FORMAT
# ============================================================      

combined_long = pd.concat(all_cell_line_tables, ignore_index=True)

combined_long.to_csv(
    os.path.join(output_folder, "all_cell_lines_long_format.csv"),
    index=False
)

print("\nSaved long-format combined table.")

# ============================================================
# CREATE PROTEIN ANNOTATION TABLE
# ============================================================

protein_annotation = (
    combined_long[
        [
            "Accession",
            "Description",
            "Protein_name",
            "Gene_name",
            "Protein_label"
        ]
    ]
    .astype({
        "Accession": str,
        "Description": str,
        "Protein_name": str,
        "Gene_name": str,
        "Protein_label": str
    })
    .drop_duplicates(subset=["Accession"])
    .sort_values("Accession")
)


# ============================================================
# PRESENCE / ABSENCE MATRIX
# ============================================================

presence_matrix = combined_long.pivot_table(
    index="Accession",
    columns="Cell_line",
    values="Present",
    aggfunc="max",
    fill_value=0
)

presence_matrix = presence_matrix.reset_index()

presence_matrix = protein_annotation.merge(
    presence_matrix,
    on="Accession",
    how="left"
)

presence_matrix.to_csv(
    os.path.join(output_folder, "all_cell_lines_presence_absence_matrix.csv"),
    index=False
)

print("Saved presence/absence matrix.")

# ============================================================
# PROTEIN SHARING TALLY ACROSS CELL LINES
# ============================================================

annotation_cols = [
    "Accession",
    "Description",
    "Protein_name",
    "Gene_name",
    "Protein_label",
    "Number_of_cell_lines_present",
    "Cell_lines_present"
]

cell_line_cols = [
    col for col in presence_matrix.columns
    if col not in annotation_cols
]

# Make sure cell-line columns are numeric 0/1 values
presence_matrix[cell_line_cols] = presence_matrix[cell_line_cols].apply(
    pd.to_numeric,
    errors="coerce"
).fillna(0).astype(int)

protein_sharing_tally = presence_matrix.copy()

protein_sharing_tally["Number_of_cell_lines_present"] = (
    protein_sharing_tally[cell_line_cols].sum(axis=1)
)

protein_sharing_tally["Cell_lines_present"] = protein_sharing_tally[cell_line_cols].apply(
    lambda row: "; ".join(row.index[row == 1]),
    axis=1
)

protein_sharing_tally = protein_sharing_tally.sort_values(
    "Number_of_cell_lines_present",
    ascending=False
)

protein_sharing_tally.to_csv(
    os.path.join(output_folder, "protein_sharing_tally_across_cell_lines.csv"),
    index=False
)

print("Saved protein sharing tally across cell lines.")


# ============================================================
# MEDIAN ABUNDANCE MATRIX
# ============================================================

abundance_matrix = combined_long.pivot_table(
    index="Accession",
    columns="Cell_line",
    values="Cell_line_median_abundance",
    aggfunc="median"
)

abundance_matrix = abundance_matrix.reset_index()

abundance_matrix = protein_annotation.merge(
    abundance_matrix,
    on="Accession",
    how="left"
)

abundance_matrix.to_csv(
    os.path.join(output_folder, "all_cell_lines_median_abundance_matrix.csv"),
    index=False
)

print("Saved median abundance matrix.")

# ============================================================
# CV MATRIX
# ============================================================

cv_matrix = combined_long.pivot_table(
    index="Accession",
    columns="Cell_line",
    values="Cell_line_CV",
    aggfunc="median"
)

cv_matrix = cv_matrix.reset_index()

cv_matrix = protein_annotation.merge(
    cv_matrix,
    on="Accession",
    how="left"
)

cv_matrix.to_csv(
    os.path.join(output_folder, "all_cell_lines_CV_matrix.csv"),
    index=False
)

print("Saved CV matrix.")


# ============================================================
# PROTEIN COUNTS PER CELL LINE
# ============================================================

protein_counts = (
    combined_long
    .groupby("Cell_line")["Accession"]
    .nunique()
    .reset_index()
    .rename(columns={"Accession": "Number_of_identified_quantified_proteins"})
    .sort_values("Number_of_identified_quantified_proteins", ascending=False)
)

protein_counts.to_csv(
    os.path.join(output_folder, "protein_counts_per_cell_line.csv"),
    index=False
)

print("Saved protein counts per cell line.")

# ============================================================
# SHARED CORE PROTEOME
# ============================================================

annotation_cols = [
    "Accession",
    "Description",
    "Protein_name",
    "Gene_name",
    "Protein_label",
    "Number_of_cell_lines_present",
    "Cell_lines_present"
]

cell_line_cols = [
    col for col in presence_matrix.columns
    if col not in annotation_cols
]

presence_matrix["Number_of_cell_lines_present"] = presence_matrix[cell_line_cols].sum(axis=1)

n_cell_lines = len(cell_line_cols)

core_proteome = presence_matrix[
    presence_matrix["Number_of_cell_lines_present"] == n_cell_lines
].copy()

core_proteome.to_csv(
    os.path.join(output_folder, "core_proteome_present_in_all_cell_lines.csv"),
    index=False
)

print("Saved core proteome.")

# ============================================================
# UNIQUE PROTEINS PER CELL LINE
# ============================================================

unique_proteins = presence_matrix[
    presence_matrix["Number_of_cell_lines_present"] == 1
].copy()

unique_long = []

for cell_line in cell_line_cols:
    subset = unique_proteins[unique_proteins[cell_line] == 1].copy()
    subset["Unique_to_cell_line"] = cell_line
    unique_long.append(subset)

if unique_long:
    unique_long = pd.concat(unique_long, ignore_index=True)
else:
    unique_long = pd.DataFrame()

unique_long.to_csv(
    os.path.join(output_folder, "proteins_unique_to_single_cell_line.csv"),
    index=False
)

print("Saved unique protein list.")

# ============================================================
# SUMMARY REPORT
# ============================================================

summary = {
    "Number of cell lines": n_cell_lines,
    "Number of unique proteins across all cell lines": presence_matrix["Accession"].nunique(),
    "Number of core proteins present in all cell lines": core_proteome["Accession"].nunique(),
    "Number of proteins unique to one cell line": unique_proteins["Accession"].nunique()
}

summary_df = pd.DataFrame(
    list(summary.items()),
    columns=["Metric", "Value"]
)

summary_df.to_csv(
    os.path.join(output_folder, "combined_analysis_summary.csv"),
    index=False
)

print("\nCombined analysis complete.")
print("\nSummary:")
for key, value in summary.items():
    print(f"{key}: {value}")

print(f"\nAll outputs saved to:\n{output_folder}")











        

