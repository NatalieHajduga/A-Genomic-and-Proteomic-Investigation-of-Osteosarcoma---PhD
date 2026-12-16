import pandas as pd
import os
import glob
import re

# ============================================================
# SETTINGS
# ============================================================

root_folder = r"C:\protein_data"
output_folder = os.path.join(root_folder, "combined_cell_line_analysis")
os.makedirs(output_folder, exist_ok=True)

file_pattern = "*protein_BR_medians.csv"

expected_cell_lines = ["HoS", "MG63", "Saos2", "U2OS", "HFOB"]

# ============================================================
# FIND BR MEDIAN FILES
# ============================================================

input_files = glob.glob(
    os.path.join(root_folder, "**", file_pattern),
    recursive=True
)

input_files = [
    f for f in input_files
    if output_folder.lower() not in f.lower()
]

print("Files found:")
for f in input_files:
    print(f)

if not input_files:
    raise FileNotFoundError("No *_protein_BR_medians.csv files found.")

# ============================================================
# BUILD LONG FORMAT FROM BR MEDIAN FILES
# ============================================================

all_tables = []

for file in input_files:
    df = pd.read_csv(file)

    df.columns = (
        df.columns
        .str.replace("\ufeff", "", regex=False)
        .str.strip()
    )

    # Detect cell line from filename
    filename = os.path.basename(file)

    cell_line = None
    for cl in expected_cell_lines:
        if cl.lower() in filename.lower():
            cell_line = cl
            break

    if cell_line is None:
        raise ValueError(f"Could not detect cell line from filename: {filename}")

    # Detect BR median columns, e.g. Saos2_BR1_median
    br_cols = [
        col for col in df.columns
        if re.match(rf"^{cell_line}_BR\d+_median$", col, flags=re.IGNORECASE)
    ]

    if not br_cols:
        raise ValueError(
            f"No BR median columns found in {filename}. "
            f"Expected columns like {cell_line}_BR1_median."
        )

    print(f"\n{filename}")
    print(f"Cell line: {cell_line}")
    print(f"BR columns: {br_cols}")

    # Annotation columns
    annotation_cols = ["Accession", "Description"]

    for col in annotation_cols:
        if col not in df.columns:
            raise ValueError(f"{col} not found in {filename}")

    # Convert each BR column into long format
    for br_col in br_cols:
        br_number = re.search(r"BR(\d+)", br_col, flags=re.IGNORECASE).group(1)
        sample_id = f"{cell_line}_BR{br_number}"

        temp = df[annotation_cols + [br_col]].copy()

        temp = temp.rename(columns={br_col: "Abundance"})

        temp["Cell_line"] = cell_line
        temp["BR"] = f"BR{br_number}"
        temp["Sample_ID"] = sample_id

        all_tables.append(temp)

# ============================================================
# COMBINE LONG FORMAT
# ============================================================

combined_long = pd.concat(all_tables, ignore_index=True)

combined_long["Abundance"] = pd.to_numeric(
    combined_long["Abundance"],
    errors="coerce"
)

# Optional annotation from description
combined_long["Protein_name"] = (
    combined_long["Description"]
    .astype(str)
    .str.split(" OS=")
    .str[0]
)

combined_long["Gene_name"] = (
    combined_long["Description"]
    .astype(str)
    .str.extract(r"\bGN=([A-Za-z0-9_.-]+)", expand=False)
    .fillna("")
)

combined_long["Protein_label"] = combined_long.apply(
    lambda row: (
        f"{row['Protein_name']} ({row['Gene_name']})"
        if row["Gene_name"] != ""
        else row["Protein_name"]
    ),
    axis=1
)

combined_long.to_csv(
    os.path.join(output_folder, "all_cell_lines_BR_long_format.csv"),
    index=False
)

# ============================================================
# CREATE BR ABUNDANCE MATRIX
# ============================================================

br_matrix = combined_long.pivot_table(
    index="Accession",
    columns="Sample_ID",
    values="Abundance",
    aggfunc="median"
)

br_matrix = br_matrix.reset_index()

annotation = (
    combined_long[
        ["Accession", "Description", "Protein_name", "Gene_name", "Protein_label"]
    ]
    .drop_duplicates(subset="Accession")
)

br_matrix = annotation.merge(
    br_matrix,
    on="Accession",
    how="left"
)

output_file = os.path.join(
    output_folder,
    "all_cell_lines_BR_abundance_matrix.csv"
)

br_matrix.to_csv(output_file, index=False)

# ============================================================
# QC PRINTS
# ============================================================

sample_cols = [
    col for col in br_matrix.columns
    if col not in ["Accession", "Description", "Protein_name", "Gene_name", "Protein_label"]
]

print("\nSaved BR abundance matrix:")
print(output_file)

print("\nSample columns:")
print(sample_cols)

print("\nNumber of BR columns per cell line:")
for cl in expected_cell_lines:
    cols = [c for c in sample_cols if c.startswith(cl + "_")]
    print(f"{cl}: {len(cols)} -> {cols}")

print("\nMatrix shape:")
print(br_matrix.shape)
