import pandas as pd
import os

folder = r"C:\protein_data\Saos2"

protein = pd.read_csv(os.path.join(folder, "Saos2_protein_BR_medians.csv"))

# Remove hidden leading/trailing spaces from column names
protein.columns = protein.columns.str.strip()

id_cols = ["Accession", "Description"]

br_cols = [
    "Saos2_BR1_median",
    "Saos2_BR2_median",
    "Saos2_BR3_median"
]

# Remove proteins with no abundance evidence in any BR replicate
# This removes rows where all BR values are blank, NaN, or 0
original_count = protein.shape[0]

protein = protein[
    protein[br_cols].fillna(0).gt(0).any(axis=1)
].copy()

removed_count = original_count - protein.shape[0]

# Calculate cell-line summary abundance statistics
protein["Saos2_Cell_line_median_abundance"] = protein[br_cols].median(axis=1)
protein["Saos2_Cell_line_mean_abundance"] = protein[br_cols].mean(axis=1)
protein["Saos2_Cell_line_SD"] = protein[br_cols].std(axis=1)
protein["Saos2_Cell_line_CV"] = protein["Saos2_Cell_line_SD"] / protein["Saos2_Cell_line_mean_abundance"]

protein["Cell_line"] = "Saos2"
protein["Protein_present"] = True

identified_proteins = protein[
    ["Cell_line", "Protein_present"] +
    id_cols +
    br_cols +
    [
        "Saos2_Cell_line_median_abundance",
        "Saos2_Cell_line_mean_abundance",
        "Saos2_Cell_line_SD",
        "Saos2_Cell_line_CV"
    ]
].drop_duplicates()

identified_proteins.to_csv(
    os.path.join(folder, "Saos2_identified_present_proteins.csv"),
    index=False
)

print(f"Original proteins: {original_count}")
print(f"Removed proteins with no BR abundance evidence: {removed_count}")
print(f"Exported {identified_proteins.shape[0]} identified proteins.")
