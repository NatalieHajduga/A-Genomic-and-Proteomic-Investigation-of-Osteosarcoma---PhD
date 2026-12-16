import pandas as pd
import os

folder = r"C:\protein_data\Hfob"

protein = pd.read_csv(os.path.join(folder, "Hfob_protein_BR_medians.csv"))

# Remove hidden leading/trailing spaces from column names
protein.columns = protein.columns.str.strip()

id_cols = ["Accession", "Description"]

br_cols = [
    "Hfob_BR1_median",
    "Hfob_BR2_median",
    "Hfob_BR3_median"
]

# Convert biological-replicate abundance columns to numeric
protein[br_cols] = protein[br_cols].apply(pd.to_numeric, errors="coerce")

protein = protein[
    protein[br_cols].fillna(0).gt(0).all(axis=1)
].copy()

protein["Hfob_Cell_line_median_abundance"] = protein[br_cols].median(axis=1)
protein["Hfob_Cell_line_mean_abundance"] = protein[br_cols].mean(axis=1)
protein["Hfob_Cell_line_SD"] = protein[br_cols].std(axis=1)
protein["Hfob_Cell_line_CV"] = protein["Hfob_Cell_line_SD"] / protein["Hfob_Cell_line_mean_abundance"]

protein["Cell_line"] = "HFOB"
protein["Protein_present"] = True

identified_proteins = protein[
    ["Cell_line", "Protein_present"] +
    id_cols +
    br_cols +
    [
        "Hfob_Cell_line_median_abundance",
        "Hfob_Cell_line_mean_abundance",
        "Hfob_Cell_line_SD",
        "Hfob_Cell_line_CV"
    ]
].drop_duplicates()

identified_proteins.to_csv(
    os.path.join(folder, "Hfob_identified_present_proteins.csv"),
    index=False
)

print(f"Exported {identified_proteins.shape[0]} quantified protein-group entries.")
