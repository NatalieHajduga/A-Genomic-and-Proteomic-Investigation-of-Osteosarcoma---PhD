from collections import Counter
import csv
import gzip
import io
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile


UPLOADS = Path("upload")
ARCHIVE = Path("ch5_inputs/shortread_os_snvindel.zip")
PAIRS = (
    ("U2OS", "U2OS_P9", "U2OS_P16", "U2OS", (40, 189, 16, 2), 10),
    ("HOS", "HOS_P5", "HOS_P9", "HoS", (214, 218, 78, 0), 181),
    ("SaOS-2", "Saos2_P17", "SAOS2_P26", "Saos2", (72, 264, 32, 1), 11),
    ("MG-63", "MG63_P5", "MG63_P11", "MG63", (131, 146, 36, 0), 42),
)
ONT_KEY = ("Chromosome", "Position", "REF", "ALT")
ILLUMINA_KEY = ("CHR", "START_POS", "REF_ALLELE", "ALT_ALLELE")
PROTEIN_KEYS = ("SWISSPROT", "TREMBL", "UNIPROT_ISOFORM")
ONT_CLASSES = {"SNV": "SNV", "DEL": "INDEL", "INS": "INDEL"}
ILLUMINA_CLASSES = {"SNV": "SNV", "deletion": "INDEL", "insertion": "INDEL"}
PLATFORM_ILLUMINA_CLASSES = {**ILLUMINA_CLASSES, "DNP": "MNV", "TNP": "MNV"}


def unique_input(pattern):
    paths = list(UPLOADS.glob(pattern))
    if len(paths) != 1:
        raise ValueError(f"Expected one input for {pattern}, found {len(paths)}")
    return paths[0]


def optional_number(value):
    if value.strip() in {"", ".", "NA", "NaN", "N/A"}:
        return None
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"Nonfinite numeric value: {value}")
    return number


def accessions(values):
    return {
        re.sub(r"\.\d+$", "", accession)
        for value in values
        for accession in re.split(r"[,;&\s]+", value.strip())
        if accession not in {"", "NA", "-", "."}
    }


def index_alleles(rows, columns):
    result = {}
    for row in rows:
        key = tuple(row[column] for column in columns)
        assert all(key) and key not in result, key
        result[key] = row
    return result


def proteomics(cell, prefix, expected):
    path = unique_input(f"{prefix}_protein_BR_medians*.csv")
    with path.open(newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source)
        replicates = [f"{prefix}_BR{r}_median" for r in (1, 2, 3)]
        entries = []
        for raw in reader:
            abundance = [optional_number(raw[k]) for k in replicates]
            symbols = re.findall(r"\bGN=([^\s;]+)", raw["Description"])
            assert len(symbols) <= 1
            group = raw["Accession"].strip()
            assert group
            entries.append({
                "cell": cell,
                "label": symbols[0] if symbols else "",
                "group": group,
                "description": raw["Description"],
                "abundance": abundance,
                "peptides": optional_number(raw["Peptide count"]),
                "unique": optional_number(raw["Unique peptides"]),
                "retained": all(x is not None and x > 0 for x in abundance),
                "source": path.name,
            })
    retained = [p for p in entries if p["retained"]]
    assert len(retained) == len({p["group"] for p in retained}) == expected
    return path, entries, retained


def load_ont(sample):
    paths = [
        unique_input(f"{sample}_{kind}_restricted_flags_retained.tsv*.gz")
        for kind in ("SNV", "INDEL")
    ]
    rows = []
    for path in paths:
        with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as source:
            rows.extend(csv.DictReader(source, delimiter="\t"))
    return paths, index_alleles(rows, ONT_KEY)


def load_illumina(archive, sample):
    member = f"shortread_os_snvindel/{sample}/03_TumourOnlyCandidate_WGS_Filtered_Nonsyn.tsv"
    with archive.open(member) as compressed, io.TextIOWrapper(compressed, encoding="utf-8-sig") as source:
        rows = index_alleles(csv.DictReader(source, delimiter="\t"), ILLUMINA_KEY)
    assert all(row["GENOME"] == "GRCh38" for row in rows.values())
    return member, rows


def protein_matches(symbol, annotation_accessions, accession_index):
    by_label = [
        protein for protein, _ in accession_index
        if symbol and protein["label"].casefold() == symbol.casefold()
    ]
    by_accession = [
        (protein, group_accessions & annotation_accessions)
        for protein, group_accessions in accession_index
        if group_accessions & annotation_accessions
    ]
    return by_label, by_accession


def genomic_position(key):
    chromosome = key[0].removeprefix("chr")
    number = int(chromosome) if chromosome.isdigit() else 23
    return number, chromosome, int(key[1]), key[2], key[3]


summary = []
inventory = []
shared_rows = []
evidence_rows = []
platform_rows = []
platform_evidence = []
sources = []
with ZipFile(ARCHIVE) as archive:
    for cell, ont_sample, illumina_sample, prefix, expected, expected_proteins in PAIRS:
        ont_files, ont = load_ont(ont_sample)
        illumina_file, illumina = load_illumina(archive, illumina_sample)
        protein_file, proteins, retained = proteomics(cell, prefix, expected_proteins)
        inventory.extend(proteins)
        keys = ont.keys() & illumina.keys()
        classes = Counter(ONT_CLASSES[ont[k]["Comparison_variant_type"]] for k in keys)
        assert (len(ont), len(illumina), classes["SNV"], classes["INDEL"]) == expected
        assert len(keys) == classes["SNV"] + classes["INDEL"]
        summary.append({
            "cell": cell,
            "ont": len(ont),
            "illumina": len(illumina),
            "shared": len(keys),
            "genes": len({ont[k]["VEP_Gene"] for k in keys}),
            "protein_groups": len(retained),
        })
        accession_index = [(p, accessions([p["group"]])) for p in retained]
        for key in sorted(ont.keys() | illumina.keys(), key=genomic_position):
            left, right = ont.get(key), illumina.get(key)
            if left and right:
                assert left["VEP_SYMBOL"] and left["VEP_SYMBOL"].casefold() == right["SYMBOL"].casefold()
                assert left["VEP_Gene"] and left["VEP_Gene"] == right["ENSEMBL_GENE_ID"]
                assert ONT_CLASSES[left["Comparison_variant_type"]] == ILLUMINA_CLASSES[right["VARIANT_KIND"]]

            if left:
                gene, gene_id = left["VEP_SYMBOL"], left["VEP_Gene"]
                variant_class = ONT_CLASSES[left["Comparison_variant_type"]]
            else:
                gene, gene_id = right["SYMBOL"], right["ENSEMBL_GENE_ID"]
                variant_class = PLATFORM_ILLUMINA_CLASSES[right["VARIANT_KIND"]]

            category = "Shared" if left and right else "ONT only" if left else "Illumina only"
            ont_uniprot = accessions(left[f"VEP_{k}"] for k in PROTEIN_KEYS) if left else set()
            illumina_uniprot = accessions(right[k] for k in PROTEIN_KEYS) if right else set()
            by_label, by_accession = protein_matches(gene, ont_uniprot | illumina_uniprot, accession_index)
            match_accessions = set().union(*(matched for _, matched in by_accession))
            row = [
                cell, gene, gene_id, key[0], int(key[1]), key[2], key[3],
                variant_class, left["VEP_HGVSp"] if left else "", right["HGVSp"] if right else "",
                len(by_label), len(by_accession), ";".join(sorted(match_accessions)),
                ";".join(sorted({p["label"] for p, _ in by_accession})),
                ";".join(sorted(ont_uniprot)), ";".join(sorted(illumina_uniprot)),
                ont_sample if left else "", illumina_sample if right else "",
            ]
            platform_rows.append([category, *row])
            if category == "Shared":
                shared_rows.append(row)

            # Keep each allele–group association once, including label-only matches.
            group_matches = {protein["group"]: (protein, hits) for protein, hits in by_accession}
            for protein in by_label:
                group_matches.setdefault(protein["group"], (protein, set()))
            label_groups = {protein["group"] for protein in by_label}
            for group_key, (group, accession_hits) in group_matches.items():
                label_match = group_key in label_groups
                matched_by = "Both" if label_match and accession_hits else "Gene label" if label_match else "Accession"
                allele = f"{key[0]}:{key[1]} {key[2]}>{key[3]}"
                evidence = [
                    cell, gene, (row[8] or row[9]).split(":")[-1], allele,
                    ";".join(sorted(accession_hits)), group["label"],
                    len(accessions([group_key])), *group["abundance"],
                    group["peptides"], group["unique"],
                ]
                platform_evidence.append([category, variant_class, matched_by, *evidence, group_key])
                if category == "Shared" and accession_hits:
                    evidence_rows.append(evidence)
        sources.extend([
            [cell, "ONT SNV", ont_files[0].name],
            [cell, "ONT indel", ont_files[1].name],
            [cell, "Illumina", f"{ARCHIVE.name} / {illumina_file}"],
            [cell, "Proteomics", protein_file.name],
        ])

path, proteins, retained = proteomics("hFOB 1.19", "Hfob", 133)
inventory.extend(proteins)
sources.append(["hFOB 1.19", "Proteomics comparator", path.name])
assert len(shared_rows) == 165 and sum(r["genes"] for r in summary) == 164
assert {p["group"] for p in inventory if p["retained"]}
coverage = Counter(p["group"] for p in inventory if p["retained"])
assert Counter(coverage.values()) == {1: 245, 2: 48, 3: 7, 5: 3}
assert sum(row[10] > 0 for row in shared_rows) == 0
assert len(evidence_rows) == sum(row[11] > 0 for row in shared_rows) == 1
assert evidence_rows[0][:6] == ["HOS", "TUBB8B", "p.Asn416Asp", "chr18:47479 T>C", "A6NNZ2", "TUBB"]
assert any(p["cell"] == "U2OS" and p["label"] == "H2AX" and p["retained"] for p in inventory)
assert not any(p["cell"] == "U2OS" and p["label"] == "PPM1D" and p["retained"] for p in inventory)
for cell in summary:
    counts = Counter(row[0] for row in platform_rows if row[1] == cell["cell"])
    assert counts == {
        "Shared": cell["shared"], "ONT only": cell["ont"] - cell["shared"],
        "Illumina only": cell["illumina"] - cell["shared"],
    }

Path("ch5_overlap_data.json").write_text(
    json.dumps(
        dict(summary=summary, inventory=inventory, alleles=shared_rows,
             evidence=evidence_rows, sources=sources, platform_alleles=platform_rows,
             platform_evidence=platform_evidence),
        allow_nan=False,
    ),
    encoding="utf-8",
)
print("Reproduced Chapter 3 exact allele counts and Chapter 4 protein group coverage.")
print(summary)
print(evidence_rows)
