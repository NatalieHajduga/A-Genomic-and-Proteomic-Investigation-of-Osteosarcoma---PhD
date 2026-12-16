import os
import re
import pandas as pd


# ---------------------------------------------------------------------
# Small validation helpers
# ---------------------------------------------------------------------

_SAFE_ID_RE = re.compile(r"^[A-Za-z0-9._-]+$")


def _read_tsv(path, required_columns):
    path = str(path)
    if not os.path.exists(path):
        raise FileNotFoundError(f"Input table not found: {path}")

    df = pd.read_table(path, dtype=str, keep_default_na=False).fillna("")
    missing = [column for column in required_columns if column not in df.columns]
    if missing:
        raise ValueError(f"{path} is missing required columns: {missing}")

    if df.empty:
        raise ValueError(f"Input table contains no data rows: {path}")

    return df


def _require_existing_file(path, label):
    if not path:
        raise ValueError(f"No path was configured for {label}")
    if not os.path.isfile(path):
        raise FileNotFoundError(f"{label} file not found: {path}")


def _require_safe_identifier(value, label):
    if not value or not _SAFE_ID_RE.fullmatch(str(value)):
        raise ValueError(
            f"Unsafe {label} identifier '{value}'. Use only letters, numbers, "
            "periods, underscores and hyphens."
        )


def _parse_read_group(rg):
    """Parse a literal @RG\tID:... string from the TSV."""
    fields = str(rg).replace("\\t", "\t").split("\t")
    if not fields or fields[0] != "@RG":
        raise ValueError(f"Read group must begin with @RG: {rg}")

    parsed = {}
    for field in fields[1:]:
        if ":" not in field:
            continue
        key, value = field.split(":", 1)
        parsed[key] = value
    return parsed


# ---------------------------------------------------------------------
# Configuration validation
# ---------------------------------------------------------------------

selected_sequencing_modes = [
    mode
    for mode in ("WES", "WGS", "PANEL")
    if config["SEQUENCING"].get(mode, False)
]
if len(selected_sequencing_modes) != 1:
    raise ValueError(
        "Exactly one of SEQUENCING.WES, SEQUENCING.WGS, or "
        "SEQUENCING.PANEL must be true."
    )

if not config.get("GOPIPELINE", {}).get("FASTQ", False):
    raise ValueError(
        "This Snakefile currently expects GOPIPELINE.FASTQ: true. "
        "Existing-BAM input mode has not been enabled."
    )

for key in (
    "REF",
    "DBSNP",
    "KNOWN_INDELS",
    "MILLS_1KG_GOLD",
    "AF_ONLY_GNOMAD",
    "COMMON_SITES",
):
    _require_existing_file(config.get(key), key)

if config.get("MUTECT2", {}).get("USE_PON", False):
    _require_existing_file(config.get("MUTECT_PON"), "MUTECT_PON")

if not os.path.isdir(config.get("VEP_DATA", "")):
    raise FileNotFoundError(
        f"VEP cache directory not found: {config.get('VEP_DATA')}"
    )

if not str(config.get("TMPDIR", "")).startswith("/mnt/nobackup/"):
    raise ValueError(
        "TMPDIR must point under /mnt/nobackup on bob; configured value: "
        f"{config.get('TMPDIR')}"
    )

if selected_sequencing_modes[0] in ("WES", "PANEL"):
    _require_existing_file(config.get("INTERVALS"), "INTERVALS")
    _require_existing_file(config.get("T_INTERVALS"), "T_INTERVALS")
    _require_existing_file(config.get("B_INTERVALS"), "B_INTERVALS")


# ---------------------------------------------------------------------
# Input-table loading and validation
# ---------------------------------------------------------------------

MASTER_LIST = _read_tsv(
    config["MASTER_LIST"],
    required_columns=["sample", "runID", "fastq1", "fastq2", "rg"],
)

MUTECT_LIST = _read_tsv(
    config["MUTECT_LIST"],
    required_columns=["normal", "tumour"],
)

# Whitespace around identifiers and paths is almost always accidental.
for column in ("sample", "runID", "fastq1", "fastq2", "rg"):
    MASTER_LIST[column] = MASTER_LIST[column].astype(str).str.strip()
for column in ("normal", "tumour"):
    MUTECT_LIST[column] = MUTECT_LIST[column].astype(str).str.strip()

# Fail early for unsafe output identifiers, missing FASTQs, duplicated lanes,
# duplicated read-group IDs or read groups that do not match the sample column.
for sample in MASTER_LIST["sample"].unique():
    _require_safe_identifier(sample, "sample")
for run_id in MASTER_LIST["runID"].unique():
    _require_safe_identifier(run_id, "runID")

if MASTER_LIST.duplicated(["sample", "runID"], keep=False).any():
    duplicate_ids = (
        MASTER_LIST.loc[
            MASTER_LIST.duplicated(["sample", "runID"], keep=False),
            ["sample", "runID"],
        ]
        .drop_duplicates()
        .astype(str)
        .agg("/".join, axis=1)
        .tolist()
    )
    raise ValueError(
        "MASTER_LIST contains duplicate sample/runID combinations: "
        + ", ".join(duplicate_ids)
    )

all_fastqs = []
read_group_ids = {}
for row in MASTER_LIST.itertuples(index=False):
    if row.fastq1 == row.fastq2:
        raise ValueError(
            f"R1 and R2 are the same file for {row.sample}/{row.runID}: "
            f"{row.fastq1}"
        )

    for label, fastq in (("R1", row.fastq1), ("R2", row.fastq2)):
        _require_existing_file(fastq, f"{row.sample}/{row.runID} {label}")
        all_fastqs.append(fastq)

    if "'" in row.rg:
        raise ValueError(
            f"Read group contains a single quote for {row.sample}/{row.runID}; "
            "this is not supported by the shell quoting used here."
        )

    parsed_rg = _parse_read_group(row.rg)
    for required_tag in ("ID", "SM", "PL"):
        if not parsed_rg.get(required_tag):
            raise ValueError(
                f"Read group for {row.sample}/{row.runID} lacks {required_tag}: "
                f"{row.rg}"
            )

    if parsed_rg["SM"] != row.sample:
        raise ValueError(
            f"Read-group SM '{parsed_rg['SM']}' does not match sample "
            f"'{row.sample}' for run {row.runID}."
        )

    if parsed_rg["ID"] in read_group_ids:
        previous = read_group_ids[parsed_rg["ID"]]
        raise ValueError(
            f"Duplicate read-group ID '{parsed_rg['ID']}' in "
            f"{previous} and {row.sample}/{row.runID}."
        )
    read_group_ids[parsed_rg["ID"]] = f"{row.sample}/{row.runID}"

if len(all_fastqs) != len(set(all_fastqs)):
    duplicated_fastqs = sorted(
        path for path in set(all_fastqs) if all_fastqs.count(path) > 1
    )
    raise ValueError(
        "One or more FASTQ paths are reused in MASTER_LIST: "
        + ", ".join(duplicated_fastqs)
    )

# Set a multi-index for lane-level FASTQ lookup.
MASTER_LIST = MASTER_LIST.set_index(["sample", "runID"], drop=False)
MASTER_LIST.index = MASTER_LIST.index.set_levels(
    [level.astype(str) for level in MASTER_LIST.index.levels]
)

SAMPLES = sorted(MASTER_LIST["sample"].unique().tolist())

# Paired rows have both normal and tumour populated.
paired_mask = (
    (MUTECT_LIST["normal"] != "")
    & (MUTECT_LIST["tumour"] != "")
)
MT2_Paired = MUTECT_LIST.loc[paired_mask, ["normal", "tumour"]].copy()

if MT2_Paired.duplicated(["normal", "tumour"], keep=False).any():
    raise ValueError("MUTECT_LIST contains duplicate normal/tumour pairs.")

if not MT2_Paired.empty:
    MT2_Paired = MT2_Paired.set_index(["normal", "tumour"], drop=False)
    MT2_Paired.index = MT2_Paired.index.set_levels(
        [level.astype(str) for level in MT2_Paired.index.levels]
    )
else:
    MT2_Paired = pd.DataFrame(columns=["normal", "tumour"])
    MT2_Paired.index = pd.MultiIndex.from_tuples(
        [], names=["normal", "tumour"]
    )

# Tumour-only rows are specifically rows with a blank normal and a tumour.
tumour_only_mask = (
    (MUTECT_LIST["normal"] == "")
    & (MUTECT_LIST["tumour"] != "")
)
MT2_TumourOnly = sorted(
    MUTECT_LIST.loc[tumour_only_mask, "tumour"].unique().tolist()
)

sample_set = set(SAMPLES)
variant_tumours = sorted(
    set(MT2_TumourOnly)
    | set(MT2_Paired["tumour"].tolist())
)
variant_normals = sorted(set(MT2_Paired["normal"].tolist()))

missing_tumours = sorted(set(variant_tumours) - sample_set)
if missing_tumours:
    raise ValueError(
        "Tumour sample(s) in MUTECT_LIST are absent from MASTER_LIST: "
        + ", ".join(missing_tumours)
    )

missing_normals = sorted(set(variant_normals) - sample_set)
if missing_normals:
    raise ValueError(
        "Normal sample(s) in MUTECT_LIST are absent from MASTER_LIST: "
        + ", ".join(missing_normals)
    )

if config["MUTECT2"].get("TumourOnly", False) and not MT2_TumourOnly:
    raise ValueError(
        "MUTECT2.TumourOnly is true, but MUTECT_LIST contains no row with "
        "a blank normal and a non-empty tumour."
    )

if config["MUTECT2"].get("Paired", False) and MT2_Paired.empty:
    raise ValueError(
        "MUTECT2.Paired is true, but MUTECT_LIST contains no complete "
        "normal/tumour row."
    )

SAMPLE_RE = "|".join(re.escape(value) for value in SAMPLES) if SAMPLES else "a^"
NORMAL_RE = (
    "|".join(re.escape(value) for value in variant_normals)
    if variant_normals
    else "a^"
)
TUMOUR_RE = (
    "|".join(re.escape(value) for value in variant_tumours)
    if variant_tumours
    else "a^"
)
RUN_RE = (
    "|".join(re.escape(value) for value in MASTER_LIST["runID"].unique())
    if len(MASTER_LIST)
    else "a^"
)

wildcard_constraints:
    sample = SAMPLE_RE,
    normal = NORMAL_RE,
    tumour = TUMOUR_RE,
    runID = RUN_RE


# ---------------------------------------------------------------------
# Conditional command arguments
# ---------------------------------------------------------------------

def gatk_interval_args(wildcards=None):
    """Return interval arguments only for WES/panel mode."""
    if config["SEQUENCING"].get("WGS", False):
        return ""

    intervals = config.get("INTERVALS")
    padding = int(config.get("PADDING", 0))
    return f"-L {intervals} --interval-padding {padding}"


def mutect_pon_args(wildcards=None):
    """Return the Mutect2 PoN argument only when enabled."""
    if not config["MUTECT2"].get("USE_PON", False):
        return ""
    return f"--panel-of-normals {config['MUTECT_PON']}"


def is_wgs(wildcards=None):
    return bool(config["SEQUENCING"].get("WGS", False))


# ---------------------------------------------------------------------
# Rule input / parameter functions
# ---------------------------------------------------------------------

def bwa_input(wildcards):
    row = MASTER_LIST.loc[(wildcards.sample, wildcards.runID)]
    return {"R1": row["fastq1"], "R2": row["fastq2"]}


def bwa_readgroup(wildcards):
    rg = MASTER_LIST.loc[(wildcards.sample, wildcards.runID), "rg"]
    return f"-R '{rg}'"


def sample_runs(sample):
    return MASTER_LIST.loc[
        MASTER_LIST["sample"] == sample, "runID"
    ].tolist()


def mergebam_input(wildcards):
    return expand(
        "SamToSortedBam/{sample}.{runID}.bam",
        sample=wildcards.sample,
        runID=sample_runs(wildcards.sample),
    )


def lane_multiqc_inputs(wildcards):
    files = []
    for run_id in sample_runs(wildcards.sample):
        files.extend(
            [
                f"QC/FASTQ/{wildcards.sample}/{run_id}.R1_fastqc.zip",
                f"QC/FASTQ/{wildcards.sample}/{run_id}.R2_fastqc.zip",
                f"QC/LANE_FLAGSTAT/{wildcards.sample}/{run_id}.flagstat",
            ]
        )
    return files


def sample_bam_multiqc_inputs(wildcards):
    files = [
        f"QC/BAMQC/{wildcards.sample}.dedup.recalibrated_fastqc.zip",
        f"QC/SAMTOOLSFLAGSTAT/{wildcards.sample}.dedup.recalibrated.flagstat",
        f"MarkDuplicates/{wildcards.sample}.MD.metrics.txt",
    ]

    if is_wgs():
        files.append(f"QC/WgsMetrics/{wildcards.sample}.wgs_metrics.txt")
    else:
        files.append(
            f"QC/HsMetrics/{wildcards.sample}.dedup.recalibrated.hs_metrics.txt"
        )
    return files


def mutect_paired_inputs(wildcards):
    row = MT2_Paired.loc[(wildcards.normal, wildcards.tumour)]
    return {
        "NORMAL": f"BQSR_sample_lvl/{row.normal}.dedup.recalibrated.bam",
        "TUMOUR": f"BQSR_sample_lvl/{row.tumour}.dedup.recalibrated.bam",
    }


def mutect_tumour_only_inputs(wildcards):
    return {
        "TUMOUR": f"BQSR_sample_lvl/{wildcards.tumour}.dedup.recalibrated.bam"
    }
