# Chapter 3 Illumina workflow and source selection

## Sources and attribution

Two uploads extended the previously selected Manta scripts:

- `sr_hg38_wgs_pipeline_export_20261104_130350.tar.gz`: upstream Snakemake/GATK source export, dated 4 November 2026.
- `scripts.zip`: downstream preparation, filtering, configured analysis and plotting source copies, with run provenance identifying v4/v5 packages dated 11 September 2026.

The upstream Snakefile attributes Masood Zaka and records an hg38/WGS update and QOL revision prepared for Hannah Brown. Preserve the source attribution when citing or reusing it. The local exports do not identify a GitHub remote/commit. Their hashes identify the supplied copies; they do not recover an unknown upstream commit. The Snakefile contains an MIT licence declaration; a repository-wide licence has not been inferred for the other supplied work.

All selected source/configuration bytes were copied unchanged. Thirty files were added: 13 workflow scripts/helpers and 17 configurations/environment or sample input files. The three historical batch configurations and six input manifests were retained because they specify the batches containing the thesis samples. These are paths, read groups and sample assignments, with no experimental measurements. Two mixed batches also name H1975 or S_1145; inclusion preserves the original batch metadata and does not make those samples part of the osteosarcoma thesis. The separate A549-only configuration/manifests were excluded.

## Execution sequence

1. `sr_hg38_wgs_pipeline/Snakefile` includes `SCRIPTS/functions.py` and reads the base configuration plus the selected batch overlay. `run_batch.sh` loads `.env_paths.sh` and launches the workflow. QC, BWA alignment, duplicate marking and base recalibration precede tumour-only Mutect2 calling. Read-orientation and contamination information enter FilterMutectCalls; SelectVariants exports passing calls, and VEP annotates them.
2. The downstream v5 preparation wrapper calls `prepare_v4_inputs.ps1`. That script queries PASS VCF alleles with BCFtools in Docker, invokes `build_variant_table_v4.R` and pairs the prepared table with VEP annotations. Preparation is an input conversion step used by the filters, not an abandoned replicate-flattening utility.
3. `snvfiltering_v5_tumour_only_minimal.R` provides the supplied SNV-only analysis; `filtering_tumour_only_snv_indel_v4_production.R` provides the broader SNV/indel/MNV analysis. These are distinct analyses called by the recorded runner, not interchangeable duplicate filenames.
4. `run_configured_analysis.R`, launched by its PowerShell wrapper, coordinates preparation/filtering, selected gene-flag branches, metadata and UniProt mapping, MAF construction and plotting. Its two plotting helpers are included because they are called by the runner and their roles are described in the supplied thesis methods.
5. Manta remains a separate branch operating on the final indexed Illumina BAMs. It does not depend on ONT calls or replace the Mutect2 small-variant workflow.

The upstream source also retains paired and WES/panel branches. The supplied thesis configuration selects WGS and tumour-only calling, with no matched normal and no capture intervals. Retaining an unused branch inside an otherwise required source file does not imply that the branch was executed for the thesis. hFOB was an unrelated comparator, not a matched normal.

## Primary comparison and historical flag exclusion

The supplied `config.analysis.yaml` selects `historical_55_removed` for its osteosarcoma plotting branches. This is consistent with the in-house flag-excluded summaries/oncoplots described in the supplied thesis. It is not the final primary ONT–Illumina candidate selection, which retained eligible variants in those genes.

| Purpose | Source output / setting |
| --- | --- |
| Primary broader Illumina candidate table, flags retained | Alex `03_TumourOnlyCandidate_WGS_Filtered_Nonsyn.tsv` |
| Broader flag-exclusion sensitivity table | Alex `06_SensitivityOnly_Filtered_Nonsyn_FlagGenesExcluded.tsv` |
| SNV-only primary table, flags retained | Masood `03_TumourOnly_WGS_SNV_Filtered_Nonsyn.tsv` |
| SNV-only flag-exclusion sensitivity table | Masood `05_TumourOnly_WGS_SNV_Filtered_Nonsyn_FlagsRemoved.tsv` |
| Supplied configured osteosarcoma plots | `historical_55_removed` branch |

The filters generate retained and excluded branches before the configured runner selects its plotting branch. Preserve that distinction when selecting inputs for the final platform comparison. Alex output 05 contains other consequence classes; it is not its flag-excluded sensitivity table. No configuration was silently changed and no final candidate tables were regenerated during repository preparation. The exact downstream ONT–Illumina small-allele intersection was later recovered as Chapter 5 `prepare_chapter5_overlap.py`.

## Requirements and portability

The upstream `ENVS/` files specify BWA 0.7.17, GATK 4.6.2.0, VEP 116.0 and associated SAMtools/BCFtools, QC, Python and Conda requirements. The Snakefile requires Snakemake at least 9.23, which is stricter than the workflow environment's `>=9.0` declaration; satisfy the source check. References, population resources, VEP cache and original FASTQ/BAM/VCF inputs remain external. `functions.py` contains a Snakemake `wildcard_constraints` block and is an included workflow source, not a standalone Python command.

The recorded downstream environment was Windows console R 4.5.3, PowerShell 7 and Docker with `genomic-meta-liftover:2026-08-06-v3` for BCFtools. R imports include tidyverse, yaml and maftools; openxlsx is optional for spreadsheet export. The Docker image/build definition is not supplied. Software requirements in source are not evidence that every dependency version was locked.

The external downstream sample manifest is also not supplied. Its required columns are `pipeline_id`, `biological_name`, `include_downstream`, `identity_status`, `vcf_path` and `vep_path`. Supply the real manifest and input files before reuse; none was invented for this repository. Upstream sample manifests do not substitute for this downstream schema.

Absolute Linux and Windows paths are embedded in configurations and some scripts. In particular, the v5 preparation wrapper points to the v4 script by its original absolute path, and output guards enforce the original D: project tree or /mnt/nobackup locations. Configure a working copy consistently. Keeping the directory layout alone does not make this export directly executable on a new machine. Limit the configured runner to the five thesis IDs using its sample selection option; its original configuration also defines lung samples.

## Selection and checks

Excluded: three `before_*` backups, the empty `.Rhistory`, the later commented Masood duplicate, A549-only batch metadata and broad package-development/runbook documents. The commented Masood copy had identical non-comment, nonblank lines to the provenance-named source. References in old package READMEs to absent v4 plotting/organisation scripts were not converted into fabricated dependencies; the selected v5 runner's actual helper chain is included.

All 33 upstream checksum entries matched the supplied files, and all seven downstream run-provenance MD5 entries matched. The two new Bash files passed `bash -n`; all 11 new YAML files parsed. Python portions of the Snakemake helper parsed after excluding its DSL block. These checks do not constitute an R, PowerShell or Snakemake parse/dry-run, or a genomic rerun: R, PowerShell, Snakemake and required calling tools were unavailable in the review environment.
