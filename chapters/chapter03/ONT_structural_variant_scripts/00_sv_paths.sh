#!/usr/bin/env bash
# Shared paths for structural variant detection and filtering.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.5. The recorded Sniffles2 settings are retained.
# INPUT: Existing sample BAM, reference and software installations.
# OUTPUT: Shared variables and the required project directories.

# The sample identifier is supplied externally when another sample is processed.
SAMPLE="${SAMPLE:-MG63_P5}"
ONT="$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont"
VARIANTS="$ONT/variants"
LOGS="$ONT/logs"
QC="$ONT/qc/variants"

# These paths identify the installations used in the recorded workflow.
SNIFFLES="${SNIFFLES:-$HOME/anaconda3/envs/sniffles_env/bin/sniffles}"
SAMTOOLS="${SAMTOOLS:-$HOME/anaconda3/envs/bioinfo_env/bin/samtools}"
BCFTOOLS="${BCFTOOLS:-$HOME/miniconda3/envs/annotsv_env/bin/bcftools}"
PYTHON="${PYTHON:-$HOME/miniconda3/bin/python}"
REF="$HOME/data/GRCh38_no_alt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
BAM="$ONT/alignments/${SAMPLE}_ONT_GRCh38_sorted.bam"

# The original VCF and SNF are retained separately from the filtered copies.
VCF="$VARIANTS/${SAMPLE}_ONT_sniffles2.vcf.gz"
SNF="$VARIANTS/${SAMPLE}_ONT_sniffles2.snf"
PASS_VCF="$VARIANTS/${SAMPLE}_ONT_sniffles2_PASS.vcf"
GT_VCF="$VARIANTS/${SAMPLE}_ONT_sniffles2_GT.vcf"
RECORD_TABLE="$QC/${SAMPLE}_ONT_sniffles2_record_filters.tsv"
TYPE_SUMMARY="$QC/${SAMPLE}_ONT_sniffles2_SV_summary.tsv"
FILTER_SUMMARY="$QC/${SAMPLE}_ONT_sniffles2_filter_summary.tsv"
HEADER="$QC/${SAMPLE}_ONT_sniffles2_header.txt"
mkdir -p "$VARIANTS" "$LOGS" "$QC"
