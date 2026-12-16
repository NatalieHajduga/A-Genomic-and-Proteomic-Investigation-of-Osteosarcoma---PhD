#!/usr/bin/env bash
# Shared paths for structural variant annotation.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.6. Its completed annotation is not rerun automatically.
# INPUT: Existing PASS VCF, software and locally installed annotation resources.
# OUTPUT: Shared variables and the required project directories.

SAMPLE="${SAMPLE:-MG63_P5}"
PACKAGE_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ONT="$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont"
LOGS="$ONT/logs"
QC="$ONT/qc/variants"
ANNOTATIONS="$ONT/annotations"
ENV_BIN="$HOME/miniconda3/envs/annotsv_env/bin"
ANNOTSV_BIN="$ENV_BIN/AnnotSV"
BEDTOOLS="$ENV_BIN/bedtools"
BCFTOOLS="$ENV_BIN/bcftools"
SAMTOOLS="$HOME/anaconda3/envs/bioinfo_env/bin/samtools"
PYTHON="${PYTHON:-$HOME/miniconda3/bin/python}"
ANNOTATION_DATA="$HOME/data/annotsv/AnnotSV_annotations"

# The original PASS VCF remains the source record of the calls.
PASS_VCF="$ONT/variants/${SAMPLE}_ONT_sniffles2_PASS.vcf"
ANNOTATION_INPUT="$ONT/variants/${SAMPLE}_ONT_sniffles2_PASS_AnnotSV_input.vcf"
INITIAL_TSV="$ANNOTATIONS/${SAMPLE}_ONT_sniffles2_PASS_AnnotSV.tsv"
CORRECTED_TSV="$ANNOTATIONS/${SAMPLE}_ONT_sniffles2_PASS_AnnotSV_corrected.tsv"
EXCLUSIONS="${CORRECTED_TSV%.tsv}.unannotated.tsv"
AUDIT="$LOGS/${SAMPLE}_ONT_AnnotSV_input_changes.tsv"
CHECK_PREFIX="$QC/${SAMPLE}_ONT_AnnotSV_check"

# Each sample requires its own reviewed correction plan; MG63 IDs are not reused.
PLAN="${CORRECTIONS_PLAN:-$PACKAGE_DIR/${SAMPLE}_AnnotSV_corrections.tsv}"
GC_FASTA="$ANNOTATION_DATA/Annotations_Human/BreakpointsAnnotations/GCcontent/GRCh38/GRCh38_chromFa.fasta"
GC_CHECK_INDEX="$QC/${SAMPLE}_ONT_AnnotSV_GC_reference_check.fai"
mkdir -p "$LOGS" "$QC" "$ANNOTATIONS"
