#!/usr/bin/env bash
# COMPARATOR PACKAGE 6.0: comparator annotation tables and descriptive summaries.
# Existing cancer scripts are not sourced or modified.
SAMPLE="${SAMPLE:-hFOB1.19_P3}"
PROJECT="${COMPARATOR_PROJECT:-$HOME/osteosarcoma_genomics}"
ONT="$PROJECT/samples/$SAMPLE/ont"
BCFTOOLS="${COMPARATOR_BCFTOOLS:-$HOME/miniconda3/envs/annotsv_env/bin/bcftools}"
PYTHON="${COMPARATOR_PYTHON:-$HOME/miniconda3/bin/python}"
REF="${COMPARATOR_REFERENCE:-$HOME/data/GRCh38_no_alt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna}"
FULL="${COMPARATOR_INPUT_VCF:-$ONT/variants/${SAMPLE}_ONT_clair3/merge_output.vcf.gz}"
WORK="${COMPARATOR_WORK_ROOT:-$ONT/variants/${SAMPLE}_ONT_clair3/comparator_quality_annotation}"
QC_STAGE="$WORK/02_comparator_qc"
NORM_STAGE="$WORK/03_comparator_normalisation_v2"
REFERENCE_AUDIT="${COMPARATOR_REFERENCE_AUDIT:-$ONT/qc/variants/comparator_reference_audit_v1/${SAMPLE}_comparator_reference_audit.json}"
REFERENCE_PLAN="${COMPARATOR_REFERENCE_PLAN:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/${SAMPLE}_comparator_reference_plan.tsv}"
EXPECTED_VERSION="${COMPARATOR_BCFTOOLS_VERSION:-1.24}"
export SAMPLE ONT BCFTOOLS PYTHON REF FULL WORK QC_STAGE NORM_STAGE EXPECTED_VERSION REFERENCE_AUDIT REFERENCE_PLAN
CATALOGUE_STAGE="${COMPARATOR_CATALOGUE_ROOT:-$WORK/03b_comparator_allele_catalogue_v3}"
DUPLICATE_PLAN="${COMPARATOR_DUPLICATE_PLAN:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/${SAMPLE}_comparator_duplicate_plan.tsv}"
export CATALOGUE_STAGE DUPLICATE_PLAN
CONDA="${COMPARATOR_CONDA:-$HOME/miniconda3/bin/conda}"
COMPARATOR_VEP_ENVIRONMENT="${COMPARATOR_VEP_ENVIRONMENT:-$HOME/miniconda3/envs/vep_env}"
CACHE="${COMPARATOR_VEP_CACHE:-$HOME/.vep}"
COMPARATOR_VEP_STAGE="${COMPARATOR_VEP_OUTPUT:-$ONT/annotations/${SAMPLE}_ONT_clair3_comparator_VEP_v4}"
# Task specific names avoid introducing implicit VEP_* configuration variables.
export CONDA CACHE COMPARATOR_VEP_ENVIRONMENT COMPARATOR_VEP_STAGE
COMPARATOR_TABLE_STAGE="${COMPARATOR_TABLE_OUTPUT:-$ONT/annotations/${SAMPLE}_ONT_clair3_comparator_tables_v5}"
export COMPARATOR_TABLE_STAGE
COMPARATOR_SUMMARY_STAGE="${COMPARATOR_SUMMARY_OUTPUT:-$ONT/annotations/${SAMPLE}_ONT_clair3_comparator_summaries_v6}"
export COMPARATOR_SUMMARY_STAGE
