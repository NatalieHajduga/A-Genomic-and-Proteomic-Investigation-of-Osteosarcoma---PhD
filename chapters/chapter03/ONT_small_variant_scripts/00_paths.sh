#!/usr/bin/env bash
# Shared paths for ONT small variant analysis.
#
# WORKED EXAMPLE: MG63_P5 means MG-63 cells at passage 5. This sample is used
# here to illustrate the ONT small variant workflow described in the thesis.
# The commands are based on the completed MG63_P5 analysis. Comments and the
# shared paths file have been added so the steps can be followed more easily.
#
# INPUT: Sample identifier and the existing project/software folders.
# OUTPUT: Variables used by scripts 01 to 07.
# This file is sourced by the other scripts; it does not perform variant calling.
#
# These scripts are for Bash on Linux. Opening them in Sublime Text does not
# run them. The completed MG63_P5 analysis does not need to be repeated.

# Report an error if either part of a command connected by a pipe fails.
set -o pipefail
# Use MG63_P5 unless a sample identifier was supplied before running the script.
SAMPLE="${SAMPLE:-MG63_P5}"
# Find the sample folder within the project.
ONT="$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont"
# Locate ClairS-TO and the existing software environments.
ROOT="$HOME/ClairS-TO"
ENV="$HOME/miniconda3/envs/clairs-to"
CONDA="$HOME/miniconda3/bin/conda"
BCFTOOLS="$HOME/miniconda3/envs/annotsv_env/bin/bcftools"
PYTHON="$ENV/bin/python"
# Use the same GRCh38 FASTA that was used for read alignment.
REF="$HOME/data/GRCh38_no_alt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
# Use the coordinate-sorted ONT BAM and its existing index.
BAM="$ONT/alignments/${SAMPLE}_ONT_GRCh38_sorted.bam"
# Keep calling outputs, quality summaries and annotations in separate folders.
OUTPUT="$ONT/variants/${SAMPLE}_ONT_clairs_to"
QC="$ONT/qc/variants"
ANNOTATIONS="$ONT/annotations"
# Create any missing folders. Existing folders are left in place.
mkdir -p "$QC" "$ANNOTATIONS" "$ONT/logs"

# Make these two variables available to the Python code inside later scripts.
export SAMPLE ONT

