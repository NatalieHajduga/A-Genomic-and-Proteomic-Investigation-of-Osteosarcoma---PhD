#!/usr/bin/env bash
# Shared paths for alignment statistics and coverage assessment.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.4, Alignment quality and coverage assessment.
#
# INPUT: Sample identifier and the existing BAM/software installations.
# OUTPUT: Paths used by scripts 01 to 04.
# The scripts retain the recorded MAPQ thresholds, flag mask and mosdepth settings.

# MG63_P5 is the default unless a different project identifier is supplied.
SAMPLE="${SAMPLE:-MG63_P5}"
ONT="$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont"
QC="$ONT/qc/alignment"
LOGS="$ONT/logs"
ALIGNED="$ONT/alignments/${SAMPLE}_ONT_GRCh38_sorted.bam"

# These are the existing installations used for the recorded workflow.
SAMTOOLS="$HOME/anaconda3/envs/bioinfo_env/bin/samtools"
MOSDEPTH="$HOME/miniconda3/envs/mosdepth_env/bin/mosdepth"
PYTHON="$HOME/miniconda3/bin/python"

# This flagstat filename also appears in the alignment script package.
FLAGSTAT="$QC/${SAMPLE}_ONT_alignment_flagstat.txt"
COVERAGE0="$QC/${SAMPLE}_ONT_coverage_MAPQ0.tsv"
COVERAGE20="$QC/${SAMPLE}_ONT_coverage_MAPQ20.tsv"

# The prefix matches the completed MG63_P5 mosdepth analysis.
PREFIX="$QC/${SAMPLE}_ONT_depth_MAPQ20"
SUMMARY="${PREFIX}.mosdepth.summary.txt"
THRESHOLDS="${PREFIX}.thresholds.bed.gz"

# The recorded settings exclude unmapped, secondary, QC-failed and duplicate flags.
# Supplementary alignments are not excluded by the value 1796.
EXCLUDE_FLAGS=1796

# Missing output folders are created; the BAM and its index are left unchanged.
mkdir -p "$QC" "$LOGS"
export SAMPLE QC COVERAGE0 COVERAGE20 SUMMARY THRESHOLDS
