#!/usr/bin/env bash
# Shared Linux paths for basecalled BAM checks and FASTQ generation.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for describing basecalling and FASTQ generation in the thesis.
# The comments describe the purpose and operation of each step in third person.
#
# INPUT: Sample identifier and the existing project/software folders.
# OUTPUT: Variables used by scripts 02 to 04.
#
# This script is intended for Bash on Linux. The completed MG63_P5 analysis
# remains the recorded run; these files document its processing steps.

# MG63_P5 is the default unless another identifier is supplied.
SAMPLE="${SAMPLE:-MG63_P5}"

# The BAM and FASTQ are kept in the reads folder for the selected sample.
ONT="$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont"
READS="$ONT/reads"
LOGS="$ONT/logs"

# The existing SAMtools installation was version 1.21 in the recorded workflow.
SAMTOOLS="$HOME/anaconda3/envs/bioinfo_env/bin/samtools"

# The BAM was transferred from Windows and renamed to the project naming scheme.
BAM="${BAM:-$READS/${SAMPLE}_ONT_basecalled.bam}"
FASTQ="$READS/${SAMPLE}_ONT_basecalled.fastq.gz"

# The outputs from the BAM checks are named explicitly.
HEADER="$READS/${SAMPLE}_ONT_basecalled_header.txt"
READ_SUMMARY="$READS/${SAMPLE}_ONT_basecalled_read_summary.txt"

# This is an adjustable compression-thread setting, not a read-quality threshold.
# The supplied archived conversion script used a variable for this setting;
# its resolved historical value was not present in the supplied BAM header/logs.
# Four threads are the example execution setting in this reproduction.
SAMTOOLS_THREADS="${SAMTOOLS_THREADS:-4}"

# Missing folders are created; existing folders are retained.
mkdir -p "$READS" "$LOGS"
