#!/usr/bin/env bash
# Shared paths for NanoPlot assessment and Chopper filtering.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.2, Read quality assessment and filtering.
#
# INPUT: Sample identifier, existing FASTQs and software installations.
# OUTPUT: Paths used by scripts 01 to 04.
# The scripts reproduce the recorded quality and length thresholds.
# The completed MG63_P5 analysis remains the recorded run.

# MG63_P5 is the default unless another sample identifier is supplied.
SAMPLE="${SAMPLE:-MG63_P5}"
ONT="$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont"
READS="$ONT/reads"
LOGS="$ONT/logs"

# These paths identify the existing NanoPlot environment and Chopper executable.
CONDA="$HOME/miniconda3/bin/conda"
NANOPLOT_ENV="$HOME/miniconda3/envs/nanoplot_env"
CHOPPER="$HOME/anaconda3/bin/chopper"
PYTHON="$NANOPLOT_ENV/bin/python"

# The unfiltered path can be supplied externally if the FASTQ has been archived.
# The filtered FASTQ remains a separate file; the unfiltered input is not replaced.
UNFILTERED="${UNFILTERED:-$READS/${SAMPLE}_ONT_basecalled.fastq.gz}"
FILTERED="$READS/${SAMPLE}_ONT_filtered.fastq.gz"

# Separate directories and prefixes identify the two NanoPlot assessments.
UNFILTERED_QC="$ONT/qc/unfiltered_reads"
FILTERED_QC="$ONT/qc/filtered_reads"
UNFILTERED_PREFIX="${SAMPLE}_ONT_unfiltered_"
FILTERED_PREFIX="${SAMPLE}_ONT_filtered_"

# NanoStats.txt contains statistics for the complete FASTQ supplied to NanoPlot.
# NanoStats_post_filtering.txt describes NanoPlot's internally processed subset
# and is not the source for the genome-wide input/read-retention comparison.
UNFILTERED_STATS="$UNFILTERED_QC/${UNFILTERED_PREFIX}NanoStats.txt"
FILTERED_STATS="$FILTERED_QC/${FILTERED_PREFIX}NanoStats.txt"

# The original quality and length thresholds are fixed explicitly in script 02.
# Four threads are an execution setting for this reconstruction. The full
# historical thread configuration was not included in the supplied report.
THREADS=4

# Missing project folders are created; existing folders are retained.
mkdir -p "$READS" "$LOGS" "$ONT/qc"

# The paths required by the embedded summary script are exported to Python.
export SAMPLE ONT UNFILTERED_STATS FILTERED_STATS
