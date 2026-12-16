#!/usr/bin/env bash
# Shared paths for reference records, alignment, BAM checks and indexing.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.3, Reference genome and read alignment.
#
# INPUT: Sample identifier and the existing project/reference/software folders.
# OUTPUT: Variables used by scripts 01 to 04.
# The commands retain the reference, minimap2 preset and sorting settings
# recorded for the completed MG63_P5 alignment.

# MG63_P5 is the default unless another project identifier is supplied.
SAMPLE="${SAMPLE:-MG63_P5}"
ONT="$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont"
LOGS="$ONT/logs"
ALIGNMENTS="$ONT/alignments"
QC="$ONT/qc/alignment"
SORT_TEMP="$ALIGNMENTS/sort_temp"

# The existing minimap2 and SAMtools installations are identified by their paths.
MINIMAP2="$HOME/miniconda3/envs/minimap2_env/bin/minimap2"
SAMTOOLS="$HOME/anaconda3/envs/bioinfo_env/bin/samtools"

# This is the same reference FASTA used in the recorded MG63_P5 command.
# No other reference, patch level or ALT-containing FASTA is substituted.
REF="$HOME/data/GRCh38_no_alt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"

# The complete Chopper-filtered FASTQ is the alignment input.
FILTERED="$ONT/reads/${SAMPLE}_ONT_filtered.fastq.gz"
ALIGNED="$ALIGNMENTS/${SAMPLE}_ONT_GRCh38_sorted.bam"
HEADER="$QC/${SAMPLE}_ONT_GRCh38_sorted_header.txt"
FLAGSTAT="$QC/${SAMPLE}_ONT_alignment_flagstat.txt"

# Missing folders are created; existing folders and inputs are retained.
mkdir -p "$LOGS" "$ALIGNMENTS" "$QC" "$SORT_TEMP"
