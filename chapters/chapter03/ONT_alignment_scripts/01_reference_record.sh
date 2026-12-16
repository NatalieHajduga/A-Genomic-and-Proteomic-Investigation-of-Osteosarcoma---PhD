#!/usr/bin/env bash
# Documentation of the existing reference and installed software.
#
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
# for documenting Section 4.2.6.3, Reference genome and read alignment.
#
# INPUT: The GRCh38 no ALT FASTA and software installations.
# OUTPUT: Reference/software record and an inventory from an existing FASTA index.
# The commands retain the reference, minimap2 preset and sorting settings
# recorded for the completed MG63_P5 alignment.

# The configuration is read from the folder containing this script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_alignment_paths.sh"

# Errors stop processing, including a failure in either part of a pipeline.
set -euo pipefail

# The reference and executables must exist before their details are recorded.
[[ -s "$REF" ]] || { printf 'Reference missing or empty: %s\n' "$REF" >&2; exit 1; }
[[ -x "$MINIMAP2" ]] || { printf 'minimap2 executable not found.\n' >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { printf 'SAMtools executable not found.\n' >&2; exit 1; }

# The version outputs identify the software used by this reproduction.
MINIMAP2_VERSION="$("$MINIMAP2" --version)"
SAMTOOLS_VERSION="$("$SAMTOOLS" --version)"
[[ "$MINIMAP2_VERSION" == '2.31-r1302' ]] || { printf 'minimap2 2.31-r1302 was expected.\n' >&2; exit 1; }
[[ "$SAMTOOLS_VERSION" == 'samtools 1.21'* ]] || { printf 'SAMtools 1.21 was expected.\n' >&2; exit 1; }

# The reference path, file size, software versions and checksum are saved.
# The checksum identifies the exact FASTA bytes; it does not modify the reference.
RECORD="$QC/${SAMPLE}_ONT_reference_record.txt"
{
  printf 'Sample: %s\nReference: %s\n' "$SAMPLE" "$REF"
  ls -lh "$REF"
  printf '\nminimap2: %s\n%s\n' "$MINIMAP2_VERSION" "$SAMTOOLS_VERSION"
  printf '\nReference SHA-256 checksum:\n'
  sha256sum "$REF"
} > "$RECORD"
cat "$RECORD"

# An existing .fai index provides sequence names and lengths for documentation.
# This script does not create a FASTA index or a precomputed minimap2 .mmi index.
# Minimap2 builds its mapping index from the FASTA during the alignment command.
if [[ -s "${REF}.fai" ]]; then
  awk 'BEGIN { OFS="\t"; print "Sequence", "Length" } { print $1, $2 }' \
    "${REF}.fai" > "$QC/${SAMPLE}_ONT_reference_sequences.tsv"
  awk 'BEGIN { n=0; bases=0 } { n++; bases+=$2 } END { printf "Reference sequences: %d\nReference bases: %.0f\n", n, bases }' \
    "${REF}.fai"
else
  printf 'No existing FASTA index; sequence inventory was not generated.\n'
fi
