#!/usr/bin/env bash
# Normalise the PASS variants against GRCh38.
#
# WORKED EXAMPLE: MG63_P5 means MG-63 cells at passage 5. This sample is used
# here to illustrate the ONT small variant workflow described in the thesis.
# The commands are based on the completed MG63_P5 analysis. Comments and the
# shared paths file have been added so the steps can be followed more easily.
#
# INPUT: PASS SNV and INDEL VCF files; original GRCh38 FASTA.
# OUTPUT: Normalised, sorted and indexed VCF files; normalisation logs.
# Normalisation changes representation where needed; it does not confirm somatic origin.
#
# These scripts are for Bash on Linux. Opening them in Sublime Text does not
# run them. The completed MG63_P5 analysis does not need to be repeated.

# Read the shared paths from the folder containing this script.
# This lets each script find the configuration regardless of the current folder.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_paths.sh"

# Process SNVs and INDELs separately.
for TYPE in SNV INDEL; do
  PASS="$OUTPUT/${SAMPLE}_ONT_clairs_to_${TYPE}_PASS.vcf.gz"
  NORMALISED="$OUTPUT/${SAMPLE}_ONT_clairs_to_${TYPE}_PASS_normalised.vcf.gz"
  # Reuse an existing normalised output instead of overwriting it.
  if [ ! -e "$NORMALISED" ]; then
    # Check REF against the original FASTA and stop on a mismatch (-c e).
    # Left-align and normalise representations without applying a new filter.
    # ORIGINAL_VARIANT records the earlier representation when one changes.
    # Pass uncompressed BCF directly to sorting to avoid a large intermediate file.
    "$BCFTOOLS" norm -f "$REF" -c e \
      --old-rec-tag ORIGINAL_VARIANT -Ou "$PASS" \
      2> "$ONT/logs/${SAMPLE}_ONT_clairs_to_${TYPE}_normalisation.log" |
    # Sort the normalised records and write a compressed VCF.
    "$BCFTOOLS" sort -m 512M -Oz -o "$NORMALISED" \
      2> "$ONT/logs/${SAMPLE}_ONT_clairs_to_${TYPE}_normalisation_sort.log"
    # pipefail makes this status include a failure in normalisation or sorting.
    STATUS=$?
    printf '%s normalisation exit code: %s\n' "$TYPE" "$STATUS"
    if [ "$STATUS" -ne 0 ]; then continue; fi
  fi
  # Create the index if it is missing.
  if [ ! -e "${NORMALISED}.tbi" ]; then
    if ! "$BCFTOOLS" index -t "$NORMALISED"; then continue; fi
  fi
  # Compare this count with the PASS count printed by script 02.
  printf '%s normalised records: ' "$TYPE"
  "$BCFTOOLS" index -n "$NORMALISED"
done

