#!/usr/bin/env bash
# Check the complete outputs and save PASS records.
#
# WORKED EXAMPLE: MG63_P5 means MG-63 cells at passage 5. This sample is used
# here to illustrate the ONT small variant workflow described in the thesis.
# The commands are based on the completed MG63_P5 analysis. Comments and the
# shared paths file have been added so the steps can be followed more easily.
#
# INPUT: Complete ClairS-TO SNV and INDEL VCF.gz files.
# OUTPUT: Statistics, FILTER counts and separate indexed PASS VCF.gz files.
# Full caller outputs are retained. No new variant-quality threshold is applied.
#
# These scripts are for Bash on Linux. Opening them in Sublime Text does not
# run them. The completed MG63_P5 analysis does not need to be repeated.

# Read the shared paths from the folder containing this script.
# This lets each script find the configuration regardless of the current folder.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_paths.sh"

# A failed file check skips that file. Read the terminal messages before moving
# to the next stage; do not treat a skipped file as successfully processed.
# Apply the same checks to the separate SNV and INDEL files.
for TYPE in SNV INDEL; do
  # FULL is the complete caller output; PASS will contain only passing records.
  FULL="$OUTPUT/${SAMPLE}_ONT_clairs_to_${TYPE}.vcf.gz"
  PASS="$OUTPUT/${SAMPLE}_ONT_clairs_to_${TYPE}_PASS.vcf.gz"
  printf '\nChecking %s\n' "$TYPE"
  # Read the compressed file to check that its compressed data are intact.
  if ! gzip -t "$FULL"; then continue; fi
  # Save a summary of the variants in the complete output.
  if ! "$BCFTOOLS" stats "$FULL" \
    > "$QC/${SAMPLE}_ONT_clairs_to_${TYPE}_stats.txt"; then continue; fi
  # Print the sample identifier recorded in the VCF header.
  "$BCFTOOLS" query -l "$FULL"
  # Count each complete FILTER label. Combined labels remain combined.
  "$BCFTOOLS" query -f '%FILTER\n' "$FULL" | sort | uniq -c \
    > "$QC/${SAMPLE}_ONT_clairs_to_${TYPE}_filter_counts.txt"
  # Display the caller definitions for its FILTER labels.
  "$BCFTOOLS" view -h "$FULL" | awk '/^##FILTER=/'
  # Save records whose FILTER is PASS; keep the complete input file unchanged.
  # Reuse an existing PASS file instead of overwriting it.
  if [ ! -e "$PASS" ]; then
    if ! "$BCFTOOLS" view -f PASS -Oz -o "$PASS" "$FULL"; then continue; fi
  fi
  # Create a tabix index if it is missing, allowing access by genomic location.
  if [ ! -e "${PASS}.tbi" ]; then
    if ! "$BCFTOOLS" index -t "$PASS"; then continue; fi
  fi
  # Print the number of records stored in the indexed PASS file.
  printf '%s PASS records: ' "$TYPE"
  "$BCFTOOLS" index -n "$PASS"
done

