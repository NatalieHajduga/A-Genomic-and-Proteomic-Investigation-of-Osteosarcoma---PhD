#!/usr/bin/env bash
# Annotate small variants using Ensembl VEP.
#
# WORKED EXAMPLE: MG63_P5 means MG-63 cells at passage 5. This sample is used
# here to illustrate the ONT small variant workflow described in the thesis.
# The commands are based on the completed MG63_P5 analysis. Comments and the
# shared paths file have been added so the steps can be followed more easily.
#
# INPUT: Normalised PASS VCFs; installed human GRCh38 VEP cache, release 116.
# OUTPUT: Annotated indexed VCFs, HTML reports, run logs and any warning files.
# VEP version: 116.0. Coding and non-coding annotations are retained.
#
# These scripts are for Bash on Linux. Opening them in Sublime Text does not
# run them. The completed MG63_P5 analysis does not need to be repeated.

# Read the shared paths from the folder containing this script.
# This lets each script find the configuration regardless of the current folder.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_paths.sh"

# Annotate the two variant types separately.
for TYPE in SNV INDEL; do
  INPUT="$OUTPUT/${SAMPLE}_ONT_clairs_to_${TYPE}_PASS_normalised.vcf.gz"
  ANNOTATED="$ANNOTATIONS/${SAMPLE}_ONT_clairs_to_${TYPE}_PASS_VEP.vcf.gz"
  # Do not overwrite an existing annotated VCF.
  if [ ! -e "$ANNOTATED" ]; then
    # Use the local VEP 116 environment, GRCh38 cache and original reference.
    # Offline mode reads the installed cache rather than querying a live database.
    # --everything enables the available annotation categories.
    # --check_existing adds known-variant annotations from the cache.
    # --flag_pick_allele marks a preferred annotation but retains all the others.
    # Four worker processes are used; reports and warnings are saved separately.
    "$CONDA" run --no-capture-output -p "$HOME/miniconda3/envs/vep_env" \
      vep --input_file "$INPUT" --output_file "$ANNOTATED" \
      --format vcf --vcf --compress_output bgzip \
      --cache --offline --dir_cache "$HOME/.vep" \
      --cache_version 116 --assembly GRCh38 --species homo_sapiens \
      --fasta "$REF" --fork 4 --everything --check_existing \
      --flag_pick_allele \
      --stats_file "$QC/${SAMPLE}_ONT_clairs_to_${TYPE}_VEP_summary.html" \
      --warning_file "$ONT/logs/${SAMPLE}_ONT_clairs_to_${TYPE}_VEP_warnings.log" \
      --no_progress \
      > "$ONT/logs/${SAMPLE}_ONT_clairs_to_${TYPE}_VEP_reproduction.log" 2>&1
    # Check whether VEP finished successfully before indexing the output.
    STATUS=$?
    printf '%s VEP exit code: %s\n' "$TYPE" "$STATUS"
    if [ "$STATUS" -ne 0 ]; then continue; fi
  fi
  # Index the annotated VCF if its index does not already exist.
  if [ ! -e "${ANNOTATED}.tbi" ]; then
    if ! "$BCFTOOLS" index -t "$ANNOTATED"; then continue; fi
  fi
  # The count should equal the normalised PASS count for this variant type.
  printf '%s annotated records: ' "$TYPE"
  "$BCFTOOLS" index -n "$ANNOTATED"
done

