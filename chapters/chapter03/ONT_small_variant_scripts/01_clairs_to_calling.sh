#!/usr/bin/env bash
# Tumour-only small variant detection using ClairS-TO SS.
#
# WORKED EXAMPLE: MG63_P5 means MG-63 cells at passage 5. This sample is used
# here to illustrate the ONT small variant workflow described in the thesis.
# The commands are based on the completed MG63_P5 analysis. Comments and the
# shared paths file have been added so the steps can be followed more easily.
#
# INPUT: The aligned, indexed ONT BAM; GRCh38 FASTA/index; existing models and resources.
# OUTPUT: Complete SNV and INDEL VCF files and the caller log.
# Version used for the completed example: ClairS-TO 0.4.4.
#
# These scripts are for Bash on Linux. Opening them in Sublime Text does not
# run them. The completed MG63_P5 analysis does not need to be repeated.

# Read the shared paths from the folder containing this script.
# This lets each script find the configuration regardless of the current folder.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_paths.sh"

# MG63_P5 was run with VERDICT enabled; its tagging was automatically skipped.
# Keep this historical setting as the default for reproducing that run.
# For the remaining analyses, explicitly supply DISABLE_VERDICT=true.
# This option does not change model selection, PoN tagging or the other filters.
DISABLE_VERDICT="${DISABLE_VERDICT:-false}"
VERDICT_ARGS=()

case "$DISABLE_VERDICT" in
  false)
    # An empty array adds no option to the original MG63_P5 command.
    ;;
  true)
    # Add the agreed option for the remaining cell-line analyses.
    VERDICT_ARGS=(--disable_verdict)
    ;;
  *)
    printf 'DISABLE_VERDICT must be true or false.\n' >&2
    exit 1
    ;;
esac

# The caller resolves the other thresholds and population resources from its
# v0.4.4 defaults. Their recorded values and resource order are in README.md.
# Intermediate files are removed by the caller after completion.
# The main log is saved below; it contains progress messages and resolved settings.
# Avoid starting a second calling run in an existing output folder.
if [ -e "$OUTPUT" ]; then
  printf 'Existing caller output retained; calling not started: %s\n' "$OUTPUT"
else
  # Run the caller inside its existing Conda environment.
  # SS is selected explicitly. SSRS is not used by this script.
  # Four threads and the original haplotype-filtering setting are retained.
  "$CONDA" run --no-capture-output -p "$ENV" \
    "$ROOT/run_clairs_to" \
    --tumor_bam_fn "$BAM" \
    --ref_fn "$REF" \
    --output_dir "$OUTPUT" \
    --threads 4 \
    --platform ont_r10_dorado_sup_5khz_ss \
    --sample_name "$SAMPLE" \
    --conda_prefix "$ENV" \
    --samtools "$ENV/bin/samtools" \
    --allele_counter_dir "$HOME/miniconda3/envs/allelecount_env" \
    --cna_resource_dir "$ENV/bin/clairs-to_cna_data/reference_files" \
    --snv_output_prefix "${SAMPLE}_ONT_clairs_to_SNV" \
    --indel_output_prefix "${SAMPLE}_ONT_clairs_to_INDEL" \
    --haplotype_filtering_chunk_mode True \
    --remove_intermediate_dir \
    "${VERDICT_ARGS[@]}" \
    > "$ONT/logs/${SAMPLE}_ONT_clairs_to_reproduction.log" 2>&1
  # Save the return code immediately: 0 means the command completed successfully.
  STATUS=$?
  printf 'ClairS-TO exit code: %s\n' "$STATUS"
  exit "$STATUS"
fi

