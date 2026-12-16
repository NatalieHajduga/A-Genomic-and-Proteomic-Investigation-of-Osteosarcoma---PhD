#!/usr/bin/env bash
# Record supporting software versions and model checksums.
#
# WORKED EXAMPLE: MG63_P5 means MG-63 cells at passage 5. This sample is used
# here to illustrate the ONT small variant workflow described in the thesis.
# The commands are based on the completed MG63_P5 analysis. Comments and the
# shared paths file have been added so the steps can be followed more easily.
#
# INPUT: Installed software, VEP cache information and SS model files.
# OUTPUT: Version/cache/checksum information printed to the terminal.
# These supporting records are not additional variant calling or filtering steps.
#
# These scripts are for Bash on Linux. Opening them in Sublime Text does not
# run them. The completed MG63_P5 analysis does not need to be repeated.

# Read the shared paths from the folder containing this script.
# This lets each script find the configuration regardless of the current folder.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_paths.sh"

# Print the BCFtools version. Its value is still to be added to the final thesis.
"$BCFTOOLS" --version | head -n 2
# Print the installed Longphase version or its reported help information.
"$ENV/bin/longphase" --version 2>&1 | head -n 10
# Show the installed VEP cache metadata.
head -n 30 "$HOME/.vep/homo_sapiens/116_GRCh38/info.txt"
# Fingerprint the four model checkpoints so the exact files can be identified.
# The SS selection uses the sup_5khz checkpoints in this installed version.
sha256sum "$ENV/bin/clairs-to_models/ont_r10_dorado_sup_5khz/"*.pkl \
  "$ENV/bin/clairs-to_models/ont_r10_dorado_sup_5khz/indel/"*.pkl

