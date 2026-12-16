#!/usr/bin/env bash
# COMPARATOR VERSION 2.0. Audited reference ambiguity is retained separately.
# The completed stage 02 is reused after sample and checksum checks.
# Other alternate alleles become missing in projected GT, rather than reference.
# Original multiallelic fields and source record links remain available for review.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_comparator_paths.sh"
trap 'status=$?; printf "Comparator normalisation script exit code: %s\n" "$status"' EXIT
"$PYTHON" "$SCRIPT_DIR/comparator_records.py" normalise
