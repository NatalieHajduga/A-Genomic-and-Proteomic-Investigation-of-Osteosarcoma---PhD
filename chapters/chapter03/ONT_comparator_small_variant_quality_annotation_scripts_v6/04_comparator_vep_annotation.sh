#!/usr/bin/env bash
# COMPARATOR PACKAGE 4.0. VEP settings match the supplied cancer workflow.
# The unique catalogue supplies input. Original evidence flags and fields are checked.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_comparator_paths.sh"
trap 'status=$?; printf "Comparator VEP script exit code: %s\n" "$status"' EXIT
"$PYTHON" "$SCRIPT_DIR/comparator_vep.py"
