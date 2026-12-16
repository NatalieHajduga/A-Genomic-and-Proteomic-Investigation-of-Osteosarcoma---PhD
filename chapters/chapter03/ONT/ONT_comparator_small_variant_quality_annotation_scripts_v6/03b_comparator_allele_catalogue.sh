#!/usr/bin/env bash
# COMPARATOR PACKAGE 3.0. One annotation entry per normalised allele.
# All source records remain available; representative fields are not consensus calls.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_comparator_paths.sh"
trap 'status=$?; printf "Comparator allele catalogue script exit code: %s\n" "$status"' EXIT
"$PYTHON" "$SCRIPT_DIR/comparator_catalogue.py"
