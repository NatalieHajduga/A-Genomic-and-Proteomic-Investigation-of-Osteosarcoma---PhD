#!/usr/bin/env bash
# Shared paths for the final per-sample ONT summary and provisional review.
SAMPLE="${SAMPLE:-MG63_P5}"
ONT="${ONT:-$HOME/osteosarcoma_genomics/samples/$SAMPLE/ont}"
PYTHON="${PYTHON:-$HOME/miniconda3/envs/clairs-to/bin/python}"
PACKAGE_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
CRITERIA="${CRITERIA:-$PACKAGE_DIR/review_criteria.json}"
SUMMARY_OUTPUT="${SUMMARY_OUTPUT:-$ONT/summaries/${SAMPLE}_ONT_variant_review}"

