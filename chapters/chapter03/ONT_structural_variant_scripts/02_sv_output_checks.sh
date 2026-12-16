#!/usr/bin/env bash
# Output validation and structural variant/filter summaries.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.5. All records in the original VCF are assessed.
# INPUT: Original compressed Sniffles2 VCF, index and SNF.
# OUTPUT: Header, record table, SV-type summary, filter summary and QC log.

set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_sv_paths.sh"

# Existing summaries are retained rather than silently replaced.
for path in "$HEADER" "$RECORD_TABLE" "$TYPE_SUMMARY" "$FILTER_SUMMARY"; do
  if [ -e "$path" ]; then
    printf 'Output already exists: %s\n' "$path" >&2
    exit 1
  fi
done
exec > "$LOGS/${SAMPLE}_ONT_sniffles2_output_checks.log" 2>&1
trap 'status=$?; printf "SV output checks exit code: %s\n" "$status"' EXIT

test -s "$VCF"
test -s "$VCF.tbi"
test -s "$SNF"
ls -lh "$VCF" "$VCF.tbi" "$SNF"

# Compression integrity is distinct from the validity of the VCF records.
gzip -t "$VCF"
printf 'VCF compression check exit code: 0\n'
"$BCFTOOLS" --version
"$PYTHON" --version
"$BCFTOOLS" view -h "$VCF" > "$HEADER"

# The VCF must contain the single sample being documented.
VCF_SAMPLE="$("$BCFTOOLS" query -l "$VCF")"
printf 'VCF sample: %s\n' "$VCF_SAMPLE"
if [ "$VCF_SAMPLE" != "$SAMPLE" ]; then
  printf 'The VCF sample does not match the selected sample identifier.\n' >&2
  exit 1
fi

# The tabix record total is compared with the fully scanned VCF total.
# The actual BCFtools version is recorded; its historical version was not supplied.
INDEX_COUNT="$("$BCFTOOLS" index -n "$VCF")"
PARTIAL="$RECORD_TABLE.partial"
test ! -e "$PARTIAL"
"$BCFTOOLS" query -f '%ID\t%INFO/SVTYPE\t%FILTER\n' "$VCF" > "$PARTIAL"
mv -- "$PARTIAL" "$RECORD_TABLE"

# Counts refer to VCF records. Breakend records are not assumed to equal events.
"$PYTHON" "$SCRIPT_DIR/sv_record_processing.py" summary \
  "$RECORD_TABLE" "$TYPE_SUMMARY" "$FILTER_SUMMARY" "$INDEX_COUNT"

# Filter definitions are recorded without treating every header label as observed.
printf '\nFilter definitions in the VCF header:\n'
awk '/^##FILTER=/' "$HEADER"
