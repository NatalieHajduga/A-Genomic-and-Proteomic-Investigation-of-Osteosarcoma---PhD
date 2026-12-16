#!/usr/bin/env bash
# Structural variant calling from the indexed ONT alignment.
# WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) is the example used to
# document Section 4.2.6.5. No change to the recorded calling mode is made.
# INPUT: Coordinate-sorted BAM, BAM index and GRCh38 no-ALT reference.
# OUTPUT: Original compressed VCF, its tabix index, SNF and run log.

set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_sv_paths.sh"

# An existing output prevents another call or an accidental overwrite.
for path in "$VCF" "$VCF.tbi" "$VCF.csi" "$SNF"; do
  if [ -e "$path" ]; then
    printf 'Output already exists: %s\n' "$path" >&2
    exit 1
  fi
done
exec > "$LOGS/${SAMPLE}_ONT_sniffles2.log" 2>&1
trap 'status=$?; printf "Sniffles2 script exit code: %s\n" "$status"' EXIT

# Software versions and required input files are checked before calling.
VERSION="$("$SNIFFLES" --version)"
printf '%s\n' "$VERSION"
if [[ "$VERSION" != *"Version 2.4" ]] && [[ "$VERSION" != *"Version 2.4 "* ]]; then
  printf 'The documented caller version is Sniffles2 2.4.\n' >&2
  exit 1
fi
"$SAMTOOLS" --version
test -s "$BAM"
test -s "$REF"
if [ ! -s "$BAM.bai" ] && [ ! -s "${BAM%.bam}.bai" ] && [ ! -s "$BAM.csi" ]; then
  printf 'An index is required for the input BAM.\n' >&2
  exit 1
fi

# Reference indexing at this stage reproduces the supplied calling command.
if [ ! -s "$REF.fai" ]; then
  "$SAMTOOLS" faidx "$REF"
  printf 'Reference indexing exit code: 0\n'
fi

# Automatic minimum read support is calculated by the caller from coverage.
# The 50 bp value is the minimum-length parameter, not a later VCF rewrite.
# Supporting read names are included to permit subsequent review.
# The standard single-sample mode is retained; --mosaic was not supplied.
"$SNIFFLES" \
  --input "$BAM" \
  --reference "$REF" \
  --vcf "$VCF" \
  --snf "$SNF" \
  --sample-id "$SAMPLE" \
  --threads 4 \
  --mapq 20 \
  --minsvlen 50 \
  --minsupport auto \
  --output-rnames

# Sniffles2 generates the compressed VCF and tabix index automatically.
test -s "$VCF"
test -s "$VCF.tbi"
test -s "$SNF"
printf 'Sniffles2 exit code: 0\n'
