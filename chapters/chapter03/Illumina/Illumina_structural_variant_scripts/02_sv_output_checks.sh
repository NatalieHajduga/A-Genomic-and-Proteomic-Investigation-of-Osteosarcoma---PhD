#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/00_sv_paths.sh"
sv_init "$@"
sv_require_tool "$bc"
sv_check_sample "$vcf"
sv_require_file "$vcf.tbi"
indexed=$("$bc" index -n "$vcf")
mkdir -p -- "$stats_dir"
tmp=$(mktemp "$stats_dir/.counts.XXXXXX")
trap 'rm -f -- "$tmp"' EXIT
{
    printf 'FILTER\tSVTYPE\tRecords\n'
    "$bc" query -f '%FILTER\t%INFO/SVTYPE\n' "$vcf" |
        LC_ALL=C sort |
        awk 'NR==1 {prev=$0} $0!=prev {print prev "\t" n; prev=$0; n=0} {n++}
             END {if (NR) print prev "\t" n}'
} > "$tmp"
observed=$(awk -F '\t' 'NR>1 {n+=$3} END {print n+0}' "$tmp")
[[ "$indexed" == "$observed" ]] || sv_die "Index count differs from VCF record count."
mv -f -- "$tmp" "$stats_dir/variant_counts.tsv"
printf 'VCF sample: %s\nTotal records: %s\n' "$sample" "$observed"
cat -- "$stats_dir/variant_counts.tsv"
