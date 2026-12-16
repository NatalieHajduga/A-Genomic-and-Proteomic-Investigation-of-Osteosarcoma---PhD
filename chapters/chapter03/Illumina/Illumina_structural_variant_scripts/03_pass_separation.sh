#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/00_sv_paths.sh"
sv_init "$@"
sv_require_tool "$bc"
sv_check_sample "$vcf"
if [[ -e "$pass_dir" ]]; then
    sv_die "PASS directory already exists: $pass_dir. Use 04 to check and export it."
fi
stage=$(mktemp -d "$run_dir/.pass.XXXXXX")
trap 'rm -rf -- "$stage"' EXIT
"$bc" view -f PASS -Oz -o "$stage/$pass_name" "$vcf"
"$bc" index -t "$stage/$pass_name"
final="$pass_dir"
pass_dir="$stage"
sv_check_pass
mv -nT -- "$stage" "$final"
[[ ! -e "$stage" ]] || sv_die "Destination appeared during PASS export: $final"
printf 'Verified PASS VCF: %s/%s\n' "$final" "$pass_name"
