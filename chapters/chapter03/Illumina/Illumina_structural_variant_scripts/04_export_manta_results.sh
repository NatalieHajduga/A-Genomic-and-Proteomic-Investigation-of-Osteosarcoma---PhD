#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/00_sv_paths.sh"
sv_init "$@"
sv_require_tool "$bc"
sv_check_sample "$vcf"
sv_check_pass
sv_require_file "$stats_dir/variant_counts.tsv"
sv_require_file "$vcf.tbi"
sv_require_file "$pass_dir/$pass_name.tbi"

log="$run_dir/manta_run.log"
[[ -s "$log" ]] || log="$run_dir/manta_pilot.log"
sv_require_file "$log"
[[ -d "$export_parent" ]] || sv_die "Sample folder not found on the external drive: $export_parent"
dest="$export_parent/04_MANTA_SV"
[[ ! -e "$dest" ]] || sv_die "Export already exists: $dest"
stage=$(mktemp -d "$export_parent/.manta_export.XXXXXX")
trap 'rm -rf -- "$stage"' EXIT

raw_name="${sample}_manta_tumorSV.vcf.gz"
copy_file() {
    local source="$1" name="$2" sum
    sum=$(sha256sum < "$source")
    printf '%s  %s\n' "${sum%% *}" "$name" >> "$stage/SHA256SUMS"
    cp -- "$source" "$stage/$name"
}
copy_file "$vcf" "$raw_name"
copy_file "$vcf.tbi" "$raw_name.tbi"
copy_file "$pass_dir/$pass_name" "$pass_name"
copy_file "$pass_dir/$pass_name.tbi" "$pass_name.tbi"
copy_file "$stats_dir/variant_counts.tsv" variant_counts.tsv
copy_file "$log" manta_workflow.log
if [[ -s "$run_dir/manta_run_metadata.txt" ]]; then
    copy_file "$run_dir/manta_run_metadata.txt" manta_run_metadata.txt
elif [[ "$sample" == HoS_p9 && "${run_dir##*/}" == HoS_p9_manta_pilot ]]; then
    # The pilot predates these scripts; record the known pilot settings.
    {
        printf 'Sample: HoS_p9\nManta version: 1.6.0\nJobs: 4\n'
        printf 'Mode: --tumorBam (single input)\nReference: Homo_sapiens_assembly38.fasta\n'
        printf 'Reference SHA-256: %s\nFASTA index SHA-256: %s\n' "$ref_sha" "$fai_sha"
        printf 'Timing source: manta_workflow.log\n'
    } > "$stage/manta_run_metadata.txt"
    (cd -- "$stage"; sha256sum manta_run_metadata.txt >> SHA256SUMS)
fi
(
    cd -- "$stage"
    sha256sum -c SHA256SUMS
)
mv -nT -- "$stage" "$dest"
[[ ! -e "$stage" ]] || sv_die "Destination appeared during export: $dest"
printf 'Verified export: %s\n' "$dest"
