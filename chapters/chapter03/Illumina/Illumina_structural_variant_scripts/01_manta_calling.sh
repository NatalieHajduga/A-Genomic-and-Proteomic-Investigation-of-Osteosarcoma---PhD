#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/00_sv_paths.sh"
sv_init "$@"
if [[ -e "$run_dir" ]]; then
    sv_die "Run directory already exists: $run_dir. Use 02 for a completed run."
fi
sv_require_tool "$conda"
sv_require_tool "$st"
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || sv_die "SV_JOBS must be a positive integer."
sv_require_file "$bam"
sv_require_file "$ref"
sv_require_file "$ref.fai"
"$st" quickcheck -v "$bam"

bai=""
for index in "$bam.bai" "${bam%.bam}.bai"; do
    if [[ -s "$index" ]]; then
        bai="$index"
        break
    fi
done
[[ -n "$bai" ]] || sv_die "No BAM index found for $bam."
[[ ! "$bam" -nt "$bai" ]] ||
    sv_die "BAM index is older than the BAM: $bai. Rebuild the index before calling."
"$st" view -c "$bam" chr1:1000000-1001000 >/dev/null
printf '%s  %s\n%s  %s\n' "$ref_sha" "$ref" "$fai_sha" "$ref.fai" | sha256sum -c -

package=$("$conda" list -p "$env" --full-name manta)
manta_version=$(awk '$1=="manta" {print $2}' <<< "$package")
[[ "$manta_version" == 1.6.0 ]] ||
    sv_die "Expected Manta 1.6.0 in $env (see README.md)."

mkdir -p -- "$(dirname -- "$run_dir")"
"$conda" run --no-capture-output -p "$env" configManta.py \
    --tumorBam "$bam" --referenceFasta "$ref" --runDir "$run_dir"

{
    printf 'Sample: %s\nManta version: %s\nBAM: %s\nReference: %s\n' "$sample" "$manta_version" "$bam" "$ref"
    printf 'Reference SHA-256: %s\nFASTA index SHA-256: %s\nJobs: %s\n' "$ref_sha" "$fai_sha" "$jobs"
    printf 'Started: %s\n' "$(date -Is)"
    printf 'Configure: configManta.py --tumorBam %q --referenceFasta %q --runDir %q\n' "$bam" "$ref" "$run_dir"
    printf 'Run: %q -m local -j %q\n' "$run_dir/runWorkflow.py" "$jobs"
} > "$run_dir/manta_run_metadata.txt"
"$conda" run --no-capture-output -p "$env" "$run_dir/runWorkflow.py" -m local -j "$jobs" 2>&1 |
    tee "$run_dir/manta_run.log"
sv_require_file "$vcf"
printf 'Finished: %s\n' "$(date -Is)" >> "$run_dir/manta_run_metadata.txt"
printf 'Raw results: %s\n' "$vcf"
