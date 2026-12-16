#!/usr/bin/env bash
# Shared paths and input helpers for the Illumina Manta workflow.
sv_die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
sv_require_file() { [[ -s "$1" ]] || sv_die "Missing or empty file: $1"; }
sv_require_tool() { command -v "$1" >/dev/null || sv_die "Cannot run: $1"; }

sv_init() {
    [[ $# -eq 1 ]] || sv_die "Usage: bash $(basename "$0") <Mg63_p11|U2os_p16|Saos2_p26|HoS_p9|Hfob_p2>"
    sample="$1"
    case "$sample" in
        Mg63_p11|U2os_p16|Saos2_p26|HoS_p9|Hfob_p2) ;;
        *) sv_die "Unknown sample: $sample" ;;
    esac
    external="${SV_EXTERNAL_ROOT:-/media/$USER/Natalies/short_read}"
    project="${SV_PROJECT_ROOT:-$HOME/osteosarcoma_genomics}"
    run_dir="${SV_RUN_DIR:-$project/illumina_sv/${sample}_manta}"
    # Adopt the completed HOS pilot if no standard HOS run is present.
    if [[ "$sample" == HoS_p9 && -z "${SV_RUN_DIR:-}" && ! -e "$run_dir" &&
          -s "$project/illumina_sv/HoS_p9_manta_pilot/results/variants/tumorSV.vcf.gz" ]]; then
        run_dir="$project/illumina_sv/HoS_p9_manta_pilot"
    fi
    bam="${SV_BAM:-$external/01_FINAL_BAMS/$sample/$sample.dedup.recalibrated.bam}"
    ref="${SV_REFERENCE:-$HOME/data/GRCh38_broad_illumina/Homo_sapiens_assembly38.fasta}"
    st="${SV_SAMTOOLS:-$HOME/anaconda3/envs/bioinfo_env/bin/samtools}"
    bc="${SV_BCFTOOLS:-$HOME/miniconda3/envs/annotsv_env/bin/bcftools}"
    conda="${SV_CONDA:-$HOME/miniconda3/bin/conda}"
    env="${SV_MANTA_ENV:-$HOME/miniconda3/envs/illumina_manta_1.6.0}"
    jobs="${SV_JOBS:-4}"
    ref_sha=93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564
    fai_sha=edefd93c489dc1baefad312f40388089f8db5cf6dcc3ba0955669ead274e8b6b
    vcf="$run_dir/results/variants/tumorSV.vcf.gz"
    pass_name="${sample}_manta_PASS.vcf.gz"
    pass_dir="$run_dir/pass"
    stats_dir="$run_dir/qc"
    export_parent="$external/02_VARIANT_CALLS/$sample"
}

sv_check_sample() {
    local observed
    sv_require_file "$1"
    observed=$("$bc" query -l "$1")
    [[ "$observed" == "$sample" ]] ||
        sv_die "Expected VCF sample '$sample', found '$observed' in $1"
}

sv_check_pass() {
    local expected actual raw_n indexed
    local filtered="$pass_dir/$pass_name"
    sv_check_sample "$filtered"
    sv_require_file "$filtered.tbi"
    raw_n=$("$bc" view -f PASS -H "$vcf" | awk 'END {print NR+0}')
    indexed=$("$bc" index -n "$filtered")
    expected=$("$bc" view -f PASS -H "$vcf" | sha256sum)
    actual=$("$bc" view -H "$filtered" | sha256sum)
    [[ "$expected" == "$actual" && "$raw_n" == "$indexed" ]] ||
        sv_die "PASS VCF records or index count do not match the original VCF."
}
