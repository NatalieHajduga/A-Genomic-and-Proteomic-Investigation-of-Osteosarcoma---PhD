#!/usr/bin/env bash
set -euo pipefail

work_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
annot_bin_dir=${ILLUMINA_ANNOTSV_BIN_DIR:-/home/nat/miniconda3/envs/annotsv_env/bin}
annot_data=${ILLUMINA_ANNOTSV_ANNOTATIONS:-/home/nat/data/annotsv/AnnotSV_annotations}
result_dir=${1:-"$work_dir/illumina_annotsv_results"}
samples=(Mg63_p11 U2os_p16 Saos2_p26 HoS_p9)

version=$("$annot_bin_dir/AnnotSV" -version)
if [[ $version != 'AnnotSV 3.5.10'* ]]; then
    printf 'Expected AnnotSV 3.5.10 to match Chapter 3. Found %s\n' "$version" >&2
    exit 1
fi
if [[ ! -d "$annot_data/Annotations_Human/Genes/GRCh38" ]]; then
    printf 'The original GRCh38 annotation directory was not found at %s\n' "$annot_data" >&2
    exit 1
fi
mkdir -- "$result_dir"
for sample in "${samples[@]}"; do
    input="$work_dir/${sample}_unmatched_500bp.vcf"
    output="${sample}_unmatched_500bp_AnnotSV.tsv"
    log="$result_dir/${sample}_AnnotSV.log"
    printf 'Annotating %s\n' "$sample"
    {
        printf '%s\n' "$version"
        printf 'Annotation resources: %s\n' "$annot_data"
        "$annot_bin_dir/AnnotSV" \
            -SVinputFile "$input" \
            -annotationsDir "$annot_data" \
            -genomeBuild GRCh38 \
            -annotationMode both \
            -tx RefSeq \
            -SVminSize 50 \
            -SVinputInfo 1 \
            -candidateGenesFiltering 0 \
            -rankFiltering '1-5,NA' \
            -hpo '' \
            -bedtools "$annot_bin_dir/bedtools" \
            -bcftools "$annot_bin_dir/bcftools" \
            -outputDir "$result_dir" \
            -outputFile "$output" \
            -overwrite 0
        test -s "$result_dir/$output"
        printf 'AnnotSV finished successfully\n'
    } > "$log" 2>&1 || { printf 'Annotation failed for %s. See %s\n' "$sample" "$log" >&2; exit 1; }
done

python3 - "$result_dir" <<'PY'
from pathlib import Path
import sys
from zipfile import ZIP_DEFLATED, ZipFile

directory = Path(sys.argv[1])
archive = directory / 'Unmatched_Illumina_AnnotSV_Results.zip'
outputs = sorted((*directory.glob('*.tsv'), *directory.glob('*.log')))
with ZipFile(archive, 'x', compression=ZIP_DEFLATED) as bundle:
    for file in outputs:
        bundle.write(file, arcname=file.name)
print(archive.resolve())
PY
