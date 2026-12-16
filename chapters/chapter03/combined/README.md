# Chapter 3: combined ONT–Illumina analysis

These scripts prepare ONT small variant candidates under the platform-comparison criteria and compare independently generated ONT and Illumina structural variant calls. Structural comparisons cover deletions, duplications, insertions, interchromosomal junctions and candidate support for ONT inversions.

## Order of execution

The small variant and structural comparison branches use their corresponding completed genomic inputs. Within the small variant package, the shell entry point calls the Python filter. The three structural scripts perform separate comparisons and can run once both platforms' VCFs are ready; their numbering provides a clear reading order. The inversion script imports functions from the other two files.

### 1. Small variant candidate preparation

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| C1.1 | [01_filter_ont_candidates.sh](<ONT_platform_comparison_filtering/01_filter_ont_candidates.sh>) | Manual entry point | Launched shared-criteria selection of ONT candidates for platform comparison. |
| C1.2 | [filter_ont_candidates.py](<ONT_platform_comparison_filtering/filter_ont_candidates.py>) | Called automatically by the shell wrapper | Applied matched functional/support/frequency criteria and retained both 55-gene branches. |

### 2. Structural variant comparisons

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| C2.1 | [01_compare_simple_sv.py](<ONT_Illumina_structural_variant_comparison_scripts/01_compare_simple_sv.py>) | Manual comparison entry point | Matched ONT and Illumina DEL/DUP/INS calls one-to-one using position, size and overlap rules. |
| C2.2 | [02_compare_bnd_sv_v2.py](<ONT_Illumina_structural_variant_comparison_scripts/02_compare_bnd_sv_v2.py>) | Manual comparison entry point | Reconciled reciprocal Manta breakends using CIPOS and compared junctions across platforms. |
| C2.3 | [03_screen_inversion_junctions.py](<ONT_Illumina_structural_variant_comparison_scripts/03_screen_inversion_junctions.py>) | Manual comparison entry point; imports helper code from both preceding files | Screened ONT inversions for nearby Illumina LL/RR junction support. |

## How to run the resources

For small variant preparation, configure `comparison_policy.json`, the historical gene-list file, sample identifier and input/output paths. From the repository root:

```bash
export SAMPLE=MG63_P5
bash chapters/chapter03/combined/ONT_platform_comparison_filtering/01_filter_ont_candidates.sh
```

Use the resulting flag-retained candidate tables with the corresponding Illumina tables. The exact allele join and protein matching are performed by [the Chapter 5 overlap script](../../chapter05/scripts/prepare_chapter5_overlap.py), following its [integration instructions](../../chapter05/README.md).

For structural comparisons, provide the independent PASS VCFs, their actual sample names and a new output directory. For example:

```bash
python chapters/chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/01_compare_simple_sv.py \
  --ont /path/to/MG63_P5_ONT_sniffles2_PASS.vcf \
  --ont-sample MG63_P5 \
  --illumina /path/to/Mg63_p11_manta_PASS.vcf.gz \
  --illumina-sample Mg63_p11 \
  --output-dir /path/to/analysis/MG63_simple_sv \
  --distance 500 100
```

The BND-v2 script accepts the same input/sample/output arguments and a `--distance` option. The inversion script accepts the input/sample/output arguments and evaluates its defined tolerance settings. Use `--help` to inspect each script's options. Keep the three files together so their imports resolve.

The output tables record eligible calls, matches, unmatched calls and junction support. Retain their sample and tolerance labels when using them for integration.
