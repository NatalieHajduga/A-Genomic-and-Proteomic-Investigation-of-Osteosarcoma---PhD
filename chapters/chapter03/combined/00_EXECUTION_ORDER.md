# Combined ONT–Illumina analysis order

These are separate comparison branches. Prepare the relevant independent ONT/Illumina caller outputs before using either branch. Original filenames and sibling imports remain unchanged.

## 1. Small variant candidate preparation

After ONT small variant annotation, configure `comparison_policy.json`, the historical gene list and input paths. The shell entry point calls its Python helper automatically.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| C1.1 | [01_filter_ont_candidates.sh](<ONT_platform_comparison_filtering/01_filter_ont_candidates.sh>) | Manual entry point | Launched shared-criteria selection of ONT candidates for platform comparison. |
| C1.2 | [filter_ont_candidates.py](<ONT_platform_comparison_filtering/filter_ont_candidates.py>) | Called automatically by the shell wrapper | Applied matched functional/support/frequency criteria and retained both 55-gene branches. |

Prepare the corresponding Illumina candidate table using its documented filter route. The exact ONT–Illumina small-allele join was later recovered in [Chapter 5 prepare_chapter5_overlap.py](../../chapter05/scripts/prepare_chapter5_overlap.py), which also performs protein matching. Follow its [execution guide](../../chapter05/00_EXECUTION_ORDER.md) after preparing both platforms. This Chapter 3 filtering package stops at ONT candidate preparation.

## 2. Structural variant comparisons

After both independent structural call sets are available, the following scripts perform distinct comparisons. They can be run independently once their VCF inputs are ready; their numerical filenames provide a reading order rather than an output dependency chain.

| Order | File | How it is used | Brief function |
| --- | --- | --- | --- |
| C2.1 | [01_compare_simple_sv.py](<ONT_Illumina_structural_variant_comparison_scripts/01_compare_simple_sv.py>) | Manual comparison entry point | Matched ONT and Illumina DEL/DUP/INS calls one-to-one using position, size and overlap rules. |
| C2.2 | [02_compare_bnd_sv_v2.py](<ONT_Illumina_structural_variant_comparison_scripts/02_compare_bnd_sv_v2.py>) | Manual comparison entry point | Reconciled reciprocal Manta breakends using CIPOS and compared junctions across platforms. |
| C2.3 | [03_screen_inversion_junctions.py](<ONT_Illumina_structural_variant_comparison_scripts/03_screen_inversion_junctions.py>) | Manual comparison entry point; imports helper code from both preceding files | Screened ONT inversions for nearby Illumina LL/RR junction support. |

Keep all three structural comparison files together. The inversion script needs their code but does not require the other two comparisons to have been executed first. Inspect each CLI using `--help`, specify the actual sample names in the input VCF headers and use a new output directory. Repeat the intended tolerance settings as described in the thesis; no input/output datasets are bundled.
