# Chapter 5 execution order

## 0. Prepare the analysis workspace

Keep experimental inputs and generated outputs outside the code repository. The original scripts resolve most data paths against the **current working directory**, not their own source directory. Run them from an external analysis workspace with the expected input layout. Python 3.12 was recorded for the original package. `python-docx` is required by step 2; the numerical scripts otherwise use the Python standard library.

| Workspace location | Required external contents |
| --- | --- |
| `upload/` | Filtered ONT small variant tables, protein BR median exports, ONT/Illumina PASS VCFs, corrected ONT AnnotSV tables, original `comparison.zip` and `genes.RefSeq.sorted.bed` |
| `ch5_inputs/shortread_os_snvindel.zip` | Illumina candidate archive with the four recorded sample directories and their flag-retained `03_TumourOnlyCandidate_WGS_Filtered_Nonsyn.tsv` files |
| `ch5_sv_inputs/` | The original Chapter 3 document and `Chapter_3_Appendix_Tables.docx` used by the table-reading checks |
| `ch5_sv_rerun/scripts/` | Working copies of the three shared comparison sources linked below |
| `ch5_sv_rerun/<Illumina sample>/01/`, `/02/`, `/03/` | The simple-SV, BND-v2 and inversion rerun TSVs at both comparison tolerances, in the layout expected by the integration script |
| Workspace root | Copies of both files from `support_files/`, needed when step 5 packages its annotation-input ZIP |

The shared comparison sources are [01_compare_simple_sv.py](../chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/01_compare_simple_sv.py), [02_compare_bnd_sv_v2.py](../chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/02_compare_bnd_sv_v2.py) and [03_screen_inversion_junctions.py](../chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/03_screen_inversion_junctions.py). The repository keeps one canonical copy of each. The original Chapter 5 integration imports these files from `ch5_sv_rerun/scripts/`, so place working copies there before running it. See the [Chapter 3 combined guide](../chapter03/combined/00_EXECUTION_ORDER.md) for their roles. Their execution does not depend on step 1 below, but their outputs must exist before structural event integration at step 3.

Use the recorded input names and sample labels, including their case. The source's `PAIRS` definitions identify these labels. The six analysis files import one another from their shared `scripts/` directory; keep that directory intact. Invoke each source from the external workspace, for example `python /path/to/repository/chapters/chapter05/scripts/prepare_chapter5_overlap.py` after configuring the actual repository location. Do not import these modules merely to inspect them: several execute processing at import time.

## 1–6. Numerical integration sequence

| Order | Script | Brief function | Required input | Main output |
| --- | --- | --- | --- | --- |
| 1 | [prepare_chapter5_overlap.py](scripts/prepare_chapter5_overlap.py) | Matched ONT/Illumina small variant alleles and linked them to retained protein groups by gene label and accession. | External filtered small variant tables and biological replicate protein exports. | `ch5_overlap_data.json` |
| 2 | [prepare_chapter5_sv.py](scripts/prepare_chapter5_sv.py) | Read Chapter 3 structural comparison tables, reconciled counts and recorded protein searches at selected loci. | Step 1 JSON; the recorded Chapter 3 document and appendix table layouts. | `ch5_with_sv_data.json` |
| 3 | [integrate_chapter5_sv_events.py](scripts/integrate_chapter5_sv_events.py) | Linked structural event assignments to ONT AnnotSV records and retained protein groups, with archived comparison checks. | Step 2 JSON; rerun comparison TSVs, original comparison.zip, ONT PASS VCFs and corrected AnnotSV tables. | `ch5_sv_complete_data.json` |
| 4 | [catalogue_chapter5_large_sv.py](scripts/catalogue_chapter5_large_sv.py) | Built large structural event–gene catalogues, representative transcript/coding overlap and protein associations at multiple size thresholds. | Step 3 JSON, structural calls/annotations and comparison outputs. | `ch5_large_sv_data.json` |
| 5 | [prepare_unmatched_illumina_sv.py](scripts/prepare_unmatched_illumina_sv.py) | Prepared unmatched Illumina interval/junction tables, VCF subsets and an annotation-input archive. | Independent caller outputs and comparison assignments; two support payload files in the working directory. | `ch5_unmatched_illumina_inputs/ and an annotation-input ZIP` |
| 6 | [screen_unmatched_sv_refseq.py](scripts/screen_unmatched_sv_refseq.py) | Screened unmatched ONT/Illumina calls against RefSeq coding/transcript models and matched associated genes to retained protein groups. | Step 3 and 4 JSON files; step 5 unmatched tables; external genes.RefSeq.sorted.bed. | `ch5_unmatched_refseq_results.json` |

Step 5 can be prepared once the caller comparisons exist, independently of the large-SV catalogue. Step 6 requires both the unmatched input tables from step 5 and the completed integration/catalogue JSON files. Each earlier script that produces a JSON file should be allowed to finish successfully before the next consumer reads it. Existing paths may be overwritten by these historical scripts; use a separate analysis workspace with the corresponding source inputs.

The `run_unmatched_illumina_annotsv.sh` payload is not step 7. It is packaged by step 5 and describes an ancillary annotation option; the final supplementary integration was performed by step 6. No additional optional workflow has been presented as executed thesis analysis.

## What the recovered scripts establish

The small variant source performs the exact ONT–Illumina allele join as well as the gene/accession protein matching. This closes the earlier source-file gap for that join. Protein evidence remains group evidence, not proof that a variant peptide was detected. The sources retain the primary flag-retained branch and the all-three-positive protein retention criterion.

`prepare_chapter5_sv.py` also reads document tables and contains manually curated selected-locus descriptions. Its table indexes, historical figure references and descriptions reflect the recovered package version, predating some later thesis corrections. These are preserved historical inputs/annotations, not fresh deductions from the sequence data. Later appendix catalogue compilation, priority assignment and retention-sensitivity work should be documented separately if their source files are recovered.

All six Python files parsed, the supporting shell file passed a syntax check, source hashes matched the package inventory and all three shared comparison files matched their Chapter 3 copies byte-for-byte. The biological integration was not rerun for repository organisation.
