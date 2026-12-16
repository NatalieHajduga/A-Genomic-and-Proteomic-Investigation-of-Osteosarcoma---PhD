# Chapter 5 script register

Recovered from the saved `Chapter_5_Analysis_Package.zip`. Files are listed in the original package's numerical analysis order. See [the execution guide](../chapters/chapter05/00_EXECUTION_ORDER.md) for inputs, branch prerequisites and working-directory layout.

| Chapter | Order | Script | Brief function |
| --- | --- | --- | --- |
| 5 | 1 | [prepare_chapter5_overlap.py](../chapters/chapter05/scripts/prepare_chapter5_overlap.py) | Matched ONT/Illumina small variant alleles and linked them to retained protein groups by gene label and accession. |
| 5 | 2 | [prepare_chapter5_sv.py](../chapters/chapter05/scripts/prepare_chapter5_sv.py) | Read Chapter 3 structural comparison tables, reconciled counts and recorded protein searches at selected loci. |
| 5 | 3 | [integrate_chapter5_sv_events.py](../chapters/chapter05/scripts/integrate_chapter5_sv_events.py) | Linked structural event assignments to ONT AnnotSV records and retained protein groups, with archived comparison checks. |
| 5 | 4 | [catalogue_chapter5_large_sv.py](../chapters/chapter05/scripts/catalogue_chapter5_large_sv.py) | Built large structural event–gene catalogues, representative transcript/coding overlap and protein associations at multiple size thresholds. |
| 5 | 5 | [prepare_unmatched_illumina_sv.py](../chapters/chapter05/scripts/prepare_unmatched_illumina_sv.py) | Prepared unmatched Illumina interval/junction tables, VCF subsets and an annotation-input archive. |
| 5 | 6 | [screen_unmatched_sv_refseq.py](../chapters/chapter05/scripts/screen_unmatched_sv_refseq.py) | Screened unmatched ONT/Illumina calls against RefSeq coding/transcript models and matched associated genes to retained protein groups. |

## Shared Chapter 3 sources reused in Chapter 5

| File | Role |
| --- | --- |
| [01_compare_simple_sv.py](../chapters/chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/01_compare_simple_sv.py) | DEL/DUP/INS comparison; identical to the selected Chapter 5 archive copy. |
| [02_compare_bnd_sv_v2.py](../chapters/chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/02_compare_bnd_sv_v2.py) | Interchromosomal junction comparison; identical to the selected Chapter 5 archive copy. |
| [03_screen_inversion_junctions.py](../chapters/chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/03_screen_inversion_junctions.py) | ONT inversion junction-support screen; identical to the selected Chapter 5 archive copy. |

## Supporting files and exclusions

`support_files/run_unmatched_illumina_annotsv.sh` and its original annotation README are payload dependencies of the unmatched-input archive builder. They are not additional executed integration stages. The optional workbook audit was excluded from the analysis selection. The duplicate `02_compare_bnd_sv.py` in this archive was byte-identical to its v2 copy; only the canonical v2 source is referenced. Earlier Chapter 3 comparison review identified a different superseded BND implementation elsewhere, so file content and provenance, not just the filename, determined selection.

The earlier incomplete appendix writer used manually entered candidate descriptions and was not substituted for these computational integration sources. The later complete appendix builder and retention-sensitivity source files have not yet been recovered. Workbook-rendering code is likewise not part of these six numerical scripts.

The preparation source now provides the exact small-allele join previously recorded as unlocated. Original source hashes were verified, and no data, saved JSON analysis tables, results, workbooks or logs were copied into the repository.
