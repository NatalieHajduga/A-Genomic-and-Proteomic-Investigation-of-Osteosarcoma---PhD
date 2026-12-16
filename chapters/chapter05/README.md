# Chapter 5: genomic and proteomic integration

These scripts combine genomic findings with protein group measurements within each osteosarcoma cell line. They compare small variant alleles, associate genomic annotations with retained protein groups, assemble structural event evidence and produce gene-level catalogues for candidate assessment. The supplementary RefSeq screen applies coding and transcript overlap criteria to unmatched structural calls.

Protein evidence is represented at group level. Gene/accession associations support candidate assessment; demonstrating a translated variant or a functional consequence requires the corresponding peptide or functional evidence.

## Order of execution

Prepare the independent genomic/proteomic inputs and structural comparison outputs first. Run the following files from an external analysis workspace in the listed order. Keep the six Python files together because several import functions from `integrate_chapter5_sv_events.py`.

| Order | Script | Brief function | Inputs | Main output |
| --- | --- | --- | --- | --- |
| 1 | [prepare_chapter5_overlap.py](scripts/prepare_chapter5_overlap.py) | Match genomic alleles across platforms and link them to retained protein groups. | Filtered ONT/Illumina small variant tables and protein replicate exports. | `ch5_overlap_data.json` |
| 2 | [prepare_chapter5_sv.py](scripts/prepare_chapter5_sv.py) | Assemble structural comparison summaries and protein searches at selected loci. | Step 1 JSON and the Chapter 3 document/appendix tables. | `ch5_with_sv_data.json` |
| 3 | [integrate_chapter5_sv_events.py](scripts/integrate_chapter5_sv_events.py) | Link structural event assignments, AnnotSV gene annotations and retained protein groups. | Step 2 JSON, structural calls/annotations and comparison tables. | `ch5_sv_complete_data.json` |
| 4 | [catalogue_chapter5_large_sv.py](scripts/catalogue_chapter5_large_sv.py) | Catalogue large structural event–gene associations, coding overlap and protein evidence. | Step 3 JSON and the structural annotation/comparison inputs. | `ch5_large_sv_data.json` |
| 5 | [prepare_unmatched_illumina_sv.py](scripts/prepare_unmatched_illumina_sv.py) | Prepare unmatched Illumina call tables, VCF subsets and an annotation-input archive. | Caller/comparison outputs and the two support payload files. | `ch5_unmatched_illumina_inputs/` |
| 6 | [screen_unmatched_sv_refseq.py](scripts/screen_unmatched_sv_refseq.py) | Screen unmatched calls against RefSeq models and associate overlapping genes with retained groups. | Step 3/4 JSONs, step 5 tables and the RefSeq gene model. | `ch5_unmatched_refseq_results.json` |

Step 5 can be prepared once the structural comparison assignments exist. Step 6 requires its tables together with the completed integration and large-variant catalogue outputs.

### Structural comparison resources

| File | Function |
| --- | --- |
| [01_compare_simple_sv.py](../chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/01_compare_simple_sv.py) | Match deletions, duplications and insertions. |
| [02_compare_bnd_sv_v2.py](../chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/02_compare_bnd_sv_v2.py) | Compare interchromosomal junctions. |
| [03_screen_inversion_junctions.py](../chapter03/combined/ONT_Illumina_structural_variant_comparison_scripts/03_screen_inversion_junctions.py) | Assess Illumina junction support for ONT inversions. |

These resources produce the structural comparison inputs read by step 3. The [combined Chapter 3 README](../chapter03/combined/README.md) describes their invocation.

## How to run the resources

Use Python 3.12 and install the document-reading dependency from the repository root:

```bash
python -m pip install -r requirements-chapter05.txt
```

Prepare the external analysis workspace with the following layout:

| Location | Contents |
| --- | --- |
| `upload/` | ONT filtered small variant tables, protein replicate-median CSVs, ONT/Illumina PASS VCFs, corrected AnnotSV tables, `comparison.zip` and `genes.RefSeq.sorted.bed`. |
| `ch5_inputs/` | `shortread_os_snvindel.zip` containing the recorded Illumina sample directories and flag-retained candidate tables. |
| `ch5_sv_inputs/` | The Chapter 3 document and `Chapter_3_Appendix_Tables.docx`, with the table layout read by the preparation script. |
| `ch5_sv_rerun/scripts/` | Working copies of the three structural comparison resources listed above. |
| `ch5_sv_rerun/<Illumina sample>/01/`, `/02/`, `/03/` | Simple-SV, BND and inversion comparison TSVs using the expected sample/tolerance labels. |
| Workspace root | The two files from `support_files/`, which step 5 includes in its annotation-input archive. |

Configure file paths on a working copy and retain the expected sample labels and input column names. The source resolves input and output paths against the current working directory. The `PAIRS` definitions and input-loading functions specify the expected sample/file names. Use a separate analysis directory for generated results.

Change to that workspace and invoke each source by its full path, for example:

```bash
cd /path/to/analysis_workspace
python /path/to/repository/chapters/chapter05/scripts/prepare_chapter5_overlap.py
python /path/to/repository/chapters/chapter05/scripts/prepare_chapter5_sv.py
python /path/to/repository/chapters/chapter05/scripts/integrate_chapter5_sv_events.py
python /path/to/repository/chapters/chapter05/scripts/catalogue_chapter5_large_sv.py
python /path/to/repository/chapters/chapter05/scripts/prepare_unmatched_illumina_sv.py
python /path/to/repository/chapters/chapter05/scripts/screen_unmatched_sv_refseq.py
```

Allow each script to complete before running the next consumer of its output. The scripts write JSON analysis tables and unmatched-call resources for subsequent summaries. Step 5 packages `run_unmatched_illumina_annotsv.sh` and its accompanying README as support files; the numerical supplementary screen is performed by step 6. The support README describes how to run that separate AnnotSV resource when required.
