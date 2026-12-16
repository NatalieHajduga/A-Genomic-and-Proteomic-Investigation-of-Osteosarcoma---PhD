# Chapter 3 sequencing workflow

## Organisation

| Group | Included stages |
| --- | --- |
| ONT | Dorado basecalling/BAM-to-FASTQ, NanoPlot/Chopper read QC, minimap2 alignment, coverage assessment, Sniffles2 structural calling, AnnotSV annotation, ClairS-TO cancer SNV/indel calling and VEP annotation, variant review, and downstream hFOB comparator processing |
| Illumina | Snakemake/GATK WGS, Alex/Masood preparation/filtering, configured summaries and plots, and independent Manta structural calling |
| Combined | ONT candidate selection using the shared platform-comparison policy, and ONT–Illumina structural call comparisons |

The combined candidate-filter package reads ONT inputs only. It belongs here because its purpose is to prepare the ONT candidate set using the functional, support and population-frequency rules used for the cross-platform comparison. It does not itself calculate an ONT–Illumina small-allele overlap.

## Execution order and inputs

ONT reads proceed through basecalling, FASTQ generation, read filtering, alignment and alignment/coverage assessment. Structural and small variant analyses then branch from the indexed BAM. Sniffles2 PASS calls enter AnnotSV; ClairS-TO cancer PASS alleles enter normalisation and VEP. Review scripts then link caller evidence to annotation. The separate comparator package starts from existing hFOB Clair3 outputs and implements QC, normalisation, duplicate/reference review, annotation, summaries and catalogue preparation.

Most ONT path files default to MG63_P5 and the researcher's original Linux home directory. They are worked examples, not evidence that a single unchanged configuration was used for every sample. Set the appropriate sample and paths before reuse. The Windows Dorado file has its own sample/path settings.

The ClairS-TO wrapper defaults to the documented MG63_P5 VERDICT setting. The thesis recorded VERDICT disabled for subsequent cancer analyses: those runs require `DISABLE_VERDICT=true` with the appropriate sample identifier. A default worked example must not be copied blindly to other models.

Manta uses the original Illumina reference and indexed Illumina BAMs. It does not use ONT calls during calling. The comparison scripts read the independent caller outputs, require the sample identifier stored in each VCF header, and take explicit output directories. They refuse an existing destination.

The later Illumina sources are documented in [chapter03_illumina_workflow.md](chapter03_illumina_workflow.md), including upstream/downstream execution order, preserved historical batch settings and the flag-excluded plotting branch. The primary platform comparison used the flag-retained candidate table.

## Required configuration

The selected source scripts were copied without altering their calculations. Small configuration files must remain with them:

- The sample-specific AnnotSV correction plans specify reviewed symbolic representation changes and expected source fields. They modify a separate annotation input, not the original caller VCF.
- The hFOB reference and duplicate plans preserve the reviewed handling of problematic/duplicate representations; the default configuration reads these plans by filename.
- `review_criteria.json` and `comparator_review_criteria.json` define review categories and descriptive flags.
- `comparison_policy.json` and `historical_55_genes.tsv` define the cross-platform selection policy and historical exclusion branch.
- `environment.yml` describes the Manta software environment.
- The Illumina upstream YAML/environment files and sample input manifests specify recorded batches and paths; the downstream YAML specifies runner settings. External downstream input metadata must still be supplied.

These are processing instructions required by the source, not uploaded variant catalogues or result exports. The TSV plans necessarily identify the records to which their instructions apply. Omitting them would prevent faithful reproduction or cause missing-input errors.

## Selection of versions

The archive contained multiple comparator packages. The selected v6 directory includes the earlier processing stages and the later catalogue additions, so obsolete duplicate package directories were not copied. Several Python helper files are unchanged across those versions. Inclusion of the consolidated v6 sources does not mean every earlier stage was rerun from the v6 directory.

The separate cancer `ONT_small_variant_quality_annotation_scripts` files and the corresponding files in `ONT_small_variant_scripts` had identical non-comment, nonblank lines. The complete small-variant package was retained once, including its calling stage.

The selected BND script is `02_compare_bnd_sv_v2.py`. It implements the CIPOS-aware reciprocal Manta handling described in the thesis. The inversion screen explicitly loads this v2 file and also needs `01_compare_simple_sv.py`. The older BND implementation was therefore excluded. These three files must remain together.

Empty R history files, a path-file backup, caches, bundled development tests, package-development validation documents and draft methods passages were not added to the analysis repository. The U2OS-only correction-plan generator was not required by the selected execution chain because its reviewed plan was already supplied; it remains outside the repository. The complete user-supplied archive remains the review source.

## Historical provenance

Several original package READMEs explicitly described reconstruction from completed commands, BAM headers and logs. Their source files add comments, path configuration, output checks and supporting summaries. Some historical output names and execution settings could not be recovered exactly. The selected sources represent those recorded methods; they are not labelled as exact original terminal transcripts or proof of execution of every added check. Legacy section numbers such as 4.2.6 in comments predate the final Chapter 3 structure.

The review catalogue categories and P1–P4 rules describe genomic review priorities. They are separate from the qualitative Chapter 5 integration tiers and do not establish somatic origin, a functional effect or clinical validity. The unrelated hFOB comparator was not a matched normal. The primary cross-platform small variant comparison retained eligible genes from the historical 55-gene list; exclusion was a separate sensitivity branch.

## Stages not located in this archive

The current collection is substantial but not complete. The following have not been located here:

- The original hFOB Clair3 calling command or wrapper. The comparator scripts start from its completed output.
- The hFOB vector-screen/competitive-alignment commands and supporting read review.
- The targeted BAM read/junction inspection, selected-locus depth calculations and genomic figure generation scripts.

No missing analysis was recreated and presented as historical source. These entries can be resolved when additional files are supplied. The separately supplied Illumina SV archive was reviewed: it contained Manta run records and results, with no additional custom analysis sources. Generated Manta runtime scripts and results were excluded; the existing Manta wrappers were retained.

## Shared with Chapter 5

The exact small-allele join was later recovered in `chapters/chapter05/scripts/prepare_chapter5_overlap.py`. It performs both the ONT–Illumina candidate allele comparison and protein group matching. The Chapter 3 ONT filtering package prepares its input; it does not perform the join. Chapter 5 also reuses the three comparison sources already stored under Chapter 3 combined analysis.
