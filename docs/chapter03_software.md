# Chapter 3 software and execution requirements

The following versions describe the workflow documented in the supplied methods/source packages. They are not a claim that these programs were installed or rerun in the repository-preparation workspace.

| Analysis | Documented software/resource |
| --- | --- |
| ONT basecalling | Dorado 0.7.3; dna_r10.4.1_e8.2_400bps_hac@v5.0.0; Windows CMD and CUDA-capable GPU |
| BAM handling | SAMtools 1.21 |
| Read QC | NanoPlot 1.47.1 |
| Read filtering | Chopper 0.10.0 |
| ONT alignment | minimap2 2.31-r1302; GRCh38 no-ALT analysis reference |
| Depth | mosdepth 0.3.14 |
| Structural calling | Sniffles2 2.4 for ONT; Manta 1.6.0 for Illumina |
| Structural annotation | AnnotSV 3.5.10 with local GRCh38/RefSeq resources and required companion tools |
| Cancer small variants | ClairS-TO 0.4.4; recorded SS model; Longphase and supplied tagging resources |
| Comparator small variants | Clair3 2.0.2 and HAC model, documented in the thesis; calling wrapper not found here |
| Allele processing | BCFtools 1.24 as recorded in the thesis; comparator wrapper explicitly checks its configured expected version |
| Small variant annotation | VEP 116 with offline human GRCh38 cache and the calling reference |
| Python helpers | Python standard library; review ran under Python 3.12.16. Individual package minimums and tool-specific environments apply |
| Shell tools | Linux Bash, GNU sorting/core utilities, gzip and appropriate reference indexes |

The source scripts retain installation paths and environment names from the researcher's workstation. These must be configured locally; a single universal Conda environment was not invented for the whole workflow. The Manta environment definition remains with its source package.

Reference FASTA, model/cache versions, sample passage labels and input VCF sample names are part of the analysis provenance. A currently installed version or a checksum collected later is not by itself proof of the corresponding historical file identity.

## Supplied Illumina environments

The upstream environment YAMLs are retained with the source. They specify BWA 0.7.17, GATK 4.6.2.0, VEP 116.0, SAMtools/BCFtools, FastQC, MultiQC, Python/pandas and Conda. Most companion versions are minimum requirements rather than exact locks. The Snakefile requires Snakemake >=9.23 despite the workflow environment declaring >=9.0. Downstream code records Windows R 4.5.3, PowerShell 7, Docker/BCFtools, tidyverse, yaml and maftools, with optional openxlsx. The local Docker image itself is external. See chapter03_illumina_workflow.md for path restrictions and manifest requirements.
