Chapter 5: annotation of unmatched Illumina structural variants

Purpose
-------
This resource annotates eligible Illumina Manta PASS calls without an assigned
ONT partner at the 500 bp comparison tolerance. It applies AnnotSV 3.5.10 with
the GRCh38 RefSeq resources and retains the original Manta record identifiers.

Order of execution
------------------
1. prepare_unmatched_illumina_sv.py prepares the VCF subsets, call-count table,
   interval/insertion table and interchromosomal junction map. It also packages
   this README and run_unmatched_illumina_annotsv.sh in the input archive.
2. run_unmatched_illumina_annotsv.sh annotates the four prepared sample VCFs
   and packages the annotation tables and logs.

The main numerical supplementary integration uses screen_unmatched_sv_refseq.py.
The AnnotSV resource described here is a separate annotation option.

How to run
----------
Place run_unmatched_illumina_annotsv.sh in the directory containing:
  Mg63_p11_unmatched_500bp.vcf
  U2os_p16_unmatched_500bp.vcf
  Saos2_p26_unmatched_500bp.vcf
  HoS_p9_unmatched_500bp.vcf

Provide AnnotSV 3.5.10, bedtools, bcftools and the GRCh38 annotation directory.
Configure local paths with ILLUMINA_ANNOTSV_BIN_DIR and
ILLUMINA_ANNOTSV_ANNOTATIONS, then run:

  bash run_unmatched_illumina_annotsv.sh

An optional first argument selects a new result directory. The default is
illumina_annotsv_results beside the script. Outputs include per-sample AnnotSV
tables, run logs and Unmatched_Illumina_AnnotSV_Results.zip.
