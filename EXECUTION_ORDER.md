# Thesis script execution order

Start with the chapter/group guide below. Each guide lists files in dependency order and labels entry points, automatically called helpers, configurations, optional diagnostics and alternative branches. Original filenames and source bytes are unchanged.

| Sequence | Analysis | Ordered file list |
| --- | --- | --- |
| 1a | Chapter 3 ONT: basecalling, QC and alignment, then structural and small variant branches | [ONT execution order](chapters/chapter03/ONT/00_EXECUTION_ORDER.md) |
| 1b | Chapter 3 Illumina: upstream WGS, then small variant filtering and independent Manta calling | [Illumina execution order](chapters/chapter03/Illumina/00_EXECUTION_ORDER.md) |
| 2 | Chapter 3 comparisons, after the relevant independent ONT and Illumina results exist | [Combined execution order](chapters/chapter03/combined/00_EXECUTION_ORDER.md) |
| 3 | Chapter 4 proteomics: external preparation, within-line inventories, panel matrices, plots and exploratory candidates | [Chapter 4 execution order](chapters/chapter04/00_EXECUTION_ORDER.md) |
| 4 | Chapter 5 integration, after the genomic candidate/call sets and protein replicate exports are available | [Chapter 5 execution order](chapters/chapter05/00_EXECUTION_ORDER.md) |

ONT and Illumina can be processed independently. Chapter 4 processing is also independent of Chapter 3; the sequence above is a chapter/navigation order, not a claim that proteomics requires genomic outputs. Chapter 5 has its own source folder and guide; shared comparison code is referenced rather than duplicated.

The detailed script register is also ordered by these workflow stages. A helper listed under a wrapper is not an instruction to run it again. Snakemake manages its internal rule dependencies; its Snakefile should not be executed line by line. Configure the expected external inputs, references and software before following any entry point. This is documentation of the supplied workflow, not a new analysis run or an automatic end-to-end launcher.
