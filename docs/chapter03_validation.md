# Chapter 3 repository checks

The review checked source organisation and selected calculations. It did not rerun sequencing, basecalling, alignment, calling or annotation.

| Check | Outcome |
| --- | --- |
| Archive paths and extraction | Checked before extraction; review sources kept separately from the selected repository |
| Selected source preservation | Selected runtime sources and required configurations copied byte-for-byte; checksums recorded |
| Bash syntax | All selected Bash files passed `bash -n` |
| Original ONT/comparison Python syntax | All selected standalone Python files parsed successfully |
| Additional Illumina SV archive | Reviewed without executing its contents; five Manta runs recorded exit code 0; no additional custom analysis source identified |
| Windows basecalling | Source inspected; not executed on Windows/GPU |
| Platform-filter fixture suite | 19 supplied tests passed |
| Cancer variant-review fixture suite | 6 supplied tests passed |
| Comparator fixture suite | Not validated in this environment: all 36 test setups required COMPARATOR_TEST_BCFTOOLS; BCFtools was not installed/configured |
| U2OS and SaOS-2 DEL/DUP/INS comparison | Scripts executed successfully against the previously supplied local VCFs; matched counts agreed with the corresponding thesis table at both tolerances |
| U2OS and SaOS-2 BND comparison | v2 executed successfully; eligible interchromosomal junction and match counts agreed with the thesis table |
| U2OS and SaOS-2 inversion screen | Executed successfully; checked eligible/LL/RR summary counts against the corresponding thesis table |

The comparator test attempt failed during dependency setup, before its assertions could assess the processing logic. This was recorded as an unavailable check, not a passing test or a demonstrated defect in the biological analysis. The supplied package's older validation claims are not substituted for present execution evidence.

Clinical/sample inference was not validated by these checks. Actual BAM/VCF inputs remain external to the repository. The comparison checks used existing variant calls and did not regenerate or modify them.

The verification environment lacked BCFtools, SAMtools, minimap2, Sniffles2 and VEP. A complete end-to-end rerun would require the recorded external software, reference/cache/model resources and source data. None were installed or downloaded for repository preparation.

## Additional Illumina uploads

All 33 supplied upstream SHA-256 entries and all seven downstream MD5 provenance entries matched. Thirty selected code/configuration files were copied without byte changes. The two added Bash files passed syntax checks and the 11 added YAML files parsed. The Python portions of the Snakemake helper parsed with its `wildcard_constraints` DSL block excluded; a full Snakemake parse was not performed. The commented Masood duplicate had identical non-comment, nonblank lines and was excluded.

R, PowerShell, Snakemake, BCFtools and SAMtools were not available for execution. No R/PowerShell parse, Snakemake dry run or end-to-end Illumina validation is claimed. Supplied provenance hashes support source identity, not a new demonstration that every result can be regenerated. The external downstream sample manifest and Docker image/build are not included.
