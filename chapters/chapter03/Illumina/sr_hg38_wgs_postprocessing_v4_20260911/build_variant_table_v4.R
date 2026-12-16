#!/usr/bin/env Rscript

# Convert the one-sample bcftools query used by the v4 wrapper into the historical
# eight-column table. FORMAT/AF is retained as a 0-1 fraction; the downstream v4
# script must therefore run with VAF_INPUT_SCALE=fraction.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: build_variant_table.R BCFTOOLS_QUERY.tsv OUTPUT.tsv")
}

input_path <- args[[1]]
output_path <- args[[2]]

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
})

raw <- read_tsv(
  input_path,
  col_names = c("chr", "pos", "ref_allele", "alt_allele", "AD", "DP", "AF"),
  col_types = cols(.default = col_character()),
  na = c(".", ""),
  show_col_types = FALSE
)

if (nrow(raw) == 0L) stop("bcftools query returned no variants: ", input_path)
if (any(str_detect(raw$alt_allele, fixed(",")), na.rm = TRUE) ||
    any(str_detect(raw$AF, fixed(",")), na.rm = TRUE)) {
  stop("Multiallelic rows remain. Normalise/decompose the VCF before analysis.")
}

ad_values <- str_split(coalesce(raw$AD, ""), fixed(","))
bad_ad_width <- lengths(ad_values) != 2L
if (any(bad_ad_width)) {
  write_tsv(raw[bad_ad_width, ], paste0(output_path, ".invalid_AD_rows.tsv"))
  stop("Every biallelic row must contain exactly two AD values; see invalid_AD output.")
}
ad_parts <- str_split_fixed(coalesce(raw$AD, ""), fixed(","), 2)
result <- raw %>%
  transmute(
    chr,
    pos = suppressWarnings(as.integer(pos)),
    ref_allele = toupper(ref_allele),
    alt_allele = toupper(alt_allele),
    ref_reads = suppressWarnings(as.integer(ad_parts[, 1])),
    var_reads = suppressWarnings(as.integer(ad_parts[, 2])),
    total_depth = suppressWarnings(as.integer(DP)),
    allel_freq = suppressWarnings(as.numeric(AF))
  )

bad <- result %>%
  filter(
    is.na(pos) | is.na(ref_reads) | is.na(var_reads) | is.na(total_depth) |
      is.na(allel_freq) | allel_freq < 0 | allel_freq > 1
  )
if (nrow(bad) > 0L) {
  write_tsv(bad, paste0(output_path, ".invalid_rows.tsv"))
  stop("Missing/invalid POS, AD, DP or fraction-scale AF; see invalid_rows output.")
}

if (any(result$pos < 1L)) stop("VCF positions must be positive integers.")
if (any(result$ref_allele == result$alt_allele)) stop("REF and ALT must differ.")
if (anyDuplicated(result[c("chr", "pos", "ref_allele", "alt_allele")])) {
  stop("Duplicate CHROM/POS/REF/ALT rows detected in the bcftools query output.")
}

write_tsv(result, output_path)
