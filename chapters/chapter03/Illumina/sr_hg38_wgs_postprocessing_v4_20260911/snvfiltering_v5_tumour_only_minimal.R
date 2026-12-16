#!/usr/bin/env Rscript

# Conservative GRCh38/VEP-116 update of the historical Masood tumour-only
# SNV filtering script. The original script is preserved unchanged.

suppressPackageStartupMessages({
  library(tidyverse)
})

# -----------------------------------------------------------------------------
# User configuration
# -----------------------------------------------------------------------------

variant_table_dir <- Sys.getenv(
  "VARIANT_TABLE_DIR",
  unset = paste0(
    "D:/Hannah/short_read/short_read_R_analysis_7samples/post_proc/",
    "combined_7sample_run_20260911/prepared_inputs/variant_tables"
  )
)
vep_dir <- Sys.getenv(
  "VEP_DIR",
  unset = paste0(
    "D:/Hannah/short_read/short_read_R_analysis_7samples/post_proc/",
    "combined_7sample_run_20260911/prepared_inputs/vep"
  )
)
results_dir <- Sys.getenv(
  "RESULTS_DIR",
  unset = paste0(
    "D:/Hannah/short_read/short_read_R_analysis_7samples/post_proc/",
    "_new_runs/masood_snv_results"
  )
)

# The historical tables appear to use percent VAF because the filter was >10.
# Change to "fraction" if allel_freq was obtained directly from Mutect2 FORMAT/AF.
vaf_input_scale <- Sys.getenv("VAF_INPUT_SCALE", unset = "percent")

minimum_vaf_percent <- 10
minimum_alt_reads <- 4
minimum_total_depth <- 14
common_population_af <- 0.04
maximum_nfe_af <- 0.01

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

required_columns <- function(data, columns, label) {
  missing <- setdiff(columns, names(data))
  if (length(missing) > 0) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
}

sample_from_filename <- function(path) {
  parts <- str_split(basename(path), fixed("."), simplify = TRUE)
  if (ncol(parts) < 3 || parts[1, 3] == "") {
    stop("Cannot derive sample ID from filename: ", basename(path))
  }
  parts[1, 3]
}

normalise_vaf_percent <- function(value, scale) {
  value <- suppressWarnings(as.numeric(value))
  if (!scale %in% c("percent", "fraction")) {
    stop("vaf_input_scale must be either 'percent' or 'fraction'.")
  }
  if (scale == "fraction") {
    if (any(value < 0 | value > 1, na.rm = TRUE)) {
      stop("Fraction-scale VAF contains values outside 0-1.")
    }
    value <- value * 100
  } else if (any(value < 0 | value > 100, na.rm = TRUE)) {
    stop("Percent-scale VAF contains values outside 0-100.")
  }
  value
}

row_max_or_na <- function(data, columns) {
  present <- intersect(columns, names(data))
  if (length(present) == 0) return(rep(NA_real_, nrow(data)))
  matrix_values <- data %>%
    select(all_of(present)) %>%
    mutate(across(everything(), ~ suppressWarnings(as.numeric(.x)))) %>%
    as.matrix()
  result <- apply(matrix_values, 1, function(x) {
    if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  })
  as.numeric(result)
}

primary_classification <- function(consequence, variant_class) {
  first_term <- str_split(consequence %||% "", fixed(","), simplify = TRUE)[1]
  case_when(
    first_term %in% c("missense_variant", "coding_sequence_variant",
                      "conservative_missense_variant", "rare_amino_acid_variant") ~ "Missense_Mutation",
    first_term %in% c("transcript_amplification", "intron_variant", "INTRAGENIC",
                      "intragenic_variant") ~ "Intron",
    first_term %in% c("splice_acceptor_variant", "splice_donor_variant",
                      "transcript_ablation", "exon_loss_variant") ~ "Splice_Site",
    first_term == "frameshift_variant" & variant_class == "deletion" ~ "Frame_Shift_Del",
    first_term == "frameshift_variant" & variant_class == "insertion" ~ "Frame_Shift_Ins",
    first_term %in% c("inframe_insertion", "disruptive_inframe_insertion") ~ "In_Frame_Ins",
    first_term %in% c("inframe_deletion", "disruptive_inframe_deletion") ~ "In_Frame_Del",
    first_term %in% c("incomplete_terminal_codon_variant", "synonymous_variant",
                      "stop_retained_variant", "NMD_transcript_variant") ~ "Silent",
    first_term %in% c("mature_miRNA_variant", "exon_variant", "non_coding_exon_variant",
                      "non_coding_transcript_exon_variant", "non_coding_transcript_variant",
                      "nc_transcript_variant") ~ "RNA",
    first_term %in% c("TF_binding_site_variant", "regulatory_region_variant",
                      "regulatory_region", "intergenic_variant", "intergenic_region") ~ "IGR",
    first_term %in% c("5_prime_UTR_variant", "5_prime_UTR_premature_start_codon_gain_variant") ~ "5'UTR",
    first_term %in% c("initiator_codon_variant", "start_lost") ~ "Translation_Start_Site",
    first_term == "stop_gained" ~ "Nonsense_Mutation",
    first_term == "stop_lost" ~ "Nonstop_Mutation",
    first_term == "3_prime_UTR_variant" ~ "3'UTR",
    first_term == "splice_region_variant" ~ "Splice_Region",
    first_term == "upstream_gene_variant" ~ "5'Flank",
    first_term == "downstream_gene_variant" ~ "3'Flank",
    TRUE ~ "Other"
  )
}

short_hgvsp <- function(value) {
  value <- if_else(is.na(value), "-", value)
  value <- str_replace(value, ".*:", "")
  str_replace_all(value, c(
    "Ala"="A", "Arg"="R", "Asn"="N", "Asp"="D", "Asx"="B", "Cys"="C",
    "Glu"="E", "Gln"="Q", "Glx"="Z", "Gly"="G", "His"="H", "Ile"="I",
    "Leu"="L", "Lys"="K", "Met"="M", "Phe"="F", "Pro"="P", "Ser"="S",
    "Thr"="T", "Trp"="W", "Tyr"="Y", "Val"="V", "Xxx"="X", "Ter"="*"
  ))
}

read_variant_tables <- function(directory) {
  files <- list.files(directory, pattern = "\\.tsv$", full.names = TRUE)
  if (length(files) == 0) stop("No variant TSV files found in ", directory)
  map_dfr(files, function(path) {
    data <- read_tsv(path, col_types = cols(.default = col_character()), show_col_types = FALSE)
    required_columns(data, c("chr", "pos", "ref_allele", "alt_allele",
                            "ref_reads", "var_reads", "total_depth", "allel_freq"), path)
    sample_id <- sample_from_filename(path)
    data %>%
      transmute(
        sample_name = sample_id,
        chr = chr,
        pos = as.integer(pos),
        ref_allele = ref_allele,
        alt_allele = alt_allele,
        ref_reads = as.integer(ref_reads),
        var_reads = as.integer(var_reads),
        total_depth = as.integer(total_depth),
        tumour_vaf_percent = normalise_vaf_percent(allel_freq, vaf_input_scale),
        variant_key = paste(sample_id, chr, pos, ref_allele, alt_allele, sep = "|")
      )
  })
}

read_vep_tables <- function(directory) {
  files <- list.files(directory, pattern = "\\.tsv$", full.names = TRUE)
  if (length(files) == 0) stop("No VEP TSV files found in ", directory)
  map_dfr(files, function(path) {
    data <- read_tsv(path, comment = "##", na = c("-", ""),
                     col_types = cols(.default = col_character()), show_col_types = FALSE)
    uploaded_name <- intersect(c("#Uploaded_variation", "Uploaded_variation"), names(data))
    if (length(uploaded_name) != 1) stop("Cannot identify VEP Uploaded_variation column in ", path)
    names(data)[names(data) == uploaded_name] <- "Uploaded_variation"
    required_columns(data, c("Uploaded_variation", "SYMBOL", "Consequence", "VARIANT_CLASS",
                            "Feature", "STRAND", "REF_ALLELE", "BIOTYPE", "HGVSp"), path)
    sample_id <- sample_from_filename(path)
    data %>%
      extract(Uploaded_variation,
              into = c("uploaded_chr", "uploaded_pos", "uploaded_ref", "uploaded_alt"),
              regex = "^(.+)_([0-9]+)_([^/]+)/(.+)$", remove = FALSE) %>%
      mutate(
        uploaded_pos = as.integer(uploaded_pos),
        sample = sample_id,
        variant_key = paste(sample_id, uploaded_chr, uploaded_pos, uploaded_ref, uploaded_alt, sep = "|")
      )
  })
}

# -----------------------------------------------------------------------------
# Load, validate and join SNVs
# -----------------------------------------------------------------------------

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

variants_all <- read_variant_tables(variant_table_dir)
vep_all <- read_vep_tables(vep_dir)

variants <- variants_all %>% filter(nchar(ref_allele) == 1, nchar(alt_allele) == 1)
vep <- vep_all %>% filter(nchar(uploaded_ref) == 1, nchar(uploaded_alt) == 1)

duplicate_variant_keys <- variants %>% count(variant_key) %>% filter(n > 1)
duplicate_vep_keys <- vep %>% count(variant_key) %>% filter(n > 1)
if (nrow(duplicate_variant_keys) > 0 || nrow(duplicate_vep_keys) > 0) {
  stop("Duplicate SNV allele keys detected; refusing a potentially many-to-many join.")
}

matched <- inner_join(variants, vep, by = "variant_key")
unmatched_variant <- anti_join(variants, vep, by = "variant_key")
unmatched_vep <- anti_join(vep, variants, by = "variant_key")

population_columns <- c(
  "gnomADe_AFR_AF", "gnomADe_AMR_AF", "gnomADe_ASJ_AF", "gnomADe_EAS_AF",
  "gnomADe_FIN_AF", "gnomADe_MID_AF", "gnomADe_NFE_AF", "gnomADe_REMAINING_AF",
  "gnomADe_SAS_AF", "gnomADg_AFR_AF", "gnomADg_AMI_AF", "gnomADg_AMR_AF",
  "gnomADg_ASJ_AF", "gnomADg_EAS_AF", "gnomADg_FIN_AF", "gnomADg_MID_AF",
  "gnomADg_NFE_AF", "gnomADg_REMAINING_AF", "gnomADg_SAS_AF"
)

matched$GNOMAD_MAX_POPULATION_AF <- row_max_or_na(matched, population_columns)
matched$GNOMAD_NFE_AF <- row_max_or_na(matched, c("gnomADe_NFE_AF", "gnomADg_NFE_AF"))

analysis_table <- matched %>%
  mutate(
    AA_CHANGE = short_hgvsp(HGVSp),
    VARIANT_CLASSIFICATION = map2_chr(Consequence, VARIANT_CLASS, primary_classification),
    GENOME = "GRCh38",
    POPULATION_FILTER = if_else(
      !is.na(GNOMAD_MAX_POPULATION_AF) & GNOMAD_MAX_POPULATION_AF > common_population_af,
      "common_variant", "PASS"
    )
  ) %>%
  transmute(
    SAMPLE = sample_name, SYMBOL, GENOME, CHR = chr, START_POS = pos, END_POS = pos,
    STRAND, VARIANT_CLASSIFICATION, ALL_CONSEQUENCES = Consequence,
    VARIANT_TYPE = VARIANT_CLASS, REF_ALLELE = ref_allele, ALT_ALLELE = alt_allele,
    AA_CHANGE, TRANSCRIPT_ID = Feature, BIOTYPE, SIFT, PolyPhen,
    GNOMAD_MAX_POPULATION_AF, GNOMAD_NFE_AF, POPULATION_FILTER,
    TUMOUR_REF_READ = ref_reads, TUMOUR_ALT_READ = var_reads,
    TUMOUR_TOTAL_DEPTH = total_depth, TUMOUR_VAF_PERCENT = tumour_vaf_percent,
    VARIANT_KEY = variant_key
  )

filtered <- analysis_table %>%
  filter(
    BIOTYPE == "protein_coding",
    VARIANT_CLASSIFICATION == "Splice_Site" | AA_CHANGE != "-",
    TUMOUR_VAF_PERCENT > minimum_vaf_percent,
    TUMOUR_ALT_READ >= minimum_alt_reads,
    TUMOUR_TOTAL_DEPTH >= minimum_total_depth,
    POPULATION_FILTER == "PASS",
    is.na(GNOMAD_NFE_AF) | GNOMAD_NFE_AF < maximum_nfe_af
  )

genic <- c("Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
           "Missense_Mutation", "Nonsense_Mutation", "Silent", "Splice_Site",
           "Translation_Start_Site", "Nonstop_Mutation", "3'UTR", "5'UTR",
           "3'Flank", "5'Flank", "Intron")
silent <- c("3'UTR", "5'UTR", "3'Flank", "5'Flank", "Intron", "Silent")
nonsyn <- setdiff(genic, silent)

filtered_nonsyn <- filtered %>% filter(VARIANT_CLASSIFICATION %in% nonsyn)
filtered_silent <- filtered %>% filter(VARIANT_CLASSIFICATION %in% silent)

flags <- c("MUC4","TTN","MUC16","OBSCN","AHNAK2","SYNE1","FLG","MUC5B","DNAH17",
           "PLEC","DST","SYNE2","NEB","HSPG2","LAMA5","AHNAK","HMCN1","USH2A",
           "DNAH11","MACF1","MUC17","DNAH5","GPR98","FAT1","PKD1","MDN1","RNF213",
           "RYR1","DNAH2","DNAH3","DNAH8","DNAH1","DNAH9","ABCA13","SRRM2","CUBN",
           "SPTBN5","PKHD1","LRP2","FBN3","CDH23","DNAH10","FAT4","RYR3","PKHD1L1",
           "FAT2","CSMD1","PCNT","COL6A3","FRAS1","FCGBP","RYR2","HYDIN","XIRP2","LAMA1")
filtered_nonsyn_flags_removed <- filtered_nonsyn %>% filter(!SYMBOL %in% flags)

reconciliation <- tibble(
  metric = c("variant_table_rows_all", "variant_table_snv_rows", "vep_rows_all", "vep_snv_rows",
             "matched_snv_keys", "unmatched_variant_snv_keys", "unmatched_vep_snv_keys",
             "filtered_snv_rows", "filtered_nonsyn_rows", "filtered_silent_rows",
             "filtered_nonsyn_flags_removed_rows"),
  value = c(nrow(variants_all), nrow(variants), nrow(vep_all), nrow(vep), nrow(matched),
            nrow(unmatched_variant), nrow(unmatched_vep), nrow(filtered), nrow(filtered_nonsyn),
            nrow(filtered_silent), nrow(filtered_nonsyn_flags_removed))
)

write_tsv(analysis_table, file.path(results_dir, "01_TumourOnly_WGS_SNV_VCF_VEP_RAW.tsv"))
write_tsv(filtered, file.path(results_dir, "02_TumourOnly_WGS_SNV_Filtered.tsv"))
write_tsv(filtered_nonsyn, file.path(results_dir, "03_TumourOnly_WGS_SNV_Filtered_Nonsyn.tsv"))
write_tsv(filtered_silent, file.path(results_dir, "04_TumourOnly_WGS_SNV_Filtered_Silent.tsv"))
write_tsv(filtered_nonsyn_flags_removed,
          file.path(results_dir, "05_TumourOnly_WGS_SNV_Filtered_Nonsyn_FlagsRemoved.tsv"))
write_tsv(tibble(SYMBOL = flags), file.path(results_dir, "55_Flags.tsv"))
write_tsv(reconciliation, file.path(results_dir, "QC_reconciliation.tsv"))
write_tsv(unmatched_variant, file.path(results_dir, "QC_unmatched_variant_snv_keys.tsv"))
write_tsv(unmatched_vep, file.path(results_dir, "QC_unmatched_vep_snv_keys.tsv"))

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(filtered_nonsyn_flags_removed,
                       file.path(results_dir, "05_TumourOnly_WGS_SNV_Filtered_Nonsyn_FlagsRemoved.xlsx"),
                       overwrite = TRUE)
}

message("Completed conservative SNV table generation. These remain tumour-only candidate variants.")
