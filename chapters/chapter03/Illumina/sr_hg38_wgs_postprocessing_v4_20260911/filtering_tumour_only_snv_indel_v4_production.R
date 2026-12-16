#!/usr/bin/env Rscript

# Production-oriented tumour-only SNV/indel table workflow, version 4.
#
# This is a new script. It does not replace or modify the historical scripts or
# earlier revised versions. Its central safety rule is that VCF-
# derived rows and VEP rows are joined only by the exact submitted allele stored
# in VEP Uploaded_variation: sample|CHROM|POS|REF|ALT. A normalised comparison
# key is produced for diagnosis only and is never used to recover a match.
#
# These are tumour-only cell-line candidate variants. No matched normal is
# available, so the script must not describe them as confirmed somatic calls.

suppressPackageStartupMessages({
  library(tidyverse)
})

# -----------------------------------------------------------------------------
# User configuration (environment variables override the defaults)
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
    "_new_runs/snv_indel_v4_results"
  )
)
vaf_input_scale <- tolower(Sys.getenv("VAF_INPUT_SCALE", unset = "fraction"))

# Historical thresholds are deliberately retained for comparability. They are
# made explicit and are reported in the run manifest; they are not asserted to
# be universally optimal for tumour-only cell lines.
minimum_vaf_percent <- 10
minimum_alt_reads <- 4L
minimum_total_depth <- 14L
common_population_af <- 0.04
maximum_nfe_af <- 0.01
vaf_disagreement_tolerance_percent <- 5

genome_build <- "GRCh38"
analysis_label <- "TumourOnlyCandidate"

# Historical maftools FLAGS genes are annotated, not removed from the primary
# output. The flags-excluded file is a sensitivity-analysis convenience only.
flag_genes <- c(
  "MUC4", "TTN", "MUC16", "OBSCN", "AHNAK2", "SYNE1", "FLG", "MUC5B",
  "DNAH17", "PLEC", "DST", "SYNE2", "NEB", "HSPG2", "LAMA5", "AHNAK",
  "HMCN1", "USH2A", "DNAH11", "MACF1", "MUC17", "DNAH5", "GPR98", "FAT1",
  "PKD1", "MDN1", "RNF213", "RYR1", "DNAH2", "DNAH3", "DNAH8", "DNAH1",
  "DNAH9", "ABCA13", "SRRM2", "CUBN", "SPTBN5", "PKHD1", "LRP2", "FBN3",
  "CDH23", "DNAH10", "FAT4", "RYR3", "PKHD1L1", "FAT2", "CSMD1", "PCNT",
  "COL6A3", "FRAS1", "FCGBP", "RYR2", "HYDIN", "XIRP2", "LAMA1"
)

# -----------------------------------------------------------------------------
# Generic validation and parsing helpers
# -----------------------------------------------------------------------------

required_columns <- function(data, columns, label) {
  missing <- setdiff(columns, names(data))
  if (length(missing) > 0) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
}

sample_from_filename <- function(path) {
  parts <- str_split(basename(path), fixed("."), simplify = TRUE)
  if (ncol(parts) < 3 || is.na(parts[1, 3]) || parts[1, 3] == "") {
    stop("Cannot derive the sample ID from the third dot-separated filename component: ",
         basename(path))
  }
  parts[1, 3]
}

normalise_vaf_percent <- function(value, scale, label) {
  numeric_value <- suppressWarnings(as.numeric(value))
  if (!scale %in% c("percent", "fraction")) {
    stop("VAF_INPUT_SCALE must be either 'percent' or 'fraction'.")
  }
  if (any(is.na(numeric_value) & !is.na(value) & value != "")) {
    stop("Non-numeric allel_freq value in ", label, ".")
  }
  if (scale == "fraction") {
    if (any(numeric_value < 0 | numeric_value > 1, na.rm = TRUE)) {
      stop("Fraction-scale allel_freq contains values outside 0-1 in ", label, ".")
    }
    numeric_value * 100
  } else {
    if (any(numeric_value < 0 | numeric_value > 100, na.rm = TRUE)) {
      stop("Percent-scale allel_freq contains values outside 0-100 in ", label, ".")
    }
    numeric_value
  }
}

parse_integer_strict <- function(value, field, label) {
  numeric_value <- suppressWarnings(as.numeric(value))
  bad <- is.na(numeric_value) | numeric_value < 0 | numeric_value != floor(numeric_value)
  if (any(bad)) {
    stop(field, " must contain non-negative integers without missing values in ", label, ".")
  }
  as.integer(numeric_value)
}

row_max_or_na <- function(data, columns, label) {
  present <- intersect(columns, names(data))
  if (length(present) == 0) return(rep(NA_real_, nrow(data)))
  raw_values <- data %>% select(all_of(present))
  numeric_values <- raw_values %>%
    mutate(across(everything(), ~ suppressWarnings(as.numeric(.x))))
  invalid <- map2_lgl(raw_values, numeric_values, ~ any(!is.na(.x) & is.na(.y)))
  if (any(invalid)) {
    stop(
      "Non-numeric population-frequency value detected in ", label,
      " column(s): ", paste(present[invalid], collapse = ", "), "."
    )
  }
  values <- as.matrix(numeric_values)
  as.numeric(apply(values, 1, function(x) {
    if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  }))
}

diagnostic_contig <- function(value) {
  value %>% str_remove(regex("^chr", ignore_case = TRUE)) %>% toupper()
}

is_primary_contig <- function(value) {
  diagnostic_contig(value) %in% c(as.character(1:22), "X", "Y", "M", "MT")
}

make_exact_key <- function(sample, chromosome, position, reference, alternate) {
  paste(sample, chromosome, position, reference, alternate, sep = "|")
}

make_diagnostic_key <- function(sample, chromosome, position, reference, alternate) {
  paste(sample, diagnostic_contig(chromosome), position,
        toupper(reference), toupper(alternate), sep = "|")
}

variant_kind_from_alleles <- function(reference, alternate) {
  case_when(
    nchar(reference) == 1 & nchar(alternate) == 1 ~ "SNV",
    nchar(reference) == nchar(alternate) & nchar(reference) == 2 ~ "DNP",
    nchar(reference) == nchar(alternate) & nchar(reference) == 3 ~ "TNP",
    nchar(reference) == nchar(alternate) ~ "ONP",
    nchar(reference) > nchar(alternate) ~ "deletion",
    nchar(reference) < nchar(alternate) ~ "insertion",
    TRUE ~ "complex_substitution"
  )
}

# -----------------------------------------------------------------------------
# Consequence mapping
# -----------------------------------------------------------------------------

classify_one_consequence <- function(term, variant_kind) {
  case_when(
    term %in% c("missense_variant", "coding_sequence_variant",
                "conservative_missense_variant", "rare_amino_acid_variant") ~
      "Missense_Mutation",
    term %in% c("transcript_amplification", "intron_variant", "INTRAGENIC",
                "intragenic_variant") ~ "Intron",
    term %in% c("splice_acceptor_variant", "splice_donor_variant",
                "transcript_ablation", "exon_loss_variant") ~ "Splice_Site",
    term == "frameshift_variant" & variant_kind == "deletion" ~ "Frame_Shift_Del",
    term == "frameshift_variant" & variant_kind == "insertion" ~ "Frame_Shift_Ins",
    term == "frameshift_variant" ~ "Frame_Shift",
    term %in% c("inframe_insertion", "disruptive_inframe_insertion") ~ "In_Frame_Ins",
    term %in% c("inframe_deletion", "disruptive_inframe_deletion") ~ "In_Frame_Del",
    term == "protein_altering_variant" ~ "Protein_Altering",
    term %in% c("incomplete_terminal_codon_variant", "synonymous_variant",
                "stop_retained_variant", "NMD_transcript_variant") ~ "Silent",
    term %in% c("mature_miRNA_variant", "exon_variant", "non_coding_exon_variant",
                "non_coding_transcript_exon_variant", "non_coding_transcript_variant",
                "nc_transcript_variant") ~ "RNA",
    term %in% c("TF_binding_site_variant", "regulatory_region_variant",
                "regulatory_region", "intergenic_variant", "intergenic_region") ~ "IGR",
    term %in% c("5_prime_UTR_variant",
                "5_prime_UTR_premature_start_codon_gain_variant") ~ "5'UTR",
    term %in% c("initiator_codon_variant", "start_lost") ~ "Translation_Start_Site",
    term == "stop_gained" ~ "Nonsense_Mutation",
    term == "stop_lost" ~ "Nonstop_Mutation",
    term == "3_prime_UTR_variant" ~ "3'UTR",
    term == "splice_region_variant" ~ "Splice_Region",
    term == "upstream_gene_variant" ~ "5'Flank",
    term == "downstream_gene_variant" ~ "3'Flank",
    TRUE ~ "Other"
  )
}

map_all_consequences <- function(consequence, variant_kind) {
  if (is.na(consequence) || consequence == "") return("Other")
  terms <- str_split(consequence, fixed(","))[[1]]
  paste(unique(map_chr(terms, ~ classify_one_consequence(.x, variant_kind))),
        collapse = ",")
}

primary_classification <- function(consequence, variant_kind) {
  if (is.na(consequence) || consequence == "") return("Other")
  first_term <- str_split(consequence, fixed(","))[[1]][1]
  classify_one_consequence(first_term, variant_kind)
}

short_hgvsp <- function(value) {
  if (is.na(value) || value == "" || value == "-") return(NA_character_)
  value %>%
    str_replace(".*:", "") %>%
    str_replace_all(c(
      "Ala" = "A", "Arg" = "R", "Asn" = "N", "Asp" = "D", "Asx" = "B",
      "Cys" = "C", "Glu" = "E", "Gln" = "Q", "Glx" = "Z", "Gly" = "G",
      "His" = "H", "Ile" = "I", "Leu" = "L", "Lys" = "K", "Met" = "M",
      "Phe" = "F", "Pro" = "P", "Ser" = "S", "Thr" = "T", "Trp" = "W",
      "Tyr" = "Y", "Val" = "V", "Xxx" = "X", "Ter" = "*"
    ))
}

nonsynonymous_classes <- c(
  "Frame_Shift_Del", "Frame_Shift_Ins", "Frame_Shift", "In_Frame_Del",
  "In_Frame_Ins", "Missense_Mutation", "Nonsense_Mutation", "Splice_Site",
  "Translation_Start_Site", "Nonstop_Mutation", "Protein_Altering"
)

silent_classes <- c("3'UTR", "5'UTR", "3'Flank", "5'Flank", "Intron", "Silent")

# -----------------------------------------------------------------------------
# Input readers
# -----------------------------------------------------------------------------

read_variant_tables <- function(directory) {
  files <- sort(list.files(directory, pattern = "\\.tsv$", full.names = TRUE))
  if (length(files) == 0) stop("No variant TSV files found in ", directory)

  map_dfr(files, function(path) {
    data <- read_tsv(path, col_types = cols(.default = col_character()),
                     show_col_types = FALSE)
    required_columns(
      data,
      c("chr", "pos", "ref_allele", "alt_allele", "ref_reads", "var_reads",
        "total_depth", "allel_freq"),
      path
    )

    sample_id <- sample_from_filename(path)
    if (any(is.na(data$chr) | data$chr == "" | is.na(data$ref_allele) |
            data$ref_allele == "" | is.na(data$alt_allele) | data$alt_allele == "")) {
      stop("Missing chromosome, REF, or ALT values in ", path, ".")
    }
    if (any(str_detect(data$ref_allele, fixed(",")) |
            str_detect(data$alt_allele, fixed(",")))) {
      stop("Multiallelic rows are not accepted in ", path,
           "; decompose to one ALT allele per row before running this script.")
    }
    if (any(str_detect(data$ref_allele, "[<>*\\[\\]]") |
            str_detect(data$alt_allele, "[<>*\\[\\]]"))) {
      stop("Symbolic/breakend alleles are outside this script's contract in ", path, ".")
    }
    if (any(toupper(data$ref_allele) == toupper(data$alt_allele))) {
      stop("REF and ALT are identical for at least one row in ", path, ".")
    }

    position <- parse_integer_strict(data$pos, "pos", path)
    if (any(position < 1L)) stop("pos must be >=1 in ", path, ".")
    ref_count <- parse_integer_strict(data$ref_reads, "ref_reads", path)
    alt_count <- parse_integer_strict(data$var_reads, "var_reads", path)
    depth <- parse_integer_strict(data$total_depth, "total_depth", path)
    supplied_vaf <- normalise_vaf_percent(data$allel_freq, vaf_input_scale, path)
    ad_depth <- ref_count + alt_count
    calculated_vaf <- if_else(ad_depth > 0L, 100 * alt_count / ad_depth, NA_real_)

    tibble(
      sample_name = sample_id,
      source_variant_file = normalizePath(path, winslash = "/", mustWork = TRUE),
      chr = data$chr,
      pos = position,
      ref_allele = toupper(data$ref_allele),
      alt_allele = toupper(data$alt_allele),
      ref_reads = ref_count,
      var_reads = alt_count,
      total_depth = depth,
      ad_depth = ad_depth,
      tumour_vaf_percent = supplied_vaf,
      calculated_ad_vaf_percent = calculated_vaf,
      vaf_difference_percent = abs(supplied_vaf - calculated_vaf),
      depth_count_qc = if_else(ad_depth <= depth, "PASS", "AD_SUM_EXCEEDS_DP"),
      vaf_agreement_qc = if_else(
        is.na(calculated_vaf), "NO_AD_DEPTH",
        if_else(abs(supplied_vaf - calculated_vaf) <=
                  vaf_disagreement_tolerance_percent, "PASS", "VAF_DISAGREEMENT")
      ),
      variant_kind = variant_kind_from_alleles(ref_allele, alt_allele),
      variant_key = make_exact_key(sample_id, chr, pos, ref_allele, alt_allele),
      diagnostic_key = make_diagnostic_key(sample_id, chr, pos, ref_allele, alt_allele)
    )
  })
}

read_vep_tables <- function(directory) {
  files <- sort(list.files(directory, pattern = "\\.tsv$", full.names = TRUE))
  if (length(files) == 0) stop("No VEP TSV files found in ", directory)

  map_dfr(files, function(path) {
    data <- read_tsv(path, comment = "##", na = c("-", ""),
                     col_types = cols(.default = col_character()),
                     show_col_types = FALSE)
    uploaded_name <- intersect(c("#Uploaded_variation", "Uploaded_variation"), names(data))
    if (length(uploaded_name) != 1) {
      stop("Cannot uniquely identify VEP Uploaded_variation in ", path, ".")
    }
    names(data)[names(data) == uploaded_name] <- "Uploaded_variation"
    required_columns(
      data,
      c("Uploaded_variation", "SYMBOL", "Consequence", "VARIANT_CLASS", "Gene",
        "Feature", "STRAND", "REF_ALLELE", "BIOTYPE", "HGVSp"),
      path
    )

    sample_id <- sample_from_filename(path)
    data %>%
      mutate(
        source_vep_file = normalizePath(path, winslash = "/", mustWork = TRUE),
        sample_name_vep = sample_id
      ) %>%
      extract(
        Uploaded_variation,
        into = c("uploaded_chr", "uploaded_pos", "uploaded_ref", "uploaded_alt"),
        regex = "^(.+)_([0-9]+)_([^/]+)/(.+)$",
        remove = FALSE
      ) %>%
      mutate(
        uploaded_pos = suppressWarnings(as.integer(uploaded_pos)),
        uploaded_ref = toupper(uploaded_ref),
        uploaded_alt = toupper(uploaded_alt),
        variant_key = make_exact_key(sample_id, uploaded_chr, uploaded_pos,
                                     uploaded_ref, uploaded_alt),
        diagnostic_key = make_diagnostic_key(sample_id, uploaded_chr, uploaded_pos,
                                             uploaded_ref, uploaded_alt)
      )
  })
}

# -----------------------------------------------------------------------------
# GDC-style MAF allele representation
# -----------------------------------------------------------------------------

minimal_maf_allele <- function(position, reference, alternate) {
  ref <- reference
  alt <- alternate
  prefix <- 0L

  while (nchar(ref) > 0L && nchar(alt) > 0L &&
         substr(ref, 1L, 1L) == substr(alt, 1L, 1L)) {
    ref <- substr(ref, 2L, nchar(ref))
    alt <- substr(alt, 2L, nchar(alt))
    prefix <- prefix + 1L
  }
  while (nchar(ref) > 0L && nchar(alt) > 0L &&
         substr(ref, nchar(ref), nchar(ref)) ==
           substr(alt, nchar(alt), nchar(alt))) {
    ref <- substr(ref, 1L, nchar(ref) - 1L)
    alt <- substr(alt, 1L, nchar(alt) - 1L)
  }

  event_start <- as.integer(position + prefix)
  if (ref == "") {
    tibble(maf_start = event_start, maf_end = event_start,
           maf_ref = "-", maf_alt = alt, maf_type = "INS")
  } else if (alt == "") {
    tibble(maf_start = event_start,
           maf_end = as.integer(event_start + nchar(ref) - 1L),
           maf_ref = ref, maf_alt = "-", maf_type = "DEL")
  } else {
    variant_type <- case_when(
      nchar(ref) == 1L && nchar(alt) == 1L ~ "SNP",
      nchar(ref) == 2L && nchar(alt) == 2L ~ "DNP",
      nchar(ref) == 3L && nchar(alt) == 3L ~ "TNP",
      TRUE ~ "ONP"
    )
    tibble(maf_start = event_start,
           maf_end = as.integer(event_start + nchar(ref) - 1L),
           maf_ref = ref, maf_alt = alt, maf_type = variant_type)
  }
}

to_maf_table <- function(data) {
  if (nrow(data) == 0L) return(tibble())
  allele_fields <- pmap_dfr(
    list(data$START_POS, data$REF_ALLELE, data$ALT_ALLELE),
    minimal_maf_allele
  )

  bind_cols(data, allele_fields) %>%
    transmute(
      Hugo_Symbol = if_else(is.na(SYMBOL) | SYMBOL == "", "Unknown", SYMBOL),
      Entrez_Gene_Id = 0L,
      Center = "ShortRead_WGS",
      NCBI_Build = genome_build,
      Chromosome = CHR,
      Start_Position = maf_start,
      End_Position = maf_end,
      Strand = "+",
      Variant_Classification = VARIANT_CLASSIFICATION,
      Variant_Type = maf_type,
      Reference_Allele = maf_ref,
      Tumor_Seq_Allele1 = maf_ref,
      Tumor_Seq_Allele2 = maf_alt,
      dbSNP_RS = coalesce(EXISTING_VARIATION, "novel"),
      Tumor_Sample_Barcode = SAMPLE,
      # `Unknown` is a standard MAF status. The more explicit project label is
      # retained separately without asserting somatic origin.
      Mutation_Status = "Unknown",
      HGVSc,
      HGVSp,
      HGVSp_Short = AA_CHANGE,
      Transcript_ID = TRANSCRIPT_ID,
      Protein_position = PROTEIN_POSITION,
      t_depth = TUMOUR_TOTAL_DEPTH,
      t_ref_count = TUMOUR_REF_READ,
      t_alt_count = TUMOUR_ALT_READ,
      t_vaf = TUMOUR_VAF_PERCENT / 100,
      VCF_Position = START_POS,
      VCF_Reference_Allele = REF_ALLELE,
      VCF_Alternate_Allele = ALT_ALLELE,
      Candidate_Status = analysis_label,
      FLAG_GENE,
      ALL_CONSEQUENCES,
      ALL_MAPPED_CLASSIFICATIONS,
      ENSP,
      SWISSPROT,
      TREMBL,
      UNIPARC,
      UNIPROT_ISOFORM,
      MANE_SELECT,
      CANONICAL,
      IMPACT,
      CLIN_SIG,
      SOMATIC,
      GNOMAD_MAX_POPULATION_AF,
      GNOMAD_NFE_AF,
      VARIANT_KEY
    )
}

# -----------------------------------------------------------------------------
# Exact reconciliation and analysis table
# -----------------------------------------------------------------------------

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
variants <- read_variant_tables(variant_table_dir)
vep <- read_vep_tables(vep_dir)

variant_sample_ids <- sort(unique(variants$sample_name))
vep_sample_ids <- sort(unique(vep$sample_name_vep))
sample_set_qc <- full_join(
  tibble(SAMPLE = variant_sample_ids, present_in_variant_tables = TRUE),
  tibble(SAMPLE = vep_sample_ids, present_in_vep_tables = TRUE),
  by = "SAMPLE"
) %>%
  mutate(
    present_in_variant_tables = coalesce(present_in_variant_tables, FALSE),
    present_in_vep_tables = coalesce(present_in_vep_tables, FALSE)
  ) %>%
  arrange(SAMPLE)
write_tsv(sample_set_qc, file.path(results_dir, "QC_input_sample_sets.tsv"))
if (!identical(variant_sample_ids, vep_sample_ids)) {
  stop("Variant-table and VEP sample sets differ; see QC_input_sample_sets.tsv.")
}

invalid_uploaded <- vep %>%
  filter(is.na(uploaded_chr) | is.na(uploaded_pos) | is.na(uploaded_ref) |
           is.na(uploaded_alt) | uploaded_ref == "" | uploaded_alt == "")
write_tsv(invalid_uploaded,
          file.path(results_dir, "QC_invalid_uploaded_variation.tsv"))
if (nrow(invalid_uploaded) > 0L) {
  stop("VEP Uploaded_variation parsing failed; see QC_invalid_uploaded_variation.tsv.")
}

duplicate_variant_keys <- variants %>% count(variant_key, name = "row_count") %>%
  filter(row_count > 1L)
duplicate_vep_keys <- vep %>% count(variant_key, name = "row_count") %>%
  filter(row_count > 1L)
write_tsv(duplicate_variant_keys,
          file.path(results_dir, "QC_duplicate_variant_keys.tsv"))
write_tsv(duplicate_vep_keys,
          file.path(results_dir, "QC_duplicate_vep_keys.tsv"))
if (nrow(duplicate_variant_keys) > 0L || nrow(duplicate_vep_keys) > 0L) {
  stop("Duplicate exact allele keys detected; refusing a many-to-many join.")
}

matched <- inner_join(
  variants, vep, by = "variant_key", suffix = c("", "_vep"),
  relationship = "one-to-one"
)
unmatched_variant <- anti_join(variants, vep, by = "variant_key")
unmatched_vep <- anti_join(vep, variants, by = "variant_key")

# A case/chr-prefix-normalised key can reveal why exact rows failed to match. It
# is deliberately not used to alter or augment `matched`.
diagnostic_match_candidates <- suppressWarnings(inner_join(
  unmatched_variant %>%
    select(diagnostic_key, variant_key_variant = variant_key, sample_name, chr, pos,
           ref_allele, alt_allele),
  unmatched_vep %>%
    select(diagnostic_key, variant_key_vep = variant_key, sample_name_vep,
           uploaded_chr, uploaded_pos, uploaded_ref, uploaded_alt),
  by = "diagnostic_key"
))

write_tsv(unmatched_variant,
          file.path(results_dir, "QC_unmatched_variant_keys.tsv"))
write_tsv(unmatched_vep,
          file.path(results_dir, "QC_unmatched_vep_keys.tsv"))
write_tsv(diagnostic_match_candidates,
          file.path(results_dir, "QC_diagnostic_normalised_key_candidates_NOT_JOINED.tsv"))

unmatched_variant_primary <- unmatched_variant %>% filter(is_primary_contig(chr))
write_tsv(
  unmatched_variant_primary,
  file.path(results_dir, "QC_unmatched_variant_PRIMARY_CONTIGS.tsv")
)
if (nrow(unmatched_variant_primary) > 0L) {
  stop(
    "One or more primary-contig VCF alleles lack an exact VEP match; see ",
    "QC_unmatched_variant_PRIMARY_CONTIGS.tsv. Non-primary unmatched rows remain ",
    "available in QC_unmatched_variant_keys.tsv."
  )
}

population_columns <- c(
  "gnomADe_AFR_AF", "gnomADe_AMR_AF", "gnomADe_ASJ_AF", "gnomADe_EAS_AF",
  "gnomADe_FIN_AF", "gnomADe_MID_AF", "gnomADe_NFE_AF", "gnomADe_REMAINING_AF",
  "gnomADe_SAS_AF", "gnomADg_AFR_AF", "gnomADg_AMI_AF", "gnomADg_AMR_AF",
  "gnomADg_ASJ_AF", "gnomADg_EAS_AF", "gnomADg_FIN_AF", "gnomADg_MID_AF",
  "gnomADg_NFE_AF", "gnomADg_REMAINING_AF", "gnomADg_SAS_AF"
)
matched$GNOMAD_MAX_POPULATION_AF <- row_max_or_na(
  matched, population_columns, "gnomAD population AF"
)
matched$GNOMAD_NFE_AF <- row_max_or_na(
  matched, c("gnomADe_NFE_AF", "gnomADg_NFE_AF"), "gnomAD NFE AF"
)

# Select optional VEP fields without requiring every VEP configuration to emit
# every enrichment column.
optional_vep <- c(
  "HGNC_ID", "SYMBOL_SOURCE", "ENSP", "SWISSPROT", "TREMBL", "UNIPARC",
  "UNIPROT_ISOFORM", "CANONICAL", "MANE", "MANE_SELECT", "MANE_PLUS_CLINICAL",
  "IMPACT", "Existing_variation", "CLIN_SIG", "SOMATIC", "HGVSc", "EXON",
  "INTRON", "DOMAINS", "Protein_position", "Amino_acids", "Codons", "SIFT",
  "PolyPhen", "MAX_AF", "MAX_AF_POPS"
)
for (field in setdiff(optional_vep, names(matched))) matched[[field]] <- NA_character_

analysis_table <- matched %>%
  mutate(
    AA_CHANGE = map_chr(HGVSp, short_hgvsp),
    VARIANT_CLASSIFICATION = map2_chr(
      Consequence, variant_kind, primary_classification
    ),
    ALL_MAPPED_CLASSIFICATIONS = map2_chr(
      Consequence, variant_kind, map_all_consequences
    ),
    FLAG_GENE = !is.na(SYMBOL) & SYMBOL %in% flag_genes,
    pass_protein_coding = BIOTYPE == "protein_coding",
    pass_functional = VARIANT_CLASSIFICATION == "Splice_Site" |
      (!is.na(HGVSp) & HGVSp != ""),
    pass_vaf = !is.na(tumour_vaf_percent) &
      tumour_vaf_percent > minimum_vaf_percent,
    pass_alt_reads = var_reads >= minimum_alt_reads,
    pass_total_depth = total_depth >= minimum_total_depth,
    pass_global_population = is.na(GNOMAD_MAX_POPULATION_AF) |
      GNOMAD_MAX_POPULATION_AF <= common_population_af,
    pass_nfe_population = is.na(GNOMAD_NFE_AF) |
      GNOMAD_NFE_AF < maximum_nfe_af,
    PASS_ALL_FILTERS = pass_protein_coding & pass_functional & pass_vaf &
      pass_alt_reads & pass_total_depth & pass_global_population &
      pass_nfe_population,
    POPULATION_FILTER = if_else(pass_global_population, "PASS", "common_variant")
  ) %>%
  transmute(
    SAMPLE = sample_name,
    CANDIDATE_STATUS = analysis_label,
    SYMBOL,
    ENSEMBL_GENE_ID = Gene,
    HGNC_ID,
    SYMBOL_SOURCE,
    GENOME = genome_build,
    CHR = chr,
    START_POS = pos,
    VCF_END_POS = pos + nchar(ref_allele) - 1L,
    STRAND,
    VARIANT_CLASSIFICATION,
    ALL_MAPPED_CLASSIFICATIONS,
    ALL_CONSEQUENCES = Consequence,
    VEP_VARIANT_CLASS = VARIANT_CLASS,
    VARIANT_KIND = variant_kind,
    REF_ALLELE = ref_allele,
    ALT_ALLELE = alt_allele,
    AA_CHANGE,
    HGVSc,
    HGVSp,
    PROTEIN_POSITION = Protein_position,
    AMINO_ACIDS = Amino_acids,
    CODONS = Codons,
    TRANSCRIPT_ID = Feature,
    ENSP,
    SWISSPROT,
    TREMBL,
    UNIPARC,
    UNIPROT_ISOFORM,
    CANONICAL,
    MANE,
    MANE_SELECT,
    MANE_PLUS_CLINICAL,
    BIOTYPE,
    IMPACT,
    EXON,
    INTRON,
    DOMAINS,
    SIFT,
    PolyPhen,
    EXISTING_VARIATION = Existing_variation,
    CLIN_SIG,
    SOMATIC,
    VEP_MAX_AF = MAX_AF,
    VEP_MAX_AF_POPS = MAX_AF_POPS,
    GNOMAD_MAX_POPULATION_AF,
    GNOMAD_NFE_AF,
    POPULATION_FILTER,
    TUMOUR_REF_READ = ref_reads,
    TUMOUR_ALT_READ = var_reads,
    TUMOUR_TOTAL_DEPTH = total_depth,
    AD_DEPTH = ad_depth,
    TUMOUR_VAF_PERCENT = tumour_vaf_percent,
    CALCULATED_AD_VAF_PERCENT = calculated_ad_vaf_percent,
    VAF_DIFFERENCE_PERCENT = vaf_difference_percent,
    DEPTH_COUNT_QC = depth_count_qc,
    VAF_AGREEMENT_QC = vaf_agreement_qc,
    FLAG_GENE,
    pass_protein_coding,
    pass_functional,
    pass_vaf,
    pass_alt_reads,
    pass_total_depth,
    pass_global_population,
    pass_nfe_population,
    PASS_ALL_FILTERS,
    VARIANT_KEY = variant_key,
    SOURCE_VARIANT_FILE = source_variant_file,
    SOURCE_VEP_FILE = source_vep_file
  )

filtered <- analysis_table %>% filter(PASS_ALL_FILTERS)
filtered_nonsyn <- filtered %>%
  filter(VARIANT_CLASSIFICATION %in% nonsynonymous_classes)
filtered_silent <- filtered %>%
  filter(VARIANT_CLASSIFICATION %in% silent_classes)
filtered_other <- filtered %>%
  filter(!VARIANT_CLASSIFICATION %in% c(nonsynonymous_classes, silent_classes))
filtered_nonsyn_flags_excluded <- filtered_nonsyn %>% filter(!FLAG_GENE)

# -----------------------------------------------------------------------------
# Transparent filter attrition and validation summaries
# -----------------------------------------------------------------------------

filter_order <- c(
  "pass_protein_coding", "pass_functional", "pass_vaf", "pass_alt_reads",
  "pass_total_depth", "pass_global_population", "pass_nfe_population"
)
filter_descriptions <- c(
  "BIOTYPE is protein_coding",
  "splice-site classification or a reported HGVSp",
  paste0("VAF > ", minimum_vaf_percent, "%"),
  paste0("ALT reads >= ", minimum_alt_reads),
  paste0("total depth >= ", minimum_total_depth),
  paste0("maximum observed gnomAD population AF <= ", common_population_af,
         " (missing across all populations is retained)"),
  paste0("maximum observed gnomAD NFE AF < ", maximum_nfe_af,
         " (missing in both exome/genome is retained)")
)

remaining <- rep(TRUE, nrow(analysis_table))
attrition <- map2_dfr(filter_order, filter_descriptions, function(field, description) {
  before <- sum(remaining)
  criterion <- analysis_table[[field]] %in% TRUE
  independent_failures <- sum(!criterion)
  remaining <<- remaining & criterion
  tibble(
    filter = field,
    rule = description,
    rows_before = before,
    rows_after = sum(remaining),
    rows_removed_at_step = before - sum(remaining),
    independent_rows_failing_rule = independent_failures
  )
})

validation_summary <- tibble(
  metric = c(
    "variant_table_rows", "vep_rows", "exact_matched_rows",
    "unmatched_variant_rows", "unmatched_primary_contig_rows", "unmatched_vep_rows",
    "diagnostic_normalised_key_candidates_not_joined",
    "duplicate_variant_exact_keys", "duplicate_vep_exact_keys",
    "AD_sum_exceeds_total_depth_rows", "VAF_disagreement_rows",
    "filtered_rows", "filtered_nonsynonymous_rows", "filtered_silent_rows",
    "filtered_other_class_rows", "filtered_flag_gene_rows",
    "filtered_SNV_rows", "filtered_insertion_rows", "filtered_deletion_rows",
    "filtered_other_substitution_rows"
  ),
  value = c(
    nrow(variants), nrow(vep), nrow(matched), nrow(unmatched_variant),
    nrow(unmatched_variant_primary), nrow(unmatched_vep),
    nrow(diagnostic_match_candidates),
    nrow(duplicate_variant_keys), nrow(duplicate_vep_keys),
    sum(analysis_table$DEPTH_COUNT_QC == "AD_SUM_EXCEEDS_DP", na.rm = TRUE),
    sum(analysis_table$VAF_AGREEMENT_QC == "VAF_DISAGREEMENT", na.rm = TRUE),
    nrow(filtered), nrow(filtered_nonsyn), nrow(filtered_silent),
    nrow(filtered_other), sum(filtered$FLAG_GENE, na.rm = TRUE),
    sum(filtered$VARIANT_KIND == "SNV"),
    sum(filtered$VARIANT_KIND == "insertion"),
    sum(filtered$VARIANT_KIND == "deletion"),
    sum(filtered$VARIANT_KIND %in% c("DNP", "TNP", "ONP", "complex_substitution"))
  )
)

per_sample_reconciliation <- tibble(SAMPLE = variant_sample_ids) %>%
  left_join(variants %>% count(SAMPLE = sample_name, name = "variant_table_rows"),
            by = "SAMPLE") %>%
  left_join(vep %>% count(SAMPLE = sample_name_vep, name = "vep_rows"),
            by = "SAMPLE") %>%
  left_join(matched %>% count(SAMPLE = sample_name, name = "exact_matched_rows"),
            by = "SAMPLE") %>%
  left_join(unmatched_variant %>%
              count(SAMPLE = sample_name, name = "unmatched_variant_rows"),
            by = "SAMPLE") %>%
  left_join(unmatched_variant_primary %>%
              count(SAMPLE = sample_name, name = "unmatched_primary_contig_rows"),
            by = "SAMPLE") %>%
  left_join(unmatched_vep %>%
              count(SAMPLE = sample_name_vep, name = "unmatched_vep_rows"),
            by = "SAMPLE") %>%
  left_join(filtered %>% count(SAMPLE, name = "filtered_rows"), by = "SAMPLE") %>%
  left_join(filtered %>% filter(VARIANT_KIND == "SNV") %>%
              count(SAMPLE, name = "filtered_snv_rows"),
            by = "SAMPLE") %>%
  left_join(filtered %>% filter(VARIANT_KIND != "SNV") %>%
              count(SAMPLE, name = "filtered_non_snv_rows"),
            by = "SAMPLE") %>%
  left_join(filtered_nonsyn %>% count(SAMPLE, name = "filtered_nonsyn_rows"),
            by = "SAMPLE") %>%
  mutate(across(-SAMPLE, ~ replace_na(as.integer(.x), 0L)))

run_manifest <- tibble(
  setting = c(
    "run_timestamp", "candidate_status", "genome_build", "variant_table_dir",
    "vep_dir", "results_dir", "vaf_input_scale", "minimum_vaf_percent",
    "minimum_alt_reads", "minimum_total_depth", "common_population_af",
    "maximum_nfe_af", "vaf_disagreement_tolerance_percent", "R_version"
  ),
  value = c(
    format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), analysis_label, genome_build,
    normalizePath(variant_table_dir, winslash = "/", mustWork = TRUE),
    normalizePath(vep_dir, winslash = "/", mustWork = TRUE),
    normalizePath(results_dir, winslash = "/", mustWork = TRUE),
    vaf_input_scale, minimum_vaf_percent, minimum_alt_reads, minimum_total_depth,
    common_population_af, maximum_nfe_af, vaf_disagreement_tolerance_percent,
    R.version.string
  )
)

# -----------------------------------------------------------------------------
# Outputs: primary outputs retain flag genes
# -----------------------------------------------------------------------------

write_tsv(analysis_table,
          file.path(results_dir, "01_TumourOnlyCandidate_WGS_VCF_VEP_Auditable.tsv"))
write_tsv(filtered,
          file.path(results_dir, "02_TumourOnlyCandidate_WGS_Filtered_AllClasses.tsv"))
write_tsv(filtered %>% filter(VARIANT_KIND == "SNV"),
          file.path(results_dir, "02a_TumourOnlyCandidate_WGS_Filtered_SNV.tsv"))
write_tsv(filtered %>% filter(VARIANT_KIND != "SNV"),
          file.path(results_dir, "02b_TumourOnlyCandidate_WGS_Filtered_INDEL_MNV.tsv"))
write_tsv(filtered_nonsyn,
          file.path(results_dir, "03_TumourOnlyCandidate_WGS_Filtered_Nonsyn.tsv"))
write_tsv(filtered_silent,
          file.path(results_dir, "04_TumourOnlyCandidate_WGS_Filtered_Silent.tsv"))
write_tsv(filtered_other,
          file.path(results_dir, "05_TumourOnlyCandidate_WGS_Filtered_OtherClasses.tsv"))
write_tsv(filtered_nonsyn_flags_excluded,
          file.path(results_dir,
                    "06_SensitivityOnly_Filtered_Nonsyn_FlagGenesExcluded.tsv"))
write_tsv(tibble(SYMBOL = flag_genes), file.path(results_dir, "REFERENCE_55_FlagGenes.tsv"))
write_tsv(attrition, file.path(results_dir, "QC_filter_attrition.tsv"))
write_tsv(validation_summary, file.path(results_dir, "QC_validation_summary.tsv"))
write_tsv(per_sample_reconciliation,
          file.path(results_dir, "QC_per_sample_reconciliation.tsv"))
write_tsv(run_manifest, file.path(results_dir, "QC_run_manifest.tsv"))

maf_all <- to_maf_table(filtered)
maf_nonsyn <- to_maf_table(filtered_nonsyn)
maf_all_path <- file.path(
  results_dir, "07_TumourOnlyCandidate_WGS_Filtered_AllClasses.maf"
)
maf_nonsyn_path <- file.path(
  results_dir, "08_TumourOnlyCandidate_WGS_Filtered_Nonsyn_maftools.maf"
)
write_tsv(maf_all, maf_all_path, na = "")
write_tsv(maf_nonsyn, maf_nonsyn_path, na = "")

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(
    filtered_nonsyn,
    file.path(results_dir, "03_TumourOnlyCandidate_WGS_Filtered_Nonsyn.xlsx"),
    overwrite = TRUE
  )
}

message(
  "Completed v4 exact-key SNV/indel processing and standards-aware MAF export. ",
  "Outputs remain tumour-only candidate variants; flag genes were retained in ",
  "primary outputs. Run maftools_basic_visualisation_v4.R separately if required."
)
