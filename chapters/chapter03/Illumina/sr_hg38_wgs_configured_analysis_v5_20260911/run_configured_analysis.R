#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(yaml)
  library(maftools)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("Usage: run_configured_analysis.R CONFIG.yaml [--dry-run]")
config_path <- args[[1]]
dry_run <- "--dry-run" %in% args[-1]
resume_run <- "--resume" %in% args[-1]
refresh_derived <- "--refresh-derived" %in% args[-1]
argument_value <- function(flag, default = "") {
  index <- match(flag, args)
  if (is.na(index) || index == length(args)) return(default)
  args[[index + 1L]]
}
requested_samples_text <- argument_value("--samples")
requested_samples <- if (requested_samples_text == "") character() else
  trimws(strsplit(requested_samples_text, ",", fixed = TRUE)[[1]])
run_directory_override <- argument_value("--run-directory")
config <- yaml::read_yaml(config_path)

as_character_vector <- function(x) unique(as.character(unlist(x, use.names = FALSE)))
is_d_path <- function(path) grepl("^[Dd]:[/\\\\]", path)
safe_name <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)

required_top <- c("project", "executables", "scripts", "analysis_groups", "flag_sets")
missing_top <- setdiff(required_top, names(config))
if (length(missing_top) > 0L) stop("Config missing sections: ", paste(missing_top, collapse = ", "))

input_manifest <- config$project$input_manifest
output_root <- config$project$output_root
rterm <- config$executables$rterm
powershell <- config$executables$powershell %||% "powershell.exe"
vaf_scale <- config$project$vaf_input_scale %||% "fraction"
if (!is_d_path(output_root)) stop("Project output_root must be on D:.")
if (!is_d_path(rterm)) stop("Rterm must be on D:.")
if (!vaf_scale %in% c("fraction", "percent")) stop("vaf_input_scale must be fraction or percent.")

required_paths <- c(
  input_manifest, rterm, config$scripts$prepare_inputs,
  config$scripts$masood_snv, config$scripts$alex_snv_indel,
  config$scripts$basic_maf_summary, config$scripts$custom_multihit_oncoplot
)
missing_paths <- required_paths[!file.exists(required_paths)]
if (length(missing_paths) > 0L) stop("Missing configured path(s): ", paste(missing_paths, collapse = "; "))

manifest <- read_tsv(
  input_manifest,
  col_types = cols(.default = col_character()),
  show_col_types = FALSE,
  progress = FALSE
)
required_manifest_columns <- c(
  "pipeline_id", "biological_name", "include_downstream", "identity_status",
  "vcf_path", "vep_path"
)
missing_manifest <- setdiff(required_manifest_columns, names(manifest))
if (length(missing_manifest) > 0L) {
  stop("Input manifest missing columns: ", paste(missing_manifest, collapse = ", "))
}

groups <- config$analysis_groups
if (length(groups) < 1L) stop("No analysis groups configured.")
sample_plan <- imap_dfr(groups, function(group, group_id) {
  if (length(group$driver_genes) > as.integer(config$visualisation$maximum_driver_genes %||% 20L)) {
    stop("Driver list exceeds maximum for group ", group_id)
  }
  map_dfr(group$samples, function(sample) {
    tibble(
      analysis_group = group_id,
      group_display_name = group$display_name,
      pipeline_id = sample$pipeline_id,
      configured_biological_name = sample$biological_name,
      plot_label = sample$plot_label %||% sample$pipeline_id,
      sample_role = sample$sample_role
    )
  })
})
if (anyDuplicated(sample_plan$pipeline_id)) stop("A pipeline_id occurs in more than one analysis group.")
if (length(requested_samples) > 0L) {
  unknown_requested <- setdiff(requested_samples, sample_plan$pipeline_id)
  if (length(unknown_requested) > 0L) stop("Requested samples absent from config: ", paste(unknown_requested, collapse = ", "))
  sample_plan <- sample_plan %>% filter(pipeline_id %in% requested_samples)
}
missing_samples <- setdiff(sample_plan$pipeline_id, manifest$pipeline_id)
if (length(missing_samples) > 0L) stop("Configured samples absent from manifest: ", paste(missing_samples, collapse = ", "))
sample_plan <- sample_plan %>%
  left_join(manifest, by = "pipeline_id", suffix = c("_configured", "_manifest"))

configured_source_paths <- c(sample_plan$vcf_path, paste0(sample_plan$vcf_path, ".tbi"), sample_plan$vep_path)
missing_source_paths <- configured_source_paths[!file.exists(configured_source_paths)]
if (length(missing_source_paths) > 0L) {
  stop("Configured sample input(s) missing: ", paste(missing_source_paths, collapse = "; "))
}
if (Sys.which(powershell) == "") stop("Configured PowerShell executable is unavailable: ", powershell)
if (Sys.which("docker") == "") stop("Docker CLI is unavailable; input preparation requires Docker Desktop.")

historical_flags <- as_character_vector(config$flag_sets$historical_55$genes)
lung_flags <- as_character_vector(config$flag_sets$lung_high_background$genes)
lung_caution <- as_character_vector(config$flag_sets$lung_context_sensitive_caution$genes)
if (length(historical_flags) != 55L) stop("historical_55 must contain exactly 55 unique genes.")
if (length(lung_flags) < 1L) stop("lung_high_background must not be empty.")

cat("Validated configured analysis plan\n")
print(sample_plan %>% select(analysis_group, pipeline_id, configured_biological_name, plot_label, sample_role, identity_status))
cat("Historical removal genes:", length(historical_flags), "\n")
cat("Lung high-background removal genes:", length(lung_flags), "\n")
if (dry_run) {
  cat("Dry run complete: no analysis outputs were created.\n")
  quit(save = "no", status = 0L)
}

timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
analysis_name <- safe_name(config$project$analysis_name %||% "configured_analysis")
run_name <- if (isTRUE(config$project$append_timestamp)) paste0(analysis_name, "_", timestamp) else analysis_name
run_root <- if (run_directory_override == "") file.path(output_root, run_name) else run_directory_override
if (!is_d_path(run_root)) stop("Run directory must be on D:.")
if (resume_run && !dir.exists(run_root)) stop("Resume requested but run directory does not exist: ", run_root)
if (!resume_run && dir.exists(run_root) && isTRUE(config$project$refuse_existing_run_directory)) {
  stop("Run directory already exists and overwrite is disabled: ", run_root)
}
dir.create(run_root, recursive = TRUE, showWarnings = FALSE)
yaml::write_yaml(config, file.path(run_root, "resolved_config.yaml"))
write_tsv(sample_plan, file.path(run_root, "resolved_sample_plan.tsv"))
runner_argument <- commandArgs(trailingOnly = FALSE)
runner_argument <- sub("^--file=", "", runner_argument[grepl("^--file=", runner_argument)][[1]])
script_paths <- c(
  configured_runner = normalizePath(runner_argument, winslash = "/", mustWork = TRUE),
  configuration = normalizePath(config_path, winslash = "/", mustWork = TRUE),
  prepare_inputs = normalizePath(config$scripts$prepare_inputs, winslash = "/", mustWork = TRUE),
  masood_snv = normalizePath(config$scripts$masood_snv, winslash = "/", mustWork = TRUE),
  alex_snv_indel = normalizePath(config$scripts$alex_snv_indel, winslash = "/", mustWork = TRUE),
  basic_maf_summary = normalizePath(config$scripts$basic_maf_summary, winslash = "/", mustWork = TRUE),
  custom_multihit_oncoplot = normalizePath(config$scripts$custom_multihit_oncoplot, winslash = "/", mustWork = TRUE)
)
script_info <- file.info(script_paths)
write_tsv(
  tibble(
    item = names(script_paths), path = unname(script_paths),
    md5 = unname(tools::md5sum(script_paths)),
    size_bytes = script_info$size,
    modified = format(script_info$mtime, "%Y-%m-%dT%H:%M:%S%z")
  ),
  file.path(run_root, "script_provenance.tsv")
)
input_paths <- c(sample_plan$vcf_path, paste0(sample_plan$vcf_path, ".tbi"), sample_plan$vep_path)
input_info <- file.info(input_paths)
write_tsv(
  tibble(
    path = input_paths, size_bytes = input_info$size,
    modified = format(input_info$mtime, "%Y-%m-%dT%H:%M:%S%z")
  ),
  file.path(run_root, "input_provenance.tsv")
)
write_tsv(
  tibble(
    run_started = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    r_version = R.version.string,
    yaml_version = as.character(packageVersion("yaml")),
    tidyverse_version = as.character(packageVersion("tidyverse")),
    maftools_version = as.character(packageVersion("maftools")),
    selected_samples = paste(sample_plan$pipeline_id, collapse = ","),
    resume = resume_run,
    refresh_derived = refresh_derived,
    run_root = normalizePath(run_root, winslash = "/", mustWork = TRUE)
  ),
  file.path(run_root, "run_manifest.tsv")
)

marker_complete <- function(marker, expected_paths = character()) {
  resume_run && file.exists(marker) && all(file.exists(expected_paths))
}

write_marker <- function(marker) {
  dir.create(dirname(marker), recursive = TRUE, showWarnings = FALSE)
  writeLines(format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), marker, useBytes = TRUE)
}

restore_environment <- function(old_values) {
  for (name in names(old_values)) {
    if (is.na(old_values[[name]])) Sys.unsetenv(name) else do.call(Sys.setenv, setNames(list(old_values[[name]]), name))
  }
}

run_r_script <- function(script, env_values, log_path) {
  dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
  temp_paths <- unique(unname(env_values[intersect(c("TMP", "TEMP", "TMPDIR"), names(env_values))]))
  walk(temp_paths, ~ dir.create(.x, recursive = TRUE, showWarnings = FALSE))
  env_names <- names(env_values)
  old <- Sys.getenv(env_names, unset = NA_character_)
  names(old) <- env_names
  on.exit(restore_environment(old), add = TRUE)
  do.call(Sys.setenv, as.list(env_values))
  status <- system2(
    rterm,
    args = c("--vanilla", "--slave", paste0("--file=", shQuote(script))),
    stdout = log_path,
    stderr = log_path
  )
  if (!identical(status, 0L)) stop("R script failed; see ", log_path)
}

run_prepare <- function(sample_id, output_dir, log_path) {
  dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
  status <- system2(
    powershell,
    args = c(
      "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", shQuote(config$scripts$prepare_inputs),
      "-ManifestPath", shQuote(input_manifest), "-SampleId", sample_id,
      "-OutputRoot", shQuote(output_dir), "-RtermPath", shQuote(rterm)
    ),
    stdout = log_path,
    stderr = log_path
  )
  if (!identical(status, 0L)) stop("Input preparation failed for ", sample_id, "; see ", log_path)
}

read_character_tsv <- function(path) {
  if (!file.exists(path)) stop("Expected output missing: ", path)
  read_tsv(path, col_types = cols(.default = col_character()), show_col_types = FALSE, progress = FALSE)
}

add_metadata <- function(data, plan_row) {
  data %>% mutate(
    ANALYSIS_GROUP = plan_row$analysis_group,
    BIOLOGICAL_NAME = plan_row$configured_biological_name,
    SAMPLE_ROLE = plan_row$sample_role,
    IDENTITY_STATUS = plan_row$identity_status,
    .after = SAMPLE
  )
}

uniprot_columns <- c("SWISSPROT", "TREMBL", "UNIPARC", "UNIPROT_ISOFORM")
add_uniprot <- function(data, alex_primary = NULL, enabled = FALSE) {
  if (!enabled) return(data)
  if (!all(uniprot_columns %in% names(data))) {
    if (is.null(alex_primary) || !"VARIANT_KEY" %in% names(data)) {
      stop("Cannot add UniProt fields: no VEP UniProt columns or Alex lookup are available.")
    }
    lookup <- alex_primary %>% select(VARIANT_KEY, any_of(uniprot_columns))
    duplicate_lookup_keys <- lookup %>% count(VARIANT_KEY) %>% filter(n > 1L)
    if (nrow(duplicate_lookup_keys) > 0L) {
      stop("UniProt lookup contains duplicate VARIANT_KEY values; refusing an ambiguous join.")
    }
    data <- data %>% left_join(lookup, by = "VARIANT_KEY")
  }
  for (field in setdiff(uniprot_columns, names(data))) data[[field]] <- NA_character_
  data %>% mutate(
    UniProt_accession = na_if(SWISSPROT, ""),
    UniProt_mapping_status = case_when(
      !is.na(UniProt_accession) ~ "reviewed_Swiss-Prot_accession_from_VEP_116",
      !is.na(na_if(TREMBL, "")) ~ "unreviewed_TrEMBL_only_from_VEP_116",
      !is.na(na_if(UNIPARC, "")) ~ "UniParc_only_from_VEP_116",
      TRUE ~ "no_UniProt_identifier_in_VEP_116"
    )
  )
}

make_uniprot_bridge <- function(data) {
  required <- c(
    "SAMPLE", "SYMBOL", "VARIANT_KEY", "TRANSCRIPT_ID", "SWISSPROT",
    "UNIPROT_ISOFORM", "UniProt_accession", "UniProt_mapping_status"
  )
  missing <- setdiff(required, names(data))
  if (length(missing) > 0L) stop("Cannot build UniProt bridge; missing: ", paste(missing, collapse = ", "))
  data %>%
    transmute(
      SAMPLE, SYMBOL, VARIANT_KEY, TRANSCRIPT_ID,
      UniProt_accession_raw = UniProt_accession,
      UniProt_isoform_raw = UNIPROT_ISOFORM,
      UniProt_mapping_status
    ) %>%
    separate_rows(UniProt_accession_raw, sep = "[&,;]") %>%
    mutate(
      UniProt_accession = na_if(trimws(UniProt_accession_raw), ""),
      UniProt_accession = str_replace(UniProt_accession, "^sp\\|", ""),
      UniProt_accession = str_replace(UniProt_accession, "\\|.*$", ""),
      UniProt_accession_base = str_remove(UniProt_accession, "-[0-9]+$")
    ) %>%
    select(-UniProt_accession_raw) %>%
    distinct()
}

write_flag_reconciliation <- function(primary, selected, branch, drivers, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  expected_genes <- switch(
    branch,
    retained = character(),
    historical_55_removed = historical_flags,
    lung_high_background_removed = lung_flags,
    stop("Unknown flag branch: ", branch)
  )
  expected <- if (length(expected_genes) == 0L) primary else primary %>% filter(!SYMBOL %in% expected_genes)
  key_columns <- intersect(c("SAMPLE", "VARIANT_KEY", "SYMBOL", "TRANSCRIPT_ID"), names(primary))
  expected_keys <- expected %>% select(all_of(key_columns)) %>% distinct()
  selected_keys <- selected %>% select(all_of(key_columns)) %>% distinct()
  missing_expected <- anti_join(expected_keys, selected_keys, by = key_columns)
  unexpected_selected <- anti_join(selected_keys, expected_keys, by = key_columns)
  removed_rows <- if (length(expected_genes) == 0L) primary[0, , drop = FALSE] else primary %>% filter(SYMBOL %in% expected_genes)
  if (nrow(missing_expected) > 0L || nrow(unexpected_selected) > 0L) {
    stop("Flag-filter reconciliation failed for branch ", branch)
  }
  if (branch == "lung_high_background_removed") {
    context_primary <- primary %>% filter(SYMBOL %in% lung_caution) %>% select(all_of(key_columns)) %>% distinct()
    context_selected <- selected %>% filter(SYMBOL %in% lung_caution) %>% select(all_of(key_columns)) %>% distinct()
    if (nrow(anti_join(context_primary, context_selected, by = key_columns)) > 0L) {
      stop("A context-sensitive lung caution gene was removed unexpectedly.")
    }
  }
  write_tsv(
    tibble(
      branch,
      primary_rows = nrow(primary),
      expected_selected_rows = nrow(expected),
      actual_selected_rows = nrow(selected),
      removed_rows = nrow(removed_rows),
      missing_expected_rows = nrow(missing_expected),
      unexpected_selected_rows = nrow(unexpected_selected),
      reconciliation_status = "PASS"
    ),
    file.path(output_dir, "flag_filter_reconciliation.tsv")
  )
  write_tsv(removed_rows, file.path(output_dir, "flag_removed_variants.tsv"), na = "")
  write_tsv(
    removed_rows %>% filter(SYMBOL %in% drivers) %>% distinct(SYMBOL) %>% arrange(SYMBOL),
    file.path(output_dir, "driver_genes_removed_by_flag_filter.tsv"), na = ""
  )
  write_tsv(
    removed_rows %>% count(SYMBOL, name = "variant_rows") %>% arrange(desc(variant_rows), SYMBOL),
    file.path(output_dir, "flag_removed_gene_counts.tsv"), na = ""
  )
}

variant_type_from_alleles <- function(ref, alt) case_when(
  nchar(ref) == 1L & nchar(alt) == 1L ~ "SNP",
  nchar(ref) < nchar(alt) ~ "INS",
  nchar(ref) > nchar(alt) ~ "DEL",
  nchar(ref) == 2L & nchar(alt) == 2L ~ "DNP",
  nchar(ref) == 3L & nchar(alt) == 3L ~ "TNP",
  TRUE ~ "ONP"
)

to_maf <- function(data) {
  required <- c("SAMPLE", "SYMBOL", "CHR", "START_POS", "STRAND", "VARIANT_CLASSIFICATION", "REF_ALLELE", "ALT_ALLELE")
  missing <- setdiff(required, names(data))
  if (length(missing) > 0L) stop("Cannot construct MAF; missing: ", paste(missing, collapse = ", "))
  end_value <- if ("VCF_END_POS" %in% names(data)) data$VCF_END_POS else if ("END_POS" %in% names(data)) data$END_POS else data$START_POS
  aa_value <- if ("AA_CHANGE" %in% names(data)) data$AA_CHANGE else NA_character_
  hgvsc_value <- if ("HGVSc" %in% names(data)) data$HGVSc else NA_character_
  hgvsp_value <- if ("HGVSp" %in% names(data)) data$HGVSp else NA_character_
  transcript_value <- if ("TRANSCRIPT_ID" %in% names(data)) data$TRANSCRIPT_ID else NA_character_
  depth_value <- if ("TUMOUR_TOTAL_DEPTH" %in% names(data)) data$TUMOUR_TOTAL_DEPTH else NA_character_
  ref_count <- if ("TUMOUR_REF_READ" %in% names(data)) data$TUMOUR_REF_READ else NA_character_
  alt_count <- if ("TUMOUR_ALT_READ" %in% names(data)) data$TUMOUR_ALT_READ else NA_character_
  vaf_value <- if ("TUMOUR_VAF_PERCENT" %in% names(data)) suppressWarnings(as.numeric(data$TUMOUR_VAF_PERCENT)) / 100 else NA_real_
  result <- tibble(
    Hugo_Symbol = data$SYMBOL,
    Entrez_Gene_Id = "",
    Center = "ShortReadWGS",
    NCBI_Build = "GRCh38",
    Chromosome = data$CHR,
    Start_Position = data$START_POS,
    End_Position = end_value,
    Strand = data$STRAND,
    Variant_Classification = data$VARIANT_CLASSIFICATION,
    Variant_Type = variant_type_from_alleles(data$REF_ALLELE, data$ALT_ALLELE),
    Reference_Allele = data$REF_ALLELE,
    Tumor_Seq_Allele1 = data$REF_ALLELE,
    Tumor_Seq_Allele2 = data$ALT_ALLELE,
    dbSNP_RS = "",
    Tumor_Sample_Barcode = data$SAMPLE,
    Mutation_Status = "Unknown",
    HGVSc = hgvsc_value,
    HGVSp = hgvsp_value,
    HGVSp_Short = aa_value,
    Transcript_ID = transcript_value,
    t_depth = depth_value,
    t_ref_count = ref_count,
    t_alt_count = alt_count,
    t_vaf = vaf_value,
    Candidate_Status = "TumourOnlyCandidate",
    ANALYSIS_GROUP = data$ANALYSIS_GROUP,
    BIOLOGICAL_NAME = data$BIOLOGICAL_NAME,
    SAMPLE_ROLE = data$SAMPLE_ROLE,
    IDENTITY_STATUS = data$IDENTITY_STATUS,
    VARIANT_KEY = data$VARIANT_KEY
  )
  for (field in c(uniprot_columns, "UniProt_accession", "UniProt_mapping_status")) {
    if (field %in% names(data)) result[[field]] <- data[[field]]
  }
  result
}

write_pdf <- function(path, expression, width = 11, height = 7) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  grDevices::pdf(path, width = width, height = height, onefile = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expression)
}

try_pdf <- function(path, expression, error_path, width = 11, height = 7) {
  tryCatch(
    {
      write_pdf(path, expression, width = width, height = height)
      TRUE
    },
    error = function(condition) {
      write_tsv(tibble(plot = basename(path), error = conditionMessage(condition)), error_path)
      FALSE
    }
  )
}

make_maftools_outputs <- function(maf_table, maf_source_path, drivers, table_dir, figure_dir, plot_labels = NULL) {
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  resolved <- maf_table %>% filter(!is.na(Hugo_Symbol), !Hugo_Symbol %in% c("", "NA", "Unknown"))
  if (nrow(resolved) == 0L) {
    write_tsv(tibble(reason = "No resolved gene rows available"), file.path(table_dir, "maftools_plot_skips.tsv"))
    return(invisible(NULL))
  }
  if (!is.null(plot_labels)) {
    resolved <- resolved %>% mutate(
      Tumor_Sample_Barcode = coalesce(unname(plot_labels[Tumor_Sample_Barcode]), Tumor_Sample_Barcode)
    )
  }
  maf_object <- maftools::read.maf(
    maf = resolved, rmFlags = FALSE, removeDuplicatedVariants = TRUE,
    useAll = TRUE, verbose = FALSE
  )
  label_path <- file.path(table_dir, "maftools_plot_labels.tsv")
  label_table <- if (is.null(plot_labels)) {
    tibble(pipeline_id = unique(maf_table$Tumor_Sample_Barcode), plot_label = pipeline_id)
  } else {
    tibble(pipeline_id = names(plot_labels), plot_label = unname(plot_labels))
  }
  write_tsv(label_table, label_path)
  summary_log <- file.path(table_dir, "basic_maf_summary_render.log")
  summary_status <- system2(
    rterm,
    args = c(
      "--vanilla", "--slave", paste0("--file=", shQuote(config$scripts$basic_maf_summary)),
      "--args", shQuote(maf_source_path),
      shQuote(file.path(figure_dir, "01_maf_summary.pdf")), shQuote(label_path)
    ),
    stdout = summary_log, stderr = summary_log
  )
  if (!identical(summary_status, 0L)) stop("Basic MAF summary render failed; see ", summary_log)
  present <- drivers[drivers %in% unique(resolved$Hugo_Symbol)]
  write_tsv(tibble(driver_gene = drivers, observed = drivers %in% present), file.path(table_dir, "driver_gene_presence.tsv"))
  if (length(present) >= 2L) {
    try_pdf(
      file.path(figure_dir, "02_driver_oncoplot.pdf"),
      suppressWarnings(maftools::oncoplot(
        maf = maf_object, genes = present, keepGeneOrder = TRUE,
        showTumorSampleBarcodes = TRUE
      )),
      file.path(table_dir, "driver_oncoplot_error.tsv"),
      width = 12, height = max(6, 2.8 + 0.3 * length(present))
    )
  } else {
    write_tsv(
      tibble(reason = paste0("maftools oncoplot requires at least two observed configured driver genes; found ", length(present))),
      file.path(table_dir, "driver_oncoplot_skipped.tsv")
    )
  }
  # Retrieve summaries after plotting: maftools/data.table accessors can mutate
  # internal ordering by reference, which distorted later one-sample dashboards.
  write_tsv(as_tibble(maftools::getSampleSummary(maf_object)), file.path(table_dir, "maftools_sample_summary.tsv"))
  write_tsv(as_tibble(maftools::getGeneSummary(maf_object)), file.path(table_dir, "maftools_gene_summary.tsv"))
}

run_custom_multihit <- function(maf_path, samples, drivers, label_path, table_dir, figure_dir) {
  log_path <- file.path(table_dir, "custom_driver_multihit_oncoplot.log")
  status <- system2(
    rterm,
    args = c(
      "--vanilla", "--slave", paste0("--file=", shQuote(config$scripts$custom_multihit_oncoplot)),
      "--args", shQuote(maf_path), shQuote(figure_dir), shQuote(table_dir),
      shQuote(paste(samples, collapse = ",")), shQuote(paste(drivers, collapse = ",")),
      shQuote(label_path)
    ),
    stdout = log_path, stderr = log_path
  )
  if (!identical(status, 0L)) stop("Custom multi-hit oncoplot failed; see ", log_path)
}

branch_table <- function(primary, pipeline, branch) {
  switch(
    branch,
    retained = primary,
    historical_55_removed = primary %>% filter(!SYMBOL %in% historical_flags),
    lung_high_background_removed = primary %>% filter(!SYMBOL %in% lung_flags),
    stop("Unsupported branch '", branch, "' for ", pipeline)
  )
}

annotate_configured_flags <- function(data, branch) {
  data %>% mutate(
    CONFIG_FLAG_BRANCH = branch,
    HISTORICAL_55_FLAG_GENE = if_else(!is.na(SYMBOL) & SYMBOL %in% historical_flags, "TRUE", "FALSE"),
    LUNG_HIGH_BACKGROUND_FLAG_GENE = if_else(!is.na(SYMBOL) & SYMBOL %in% lung_flags, "TRUE", "FALSE"),
    LUNG_CONTEXT_SENSITIVE_CAUTION_GENE = if_else(!is.na(SYMBOL) & SYMBOL %in% lung_caution, "TRUE", "FALSE")
  )
}

configured_flag_reference <- function(branch) {
  genes <- switch(
    branch,
    retained = character(),
    historical_55_removed = historical_flags,
    lung_high_background_removed = lung_flags,
    character()
  )
  tibble(CONFIG_FLAG_BRANCH = branch, SYMBOL = genes)
}

collection <- list()
for (row_index in seq_len(nrow(sample_plan))) {
  plan_row <- sample_plan[row_index, , drop = FALSE]
  group_id <- plan_row$analysis_group[[1]]
  sample_id <- plan_row$pipeline_id[[1]]
  group_config <- groups[[group_id]]
  sample_root <- file.path(run_root, group_id, sample_id)
  dirs <- list(
    prepared = file.path(sample_root, "data", "prepared_inputs"),
    masood_raw = file.path(sample_root, "data", "masood", "raw_results"),
    alex_raw = file.path(sample_root, "data", "alex", "raw_results"),
    logs = file.path(sample_root, "logs")
  )
  walk(dirs, ~ dir.create(.x, recursive = TRUE, showWarnings = FALSE))
  write_tsv(plan_row, file.path(sample_root, "sample_metadata.tsv"))

  prepare_expected <- c(
    file.path(dirs$prepared, "variant_tables", paste0("PON.vs.", sample_id, ".tsv")),
    file.path(dirs$prepared, "vep", paste0("PON.vs.", sample_id, ".tsv"))
  )
  prepare_marker <- file.path(sample_root, ".complete", "01_prepare_inputs.complete")
  if (!marker_complete(prepare_marker, prepare_expected)) {
    run_prepare(sample_id, dirs$prepared, file.path(dirs$logs, "01_prepare_inputs.log"))
    if (!all(file.exists(prepare_expected))) stop("Preparation completed but expected outputs are missing for ", sample_id)
    write_marker(prepare_marker)
  }
  common_env <- c(
    VARIANT_TABLE_DIR = file.path(dirs$prepared, "variant_tables"),
    VEP_DIR = file.path(dirs$prepared, "vep"),
    VAF_INPUT_SCALE = vaf_scale
  )
  masood_expected <- file.path(dirs$masood_raw, "03_TumourOnly_WGS_SNV_Filtered_Nonsyn.tsv")
  masood_marker <- file.path(sample_root, ".complete", "02_masood_snv.complete")
  if (!marker_complete(masood_marker, masood_expected)) {
    run_r_script(
      config$scripts$masood_snv,
      c(common_env, RESULTS_DIR = dirs$masood_raw,
        TMP = file.path(sample_root, "tmp", "masood"),
        TEMP = file.path(sample_root, "tmp", "masood"),
        TMPDIR = file.path(sample_root, "tmp", "masood")),
      file.path(dirs$logs, "02_masood_snv.log")
    )
    if (!file.exists(masood_expected)) stop("Masood completed but its primary output is missing for ", sample_id)
    write_marker(masood_marker)
  }
  alex_expected <- c(
    file.path(dirs$alex_raw, "03_TumourOnlyCandidate_WGS_Filtered_Nonsyn.tsv"),
    file.path(dirs$alex_raw, "01_TumourOnlyCandidate_WGS_VCF_VEP_Auditable.tsv")
  )
  alex_marker <- file.path(sample_root, ".complete", "03_alex_snv_indel.complete")
  if (!marker_complete(alex_marker, alex_expected)) {
    run_r_script(
      config$scripts$alex_snv_indel,
      c(common_env, RESULTS_DIR = dirs$alex_raw,
        TMP = file.path(sample_root, "tmp", "alex"),
        TEMP = file.path(sample_root, "tmp", "alex"),
        TMPDIR = file.path(sample_root, "tmp", "alex")),
      file.path(dirs$logs, "03_alex_snv_indel.log")
    )
    if (!all(file.exists(alex_expected))) stop("Alex completed but an expected output is missing for ", sample_id)
    write_marker(alex_marker)
  }

  masood_primary <- read_character_tsv(file.path(dirs$masood_raw, "03_TumourOnly_WGS_SNV_Filtered_Nonsyn.tsv"))
  alex_primary <- read_character_tsv(file.path(dirs$alex_raw, "03_TumourOnlyCandidate_WGS_Filtered_Nonsyn.tsv"))
  alex_uniprot_lookup <- read_character_tsv(file.path(dirs$alex_raw, "01_TumourOnlyCandidate_WGS_VCF_VEP_Auditable.tsv"))
  uniprot_enabled <- group_id %in% as_character_vector(config$uniprot$enabled_groups)

  pipeline_specs <- list(
    masood = list(primary = masood_primary, branches = as_character_vector(group_config$masood_branches)),
    alex = list(primary = alex_primary, branches = as_character_vector(group_config$alex_branches))
  )
  for (pipeline_id in names(pipeline_specs)) {
    spec <- pipeline_specs[[pipeline_id]]
    for (branch in spec$branches) {
      table_dir <- file.path(sample_root, "tables", pipeline_id, branch)
      data_dir <- file.path(sample_root, "data", pipeline_id, branch)
      figure_dir <- file.path(sample_root, "figures", pipeline_id, branch)
      branch_expected <- c(
        file.path(table_dir, "filtered_nonsynonymous.tsv"),
        file.path(data_dir, "filtered_nonsynonymous.maf"),
        file.path(table_dir, "flag_filter_reconciliation.tsv")
      )
      branch_marker <- file.path(sample_root, ".complete", paste0("04_", pipeline_id, "_", branch, ".complete"))
      if (!refresh_derived && marker_complete(branch_marker, branch_expected)) {
        selected <- read_character_tsv(branch_expected[[1]])
        maf <- read_character_tsv(branch_expected[[2]])
        key <- paste(group_id, pipeline_id, branch, sep = "|")
        collection[[key]] <- append(collection[[key]] %||% list(), list(list(table = selected, maf = maf)))
        next
      }
      selected_raw <- branch_table(spec$primary, pipeline_id, branch)
      write_flag_reconciliation(
        spec$primary, selected_raw, branch, as_character_vector(group_config$driver_genes), table_dir
      )
      selected <- selected_raw %>%
        add_metadata(plan_row) %>%
        annotate_configured_flags(branch)
      selected <- add_uniprot(selected, alex_primary = alex_uniprot_lookup, enabled = uniprot_enabled)
      maf <- to_maf(selected)
      dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
      dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
      write_tsv(selected, file.path(table_dir, "filtered_nonsynonymous.tsv"), na = "")
      write_tsv(configured_flag_reference(branch), file.path(table_dir, "configured_flag_genes_removed.tsv"), na = "")
      if (uniprot_enabled) {
        write_tsv(
          make_uniprot_bridge(selected),
          file.path(table_dir, "uniprot_variant_accession_bridge.tsv"),
          na = ""
        )
        write_tsv(
          selected %>% count(UniProt_mapping_status, name = "variant_rows") %>% arrange(desc(variant_rows)),
          file.path(table_dir, "uniprot_mapping_summary.tsv")
        )
        write_tsv(
          selected %>%
            filter(is.na(UniProt_accession)) %>%
            select(
              SAMPLE, SYMBOL, VARIANT_KEY, SWISSPROT, TREMBL, UNIPARC,
              UNIPROT_ISOFORM, UniProt_mapping_status, everything()
            ),
          file.path(table_dir, "uniprot_accession_unmapped_variants.tsv"),
          na = ""
        )
      }
      maf_path <- file.path(data_dir, "filtered_nonsynonymous.maf")
      write_tsv(maf, maf_path, na = "")
      maf_plot_input <- read_tsv(maf_path, show_col_types = FALSE, progress = FALSE)
      sample_label <- setNames(plan_row$plot_label[[1]], sample_id)
      make_maftools_outputs(
        maf_plot_input, maf_path, as_character_vector(group_config$driver_genes), table_dir, figure_dir,
        plot_labels = sample_label
      )
      write_marker(branch_marker)
      key <- paste(group_id, pipeline_id, branch, sep = "|")
      collection[[key]] <- append(collection[[key]] %||% list(), list(list(table = selected, maf = maf)))
    }
  }

  if (group_id == "lung" && all(c("retained", "lung_high_background_removed") %in% as_character_vector(group_config$alex_branches))) {
    comparison_dir <- file.path(sample_root, "tables", "alex", "flag_comparison")
    dir.create(comparison_dir, recursive = TRUE, showWarnings = FALSE)
    alex_retained <- alex_primary %>% add_metadata(plan_row) %>% annotate_configured_flags("retained")
    alex_removed <- alex_primary %>% filter(!SYMBOL %in% lung_flags)
    removed_rows <- alex_retained %>% filter(SYMBOL %in% lung_flags)
    write_tsv(
      tibble(
        SAMPLE = sample_id,
        retained_rows = nrow(alex_retained),
        high_background_removed_rows = nrow(alex_removed),
        rows_removed = nrow(removed_rows)
      ),
      file.path(comparison_dir, "retained_vs_removed_summary.tsv")
    )
    write_tsv(removed_rows, file.path(comparison_dir, "variants_removed_by_lung_high_background_flags.tsv"), na = "")
  }

  readme <- c(
    paste0("# ", sample_id), "",
    paste0("Biological name: ", plan_row$configured_biological_name),
    paste0("Analysis group: ", group_id),
    paste0("Sample role: ", plan_row$sample_role),
    paste0("Identity status: ", plan_row$identity_status), "",
    "data contains prepared inputs, raw filter outputs and branch-specific MAF files.",
    "tables contains branch-specific filtered tables and maftools summaries.",
    "figures contains basic maftools summaries and configured driver-gene oncoplots.",
    "logs contains the sequential preparation and filter logs.", "",
    "All calls are tumour-only candidates. HFOB 1.19 is a normal osteoblast control and is not a tumour sample."
  )
  writeLines(readme, file.path(sample_root, "README.md"), useBytes = TRUE)
}

for (key in names(collection)) {
  parts <- strsplit(key, "\\|", fixed = FALSE)[[1]]
  group_id <- parts[[1]]; pipeline_id <- parts[[2]]; branch <- parts[[3]]
  group_config <- groups[[group_id]]
  merged_root <- file.path(run_root, group_id, "merged", pipeline_id, branch)
  table_dir <- file.path(merged_root, "tables")
  data_dir <- file.path(merged_root, "data")
  figure_dir <- file.path(merged_root, "figures")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  merged_table <- bind_rows(map(collection[[key]], "table"))
  merged_maf <- bind_rows(map(collection[[key]], "maf"))
  write_tsv(merged_table, file.path(table_dir, "merged_filtered_nonsynonymous.tsv"), na = "")
  merged_maf_path <- file.path(data_dir, "merged_filtered_nonsynonymous.maf")
  write_tsv(merged_maf, merged_maf_path, na = "")
  merged_maf_plot_input <- read_tsv(merged_maf_path, show_col_types = FALSE, progress = FALSE)
  if (group_id == "osteosarcoma") {
    write_tsv(
      make_uniprot_bridge(merged_table),
      file.path(table_dir, "merged_uniprot_variant_accession_bridge.tsv"),
      na = ""
    )
    write_tsv(
      merged_table %>%
        count(SAMPLE, UniProt_mapping_status, name = "variant_rows") %>%
        arrange(SAMPLE, desc(variant_rows)),
      file.path(table_dir, "merged_uniprot_mapping_summary.tsv")
    )
    write_tsv(
      merged_table %>%
        filter(is.na(UniProt_accession)) %>%
        select(
          SAMPLE, SYMBOL, VARIANT_KEY, SWISSPROT, TREMBL, UNIPARC,
          UNIPROT_ISOFORM, UniProt_mapping_status, everything()
        ),
      file.path(table_dir, "merged_uniprot_accession_unmapped_variants.tsv"),
      na = ""
    )
  }
  group_plot_plan <- sample_plan %>% filter(analysis_group == group_id)
  samples <- group_plot_plan$pipeline_id
  plot_labels <- setNames(group_plot_plan$plot_label, group_plot_plan$pipeline_id)
  make_maftools_outputs(
    merged_maf_plot_input, merged_maf_path, as_character_vector(group_config$driver_genes), table_dir, figure_dir,
    plot_labels = plot_labels
  )
  run_custom_multihit(
    merged_maf_path, samples, as_character_vector(group_config$driver_genes),
    file.path(table_dir, "maftools_plot_labels.tsv"), table_dir, figure_dir
  )
}

for (group_id in names(groups)) {
  group_config <- groups[[group_id]]
  group_root <- file.path(run_root, group_id)
  roles <- map_chr(group_config$samples, "sample_role")
  writeLines(
    c(
      paste0("# ", group_config$display_name), "",
      paste0("Pipeline samples in this run: ", paste((sample_plan %>% filter(analysis_group == group_id))$pipeline_id, collapse = ", ")),
      paste0("Configured sample roles: ", paste(unique(roles), collapse = ", ")), "",
      paste0("Configured driver genes: ", paste(as_character_vector(group_config$driver_genes), collapse = ", ")), "",
      "Each sample was processed independently before branch-specific outputs were merged.",
      "The merged directory contains separate Masood and Alex tables, MAFs, maftools summaries and custom multi-hit driver plots.",
      if (group_id == "osteosarcoma") "Hfob_p2 is included as a normal osteoblast control and must not be described as an osteosarcoma tumour line." else
        "H1975 retains its identity-QC-pending metadata in every output."
    ),
    file.path(group_root, "README.md"), useBytes = TRUE
  )
}

lung_retained_key <- "lung|alex|retained"
lung_removed_key <- "lung|alex|lung_high_background_removed"
if (all(c(lung_retained_key, lung_removed_key) %in% names(collection))) {
  retained <- bind_rows(map(collection[[lung_retained_key]], "table"))
  removed <- bind_rows(map(collection[[lung_removed_key]], "table"))
  compare_dir <- file.path(run_root, "lung", "merged", "alex", "flag_comparison", "tables")
  dir.create(compare_dir, recursive = TRUE, showWarnings = FALSE)
  removed_rows <- retained %>% anti_join(removed %>% select(VARIANT_KEY), by = "VARIANT_KEY")
  summary <- retained %>% count(SAMPLE, name = "retained_rows") %>%
    full_join(removed %>% count(SAMPLE, name = "high_background_removed_rows"), by = "SAMPLE") %>%
    mutate(across(where(is.numeric), ~ replace_na(.x, 0L)), rows_removed = retained_rows - high_background_removed_rows)
  write_tsv(removed_rows, file.path(compare_dir, "variants_removed_by_lung_high_background_flags.tsv"), na = "")
  write_tsv(
    removed_rows %>% count(SAMPLE, SYMBOL, name = "variant_rows") %>% arrange(SAMPLE, desc(variant_rows), SYMBOL),
    file.path(compare_dir, "removed_gene_counts_by_sample.tsv"), na = ""
  )
  write_tsv(summary, file.path(compare_dir, "retained_vs_removed_summary.tsv"), na = "")
  write_tsv(tibble(SYMBOL = lung_flags), file.path(compare_dir, "lung_high_background_flag_genes.tsv"))
  write_tsv(tibble(SYMBOL = lung_caution), file.path(compare_dir, "lung_context_sensitive_caution_genes_not_removed.tsv"))
}

writeLines(
  c(
    "# Configured lung and osteosarcoma analysis", "",
    "Every sample was prepared and filtered independently.",
    "Masood contains SNVs only; Alex contains SNVs, indels and MNVs.",
    "Osteosarcoma branches use the colleague-validated historical 55-gene removal.",
    "Lung Masood is flag-retained. Lung Alex contains retained and high-background-removed branches.",
    "Hfob_p2 is included as a normal osteoblast control, not an osteosarcoma tumour line.",
    "Osteosarcoma tables retain VEP UniProt identifiers and add explicit UniProt join columns.",
    "No rainfall plots are generated. All outputs remain tumour-only candidate calls."
  ),
  file.path(run_root, "README.md"), useBytes = TRUE
)

cat("Configured analysis completed at:", normalizePath(run_root, winslash = "/", mustWork = TRUE), "\n")
