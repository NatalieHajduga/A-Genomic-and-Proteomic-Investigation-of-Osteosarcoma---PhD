#!/usr/bin/env Rscript

# Standalone configured-driver oncoplot. Each distinct event in a sample/gene
# cell is retained and drawn as an equal-width coloured slice; no event is
# collapsed to a single "Multi_Hit" category.

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
  stop(
    "Usage: custom_driver_multihit_oncoplot_v5.R INPUT_MAF FIGURE_DIR TABLE_DIR ",
    "SAMPLES_CSV DRIVERS_CSV LABEL_TSV"
  )
}

maf_path <- args[[1]]
figure_dir <- args[[2]]
table_dir <- args[[3]]
selected_samples <- trimws(strsplit(args[[4]], ",", fixed = TRUE)[[1]])
drivers <- trimws(strsplit(args[[5]], ",", fixed = TRUE)[[1]])
label_path <- args[[6]]

if (!file.exists(maf_path) || file.info(maf_path)$size == 0L) stop("Input MAF is missing or empty.")
if (!file.exists(label_path)) stop("Plot-label table is missing.")
if (length(selected_samples) < 1L || length(selected_samples) > 5L) {
  stop("The custom oncoplot supports one to five samples; found ", length(selected_samples), ".")
}
if (length(drivers) < 1L || length(drivers) > 20L) stop("Supply between one and 20 driver genes.")
if (anyDuplicated(selected_samples)) stop("Selected sample IDs must be unique.")
if (anyDuplicated(drivers)) stop("Driver genes must be unique.")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

maf_rows <- read_tsv(
  maf_path, col_types = cols(.default = col_character()), na = character(),
  show_col_types = FALSE, progress = FALSE
)
required <- c(
  "Tumor_Sample_Barcode", "Hugo_Symbol", "Chromosome", "Start_Position",
  "Reference_Allele", "Tumor_Seq_Allele2", "Variant_Classification"
)
missing <- setdiff(required, names(maf_rows))
if (length(missing) > 0L) stop("Input MAF is missing: ", paste(missing, collapse = ", "))
missing_samples <- setdiff(selected_samples, unique(maf_rows$Tumor_Sample_Barcode))
if (length(missing_samples) > 0L) stop("Requested samples absent from MAF: ", paste(missing_samples, collapse = ", "))

labels <- read_tsv(label_path, col_types = cols(.default = col_character()), show_col_types = FALSE)
if (!all(c("pipeline_id", "plot_label") %in% names(labels))) stop("Label table requires pipeline_id and plot_label.")
label_map <- setNames(labels$plot_label, labels$pipeline_id)
display_labels <- coalesce(unname(label_map[selected_samples]), selected_samples)

selected_rows <- maf_rows %>%
  filter(Tumor_Sample_Barcode %in% selected_samples) %>%
  distinct(
    Tumor_Sample_Barcode, Hugo_Symbol, Chromosome, Start_Position,
    Reference_Allele, Tumor_Seq_Allele2, Variant_Classification, .keep_all = TRUE
  )
unresolved <- selected_rows %>%
  filter(is.na(Hugo_Symbol) | trimws(Hugo_Symbol) %in% c("", "NA", "Unknown"))
write_tsv(unresolved, file.path(table_dir, "custom_driver_unresolved_gene_rows_excluded.tsv"), na = "")

plot_rows <- selected_rows %>%
  filter(!is.na(Hugo_Symbol), !trimws(Hugo_Symbol) %in% c("", "NA", "Unknown"), Hugo_Symbol %in% drivers)
present <- drivers[drivers %in% unique(plot_rows$Hugo_Symbol)]
if (nrow(plot_rows) == 0L || length(present) == 0L) {
  write_tsv(tibble(reason = "No configured driver events observed"), file.path(table_dir, "custom_driver_multihit_plot_skipped.tsv"))
  quit(save = "no", status = 0L)
}

plot_rows <- plot_rows %>%
  mutate(
    sample_order = match(Tumor_Sample_Barcode, selected_samples),
    gene_order = length(present) - match(Hugo_Symbol, present) + 1L
  ) %>%
  arrange(gene_order, sample_order, Chromosome, suppressWarnings(as.numeric(Start_Position))) %>%
  group_by(Hugo_Symbol, Tumor_Sample_Barcode) %>%
  mutate(
    events_in_cell = n(), event_slice = row_number(),
    xmin = sample_order - 0.46 + 0.92 * (event_slice - 1L) / events_in_cell,
    xmax = sample_order - 0.46 + 0.92 * event_slice / events_in_cell,
    ymin = gene_order - 0.46, ymax = gene_order + 0.46,
    is_multihit_cell = events_in_cell > 1L
  ) %>% ungroup()

background <- expand_grid(sample_order = seq_along(selected_samples), gene_order = seq_along(present)) %>%
  mutate(
    xmin = sample_order - 0.46, xmax = sample_order + 0.46,
    ymin = gene_order - 0.46, ymax = gene_order + 0.46
  )
colours <- c(
  Nonsense_Mutation = "#E41A1C", Frame_Shift_Del = "#377EB8",
  Frame_Shift_Ins = "#984EA3", Splice_Site = "#FF7F00",
  Missense_Mutation = "#33A02C", In_Frame_Del = "#FFFF33",
  In_Frame_Ins = "#B2DF8A", Nonstop_Mutation = "#A65628",
  Translation_Start_Site = "#F781BF", Other = "#6B6B6B"
)
plot_rows <- plot_rows %>% mutate(
  display_class = if_else(Variant_Classification %in% names(colours), Variant_Classification, "Other")
)
gene_labels <- tibble(gene_order = seq_along(present), label = rev(present))

plot_object <- ggplot() +
  geom_rect(data = background, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "#EEF1F3", colour = "white") +
  geom_rect(data = plot_rows, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = display_class), colour = "white") +
  scale_fill_manual(values = colours, drop = TRUE, name = "Mutation class") +
  scale_x_continuous(breaks = seq_along(selected_samples), labels = display_labels, expand = c(0, 0)) +
  scale_y_continuous(breaks = gene_labels$gene_order, labels = gene_labels$label, expand = c(0, 0)) +
  labs(
    x = NULL, y = NULL, title = "Oncoplot"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(face = "italic"), legend.position = "bottom"
  )

width <- max(8, 4.8 + 1.25 * length(selected_samples))
height <- max(6, 3.2 + 0.3 * length(present))
ggsave(file.path(figure_dir, "03_configured_driver_multihit_oncoplot.pdf"), plot_object, width = width, height = height, units = "in", bg = "white")
ggsave(file.path(figure_dir, "03_configured_driver_multihit_oncoplot.png"), plot_object, width = width, height = height, units = "in", dpi = 300, bg = "white")

write_tsv(plot_rows, file.path(table_dir, "custom_driver_multihit_event_audit.tsv"), na = "")
write_tsv(
  plot_rows %>%
    group_by(Tumor_Sample_Barcode, Hugo_Symbol) %>%
    summarise(
      event_count = n(), mutation_classes = paste(unique(display_class), collapse = ";"),
      is_multihit_cell = event_count > 1L, .groups = "drop"
    ) %>% arrange(desc(event_count), Tumor_Sample_Barcode, Hugo_Symbol),
  file.path(table_dir, "custom_driver_multihit_cell_summary.tsv")
)
write_tsv(
  tibble(
    source_maf = normalizePath(maf_path, winslash = "/", mustWork = TRUE),
    selected_samples = paste(selected_samples, collapse = ";"),
    configured_drivers = paste(drivers, collapse = ";"),
    observed_drivers = paste(present, collapse = ";"),
    plotted_events = nrow(plot_rows),
    multihit_cells = sum(plot_rows %>% count(Tumor_Sample_Barcode, Hugo_Symbol) %>% pull(n) > 1L),
    unresolved_symbol_rows_excluded = nrow(unresolved),
    display_policy = "All distinct events shown; no severity collapse"
  ),
  file.path(table_dir, "QC_custom_driver_multihit_manifest.tsv")
)
