#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: render_basic_maf_summary_v5.R INPUT_MAF OUTPUT_PDF LABEL_TSV")
}

maf_path <- args[[1]]
pdf_path <- args[[2]]
label_path <- args[[3]]

maf_data <- read_tsv(maf_path, show_col_types = FALSE, progress = FALSE) %>%
  filter(!is.na(Hugo_Symbol), !Hugo_Symbol %in% c("", "NA", "Unknown")) %>%
  distinct(
    Tumor_Sample_Barcode, Hugo_Symbol, Chromosome, Start_Position,
    Reference_Allele, Tumor_Seq_Allele2, Variant_Classification, .keep_all = TRUE
  )
labels <- read_tsv(label_path, col_types = cols(.default = col_character()), show_col_types = FALSE)
label_map <- setNames(labels$plot_label, labels$pipeline_id)
maf_data <- maf_data %>% mutate(
  Tumor_Sample_Barcode = coalesce(unname(label_map[Tumor_Sample_Barcode]), Tumor_Sample_Barcode)
)

classification_colours <- c(
  Nonsense_Mutation = "#E41A1C", Frame_Shift_Del = "#377EB8",
  Frame_Shift_Ins = "#984EA3", Splice_Site = "#FF7F00",
  Missense_Mutation = "#33A02C", In_Frame_Del = "#FFFF33",
  In_Frame_Ins = "#B2DF8A", Nonstop_Mutation = "#A65628",
  Translation_Start_Site = "#F781BF", Other = "#6B6B6B"
)
maf_data <- maf_data %>% mutate(
  display_class = if_else(
    Variant_Classification %in% names(classification_colours),
    Variant_Classification, "Other"
  )
)

classification <- sort(table(maf_data$display_class), decreasing = FALSE)
variant_type <- sort(table(maf_data$Variant_Type), decreasing = FALSE)
per_sample_order <- names(sort(table(maf_data$Tumor_Sample_Barcode), decreasing = FALSE))
top_gene_order <- names(head(sort(table(maf_data$Hugo_Symbol), decreasing = TRUE), 10L))
top_gene_order <- rev(top_gene_order)

stacked_counts <- function(row_values, row_levels) {
  tab <- table(
    factor(maf_data$display_class, levels = names(classification_colours)),
    factor(row_values, levels = row_levels)
  )
  tab[rowSums(tab) > 0L, , drop = FALSE]
}

draw_bar <- function(values, title, xlab = "Variant rows", colour) {
  graphics::barplot(
    values, horiz = TRUE, las = 1, col = colour, border = NA,
    main = title, xlab = xlab, cex.names = 0.78
  )
  graphics::abline(v = graphics::axTicks(1), col = "#D9D9D9", lty = 1, lwd = 0.7)
}

draw_stacked <- function(values, title, show_legend = FALSE) {
  graphics::barplot(
    values, horiz = TRUE, las = 1,
    col = unname(classification_colours[rownames(values)]), border = NA,
    main = title, xlab = "Variant rows", cex.names = 0.78
  )
  graphics::abline(v = graphics::axTicks(1), col = "#D9D9D9", lty = 1, lwd = 0.7)
  if (show_legend) {
    legend_classes <- names(classification_colours)[names(classification_colours) %in% names(classification)]
    graphics::legend(
      "bottom", inset = c(0, -0.43), xpd = NA, bty = "n", ncol = 4,
      legend = legend_classes, fill = unname(classification_colours[legend_classes]),
      border = NA, cex = 0.65
    )
  }
}

dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
pdf(pdf_path, width = 13, height = 9, onefile = TRUE)
graphics::par(mfrow = c(2, 2), mar = c(4.5, 9, 3, 1.5), oma = c(3.8, 1, 2, 1))
draw_bar(
  classification, "Variant classification",
  colour = unname(classification_colours[names(classification)])
)
draw_bar(variant_type, "Variant type", colour = "#8DD3C7")
draw_stacked(
  stacked_counts(maf_data$Tumor_Sample_Barcode, per_sample_order),
  "Resolved variants per sample"
)
draw_stacked(
  stacked_counts(maf_data$Hugo_Symbol, top_gene_order),
  "Top 10 mutated genes", show_legend = TRUE
)
graphics::mtext("MAF summary", outer = TRUE, cex = 1.15, font = 2)
dev.off()
