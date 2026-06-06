suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(readxl)
})

outdir <- "06_results/qPCR_Figure7"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

tidy_file <- file.path(outdir, "Figure7_qPCR_tidy_relative_expression.tsv")
stat_file <- file.path(outdir, "Figure7_qPCR_statistics_rawP_BHq.tsv")

tidy <- fread(tidy_file)
stats <- fread(stat_file)

gene_order <- c("KRT15", "DSP", "S100A14", "OCLN", "TJP1", "PYCARD")

tidy[, gene := toupper(as.character(gene))]
tidy <- tidy[gene %in% gene_order]
tidy[, gene := factor(gene, levels = gene_order)]
tidy[, group := factor(as.character(group), levels = c("Control", "LPS"))]

stats[, gene := toupper(as.character(gene))]
stats <- stats[gene %in% gene_order]
stats[, gene := factor(gene, levels = gene_order)]

# Evidence labels
stats[, evidence_label := fifelse(
  BH_q < 0.05, "BH-FDR q<0.05",
  fifelse(raw_P < 0.05, "Nominal raw P<0.05", "Trend/non-significant")
)]

stats[, direction_label := fifelse(
  mean_LPS > mean_control,
  "Increased after LPS",
  "Decreased after LPS"
)]

# Summary for bars
sum_dt <- tidy[, .(
  n = .N,
  mean = mean(relative_expression, na.rm = TRUE),
  sd = sd(relative_expression, na.rm = TRUE)
), by = .(gene, group)]

# Annotation positions
ann <- tidy[, .(
  ymax_data = max(relative_expression, na.rm = TRUE),
  ymin_data = min(relative_expression, na.rm = TRUE)
), by = gene]

ann <- merge(
  ann,
  stats[, .(gene, raw_P, BH_q, evidence_label)],
  by = "gene",
  all.x = TRUE
)

ann[, y_range := ymax_data - ymin_data]
ann[y_range <= 0 | is.na(y_range), y_range := ymax_data]
ann[, y_bracket := ymax_data + 0.16 * y_range]
ann[, y_text := ymax_data + 0.27 * y_range]
ann[, label := paste0("P=", signif(raw_P, 3), "\nq=", signif(BH_q, 3))]

# For PYCARD or non-significant genes, label remains exact P/q, no star
ann[, sig_label := fifelse(BH_q < 0.05, "*", "ns/trend")]

group_cols <- c("Control" = "#4DBBD5", "LPS" = "#E64B35")

p <- ggplot() +
  geom_col(
    data = sum_dt,
    aes(x = group, y = mean, fill = group),
    width = 0.55,
    alpha = 0.55,
    color = "black",
    linewidth = 0.35
  ) +
  geom_errorbar(
    data = sum_dt,
    aes(x = group, ymin = pmax(mean - sd, 0), ymax = mean + sd),
    width = 0.16,
    linewidth = 0.45,
    color = "black"
  ) +
  geom_point(
    data = tidy,
    aes(x = group, y = relative_expression, color = group),
    position = position_jitter(width = 0.055, height = 0),
    size = 2.8,
    alpha = 0.95
  ) +
  geom_segment(
    data = ann,
    aes(x = 1, xend = 2, y = y_bracket, yend = y_bracket),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  geom_segment(
    data = ann,
    aes(x = 1, xend = 1, y = y_bracket * 0.985, yend = y_bracket),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  geom_segment(
    data = ann,
    aes(x = 2, xend = 2, y = y_bracket * 0.985, yend = y_bracket),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  geom_text(
    data = ann,
    aes(x = 1.5, y = y_text, label = label),
    inherit.aes = FALSE,
    size = 3.0,
    lineheight = 0.92
  ) +
  facet_wrap(~gene, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = group_cols, guide = "none") +
  scale_color_manual(values = group_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.32))) +
  labs(
    x = NULL,
    y = "Relative mRNA expression (2^-ΔΔCt)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey92", linewidth = 0.3),
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 25, hjust = 1),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(
  file.path(outdir, "Figure7_qPCR_bar_dot_meanSD_exactP_BHq_v3.pdf"),
  p, width = 8.8, height = 5.8
)

ggsave(
  file.path(outdir, "Figure7_qPCR_bar_dot_meanSD_exactP_BHq_v3.png"),
  p, width = 8.8, height = 5.8, dpi = 300
)

# Updated stats
fwrite(stats, file.path(outdir, "Figure7_qPCR_statistics_rawP_BHq_v3.tsv"), sep = "\t")
fwrite(sum_dt, file.path(outdir, "Figure7_qPCR_mean_SD_source_v3.tsv"), sep = "\t")

# Build updated Supplementary Table S5: preserve original raw sheets + add statistics
raw_candidates <- list.files(
  "/home/asset/IBD/adult_gsmap_official_run",
  pattern = "Supplementary.*Table.*S5.*RT.*qPCR.*raw.*\\.xls$|Supplementary.*Table.*S5.*qPCR.*\\.xls$|RT.*qPCR.*raw.*\\.xls$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(raw_candidates) == 0) {
  raw_candidates <- list.files(
    "/home/asset/IBD",
    pattern = "Supplementary.*Table.*S5.*RT.*qPCR.*raw.*\\.xls$|Supplementary.*Table.*S5.*qPCR.*\\.xls$|RT.*qPCR.*raw.*\\.xls$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
}

if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()

  # Add original raw sheets if available
  if (length(raw_candidates) > 0) {
    raw_file <- raw_candidates[1]
    raw_sheets <- excel_sheets(raw_file)

    for (sh in raw_sheets) {
      raw_dt <- as.data.table(read_excel(raw_file, sheet = sh))
      sheet_name <- substr(paste0("Raw_", gsub("[^A-Za-z0-9]", "_", sh)), 1, 31)
      openxlsx::addWorksheet(wb, sheet_name)
      openxlsx::writeData(wb, sheet_name, raw_dt)
    }
  }

  openxlsx::addWorksheet(wb, "S5A_tidy_relative_expr")
  openxlsx::writeData(wb, "S5A_tidy_relative_expr", tidy)

  openxlsx::addWorksheet(wb, "S5B_mean_SD")
  openxlsx::writeData(wb, "S5B_mean_SD", sum_dt)

  openxlsx::addWorksheet(wb, "S5C_statistics")
  openxlsx::writeData(wb, "S5C_statistics", stats)

  note <- data.table(
    item = c(
      "Cell model",
      "Treatment",
      "Genes tested",
      "Normalization",
      "Statistical test",
      "Multiple testing",
      "Evidence labels",
      "Interpretation"
    ),
    description = c(
      "NCM460 intestinal epithelial cells",
      "LPS 1 μg/mL for 24 h",
      paste(gene_order, collapse = ", "),
      "Relative mRNA expression normalized to GAPDH using the 2^-ΔΔCt method.",
      "Welch t-test comparing LPS-treated cells with control cells for each gene.",
      "Benjamini-Hochberg correction was applied across the six tested genes.",
      "BH-FDR q<0.05, Nominal raw P<0.05, or Trend/non-significant.",
      "Results are interpreted as supportive transcript-level evidence rather than protein-level or functional validation of epithelial barrier integrity."
    )
  )

  openxlsx::addWorksheet(wb, "S5D_note")
  openxlsx::writeData(wb, "S5D_note", note)

  out_xlsx <- file.path(outdir, "Supplementary_Table_S5_RTqPCR_raw_data_and_statistics_UPDATED_v3.xlsx")
  openxlsx::saveWorkbook(wb, out_xlsx, overwrite = TRUE)
  cat("Wrote updated Supplementary Table S5:", out_xlsx, "\n")
} else {
  cat("openxlsx not installed. Wrote TSV files only.\n")
}

cat("Done. Figure 7 v3 and updated S5 files written to:", outdir, "\n")
print(stats)
