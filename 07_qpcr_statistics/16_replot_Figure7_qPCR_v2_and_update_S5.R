suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

outdir <- "06_results/qPCR_Figure7"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

tidy_file <- file.path(outdir, "Figure7_qPCR_tidy_relative_expression.tsv")
stat_file <- file.path(outdir, "Figure7_qPCR_statistics_rawP_BHq.tsv")

tidy <- fread(tidy_file)
stats <- fread(stat_file)

gene_order <- c("KRT15", "DSP", "S100A14", "OCLN", "TJP1", "PYCARD")
tidy[, gene := factor(as.character(gene), levels = gene_order)]
tidy[, group := factor(as.character(group), levels = c("Control", "LPS"))]
stats[, gene := factor(as.character(gene), levels = gene_order)]

# 更准确的 evidence label
stats[, evidence_label := fifelse(
  BH_q < 0.05, "BH-FDR q<0.05",
  fifelse(raw_P < 0.05, "Nominal raw P<0.05", "Trend/non-significant")
)]
stats[, direction_label := fifelse(mean_LPS > mean_control, "Increased after LPS", "Decreased after LPS")]

# annotation 放到各 facet 内部上方，但不顶住 strip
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
ann[y_range == 0 | is.na(y_range), y_range := ymax_data]
ann[, y := ymax_data + 0.12 * y_range]
ann[, label := paste0("P=", signif(raw_P, 3), "\nq=", signif(BH_q, 3))]

mean_sd <- function(x) {
  m <- mean(x, na.rm = TRUE)
  s <- sd(x, na.rm = TRUE)
  data.frame(y = m, ymin = m - s, ymax = m + s)
}

group_cols <- c("Control" = "#4DBBD5", "LPS" = "#E64B35")

p <- ggplot(tidy, aes(x = group, y = relative_expression, fill = group)) +
  geom_boxplot(width = 0.42, outlier.shape = NA, alpha = 0.18, linewidth = 0.35) +
  stat_summary(fun.data = mean_sd, geom = "errorbar", width = 0.16, linewidth = 0.45, color = "black") +
  stat_summary(fun = mean, geom = "crossbar", width = 0.42, linewidth = 0.35, color = "black") +
  geom_point(
    aes(color = group),
    position = position_jitter(width = 0.055, height = 0),
    size = 2.7,
    alpha = 0.95
  ) +
  geom_label(
    data = ann,
    aes(x = 1.5, y = y, label = label),
    inherit.aes = FALSE,
    size = 3.1,
    label.size = 0,
    fill = "white",
    alpha = 0.88
  ) +
  facet_wrap(~gene, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = group_cols, guide = "none") +
  scale_color_manual(values = group_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.28))) +
  labs(
    x = NULL,
    y = "Relative mRNA expression (2^-ΔΔCt)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey92", linewidth = 0.3),
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 25, hjust = 1),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(file.path(outdir, "Figure7_qPCR_individual_points_rawP_BHq_v2.pdf"),
       p, width = 8.8, height = 5.8)

ggsave(file.path(outdir, "Figure7_qPCR_individual_points_rawP_BHq_v2.png"),
       p, width = 8.8, height = 5.8, dpi = 300)

# 更新统计表
fwrite(stats, file.path(outdir, "Figure7_qPCR_statistics_rawP_BHq_v2.tsv"), sep = "\t")

# 生成 Supplementary Table S5 更新版 xlsx
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()

  openxlsx::addWorksheet(wb, "S5A_relative_expression")
  openxlsx::writeData(wb, "S5A_relative_expression", tidy)

  openxlsx::addWorksheet(wb, "S5B_statistics")
  openxlsx::writeData(wb, "S5B_statistics", stats)

  note <- data.table(
    item = c(
      "Cell model",
      "Treatment",
      "Normalization",
      "Statistical test",
      "Multiple testing",
      "Interpretation",
      "Important note"
    ),
    description = c(
      "NCM460 intestinal epithelial cells",
      "LPS 1 μg/mL for 24 h",
      "Relative mRNA expression normalized to GAPDH using the 2^-ΔΔCt method.",
      "Welch t-test comparing LPS-treated cells with control cells for each gene.",
      "Benjamini-Hochberg correction was applied across the six tested genes.",
      "Results are interpreted as supportive transcript-level evidence rather than protein-level or functional validation of epithelial barrier integrity.",
      "PYCARD showed an upward trend but did not reach raw P<0.05 or BH-FDR q<0.05 in this dataset."
    )
  )

  openxlsx::addWorksheet(wb, "S5C_note")
  openxlsx::writeData(wb, "S5C_note", note)

  out_xlsx <- file.path(outdir, "Supplementary_Table_S5_RTqPCR_raw_data_and_statistics_UPDATED.xlsx")
  openxlsx::saveWorkbook(wb, out_xlsx, overwrite = TRUE)
  cat("Wrote updated Supplementary Table S5:", out_xlsx, "\n")
} else {
  cat("openxlsx not installed. XLSX not written; TSV files were written instead.\n")
}

cat("Done. Figure 7 v2 and updated S5 files written to:", outdir, "\n")
print(stats)
