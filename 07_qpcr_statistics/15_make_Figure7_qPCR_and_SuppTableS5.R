suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
  library(ggplot2)
})

outdir <- "06_results/qPCR_Figure7"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 修改这里，指向你的 Supplementary Table S5
qpcr_file <- file.path(outdir, "Supplementary Table S5. RT-qPCR raw.xls")

if (!file.exists(qpcr_file)) {
  candidates <- list.files(".", pattern = "Supplementary.*Table.*S5.*qPCR.*\\.xls$|RT.*qPCR.*raw.*\\.xls$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(candidates) > 0) {
    qpcr_file <- candidates[1]
  } else {
    stop("Cannot find Supplementary Table S5 RT-qPCR raw .xls file. Please put it in 06_results/qPCR_Figure7/ or update qpcr_file.")
  }
}

cat("Using qPCR file:", qpcr_file, "\n")

sheets <- excel_sheets(qpcr_file)
cat("Sheets:\n")
print(sheets)

# 读取所有 sheet，并选择最可能含数据的 sheet
all_sheets <- lapply(sheets, function(sh) {
  x <- as.data.table(read_excel(qpcr_file, sheet = sh))
  x[, sheet_name := sh]
  x
})
names(all_sheets) <- sheets

clean_name <- function(x) {
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

standardize_group <- function(x) {
  y <- tolower(as.character(x))
  fifelse(grepl("lps|stim|treated|model|炎|处理", y), "LPS",
          fifelse(grepl("control|ctrl|con|nc|untreated|blank|正常|对照", y), "Control", as.character(x)))
}

gene_order <- c("KRT15", "DSP", "S100A14", "OCLN", "TJP1", "PYCARD")

detect_table <- function(dt) {
  original_names <- names(dt)
  new_names <- clean_name(original_names)
  setnames(dt, original_names, new_names)

  # 去掉全空列
  empty_cols <- names(dt)[sapply(dt, function(z) all(is.na(z)))]
  if (length(empty_cols) > 0) dt[, (empty_cols) := NULL]

  nms <- names(dt)

  gene_col <- grep("^(gene|genes|target|target_gene|symbol|gene_symbol)$", nms, value = TRUE)
  group_col <- grep("^(group|condition|treatment|treat|status|sample_group)$", nms, value = TRUE)
  rep_col <- grep("rep|replicate|bio|sample_id|sample|well", nms, value = TRUE)
  rel_col <- grep("relative|rel_expr|fold|fold_change|2ddct|2_delta_delta_ct|expression|rq", nms, value = TRUE)
  dct_col <- grep("delta_ct|dct|ct_target_minus_ref|ct_target_gapdh", nms, value = TRUE)
  target_ct_col <- grep("ct_target|target_ct|ct_gene|gene_ct|ct_value|ct$", nms, value = TRUE)
  ref_ct_col <- grep("ct_gapdh|gapdh_ct|ref_ct|reference_ct|housekeeping_ct", nms, value = TRUE)

  # Case 1: tidy relative expression
  if (length(gene_col) >= 1 && length(group_col) >= 1 && length(rel_col) >= 1) {
    gc <- gene_col[1]; grc <- group_col[1]; rc <- rel_col[1]
    repc <- if (length(rep_col) >= 1) rep_col[1] else NULL
    out <- dt[, .(
      gene = as.character(get(gc)),
      group = standardize_group(get(grc)),
      replicate = if (!is.null(repc)) as.character(get(repc)) else as.character(seq_len(.N)),
      relative_expression = as.numeric(get(rc))
    )]
    return(out[!is.na(gene) & !is.na(relative_expression)])
  }

  # Case 2: tidy Ct_target and Ct_GAPDH
  if (length(gene_col) >= 1 && length(group_col) >= 1 && length(target_ct_col) >= 1 && length(ref_ct_col) >= 1) {
    gc <- gene_col[1]; grc <- group_col[1]; tc <- target_ct_col[1]; rc <- ref_ct_col[1]
    repc <- if (length(rep_col) >= 1) rep_col[1] else NULL
    out <- dt[, .(
      gene = as.character(get(gc)),
      group = standardize_group(get(grc)),
      replicate = if (!is.null(repc)) as.character(get(repc)) else as.character(seq_len(.N)),
      Ct_target = as.numeric(get(tc)),
      Ct_GAPDH = as.numeric(get(rc))
    )]
    out <- out[!is.na(gene) & !is.na(Ct_target) & !is.na(Ct_GAPDH)]
    out[, DeltaCt := Ct_target - Ct_GAPDH]
    control_mean <- out[group == "Control", .(Control_mean_DeltaCt = mean(DeltaCt, na.rm = TRUE)), by = gene]
    out <- merge(out, control_mean, by = "gene", all.x = TRUE)
    out[, DeltaDeltaCt := DeltaCt - Control_mean_DeltaCt]
    out[, relative_expression := 2^(-DeltaDeltaCt)]
    return(out[!is.na(relative_expression)])
  }

  # Case 3: wide relative expression table，第一列是 gene，列名包含 Control/LPS
  if (length(gene_col) >= 1) {
    gc <- gene_col[1]
    value_cols <- setdiff(names(dt), c(gc, "sheet_name"))
    value_cols <- value_cols[sapply(dt[, ..value_cols], function(z) suppressWarnings(any(!is.na(as.numeric(z)))))]
    if (length(value_cols) >= 2) {
      long <- melt(dt, id.vars = gc, measure.vars = value_cols,
                   variable.name = "variable", value.name = "relative_expression")
      setnames(long, gc, "gene")
      long[, relative_expression := as.numeric(relative_expression)]
      long[, group := standardize_group(variable)]
      long <- long[group %in% c("Control", "LPS") & !is.na(relative_expression)]
      long[, replicate := gsub("control|ctrl|con|nc|lps|stim|treated|model|_|\\.|-", "", tolower(variable))]
      long[replicate == "", replicate := as.character(seq_len(.N)), by = .(gene, group)]
      return(long[, .(gene, group, replicate, relative_expression)])
    }
  }

  return(NULL)
}

tidy <- NULL
used_sheet <- NA_character_
for (sh in sheets) {
  tmp <- copy(all_sheets[[sh]])
  out <- tryCatch(detect_table(tmp), error = function(e) NULL)
  if (!is.null(out) && nrow(out) > 0) {
    tidy <- out
    used_sheet <- sh
    break
  }
}

if (is.null(tidy)) {
  diag <- rbindlist(lapply(names(all_sheets), function(sh) {
    data.table(sheet = sh, columns = paste(names(all_sheets[[sh]]), collapse = " | "), n_rows = nrow(all_sheets[[sh]]))
  }))
  fwrite(diag, file.path(outdir, "qPCR_input_sheet_column_diagnostic.tsv"), sep = "\t")
  stop("Could not automatically parse qPCR table. See qPCR_input_sheet_column_diagnostic.tsv and send it back.")
}

cat("Parsed qPCR data from sheet:", used_sheet, "\n")

tidy[, gene := toupper(trimws(gene))]
tidy <- tidy[gene %in% gene_order]
tidy[, gene := factor(gene, levels = gene_order)]
tidy[, group := factor(group, levels = c("Control", "LPS"))]
tidy <- tidy[!is.na(gene) & group %in% c("Control", "LPS") & !is.na(relative_expression)]

fwrite(tidy, file.path(outdir, "Figure7_qPCR_tidy_relative_expression.tsv"), sep = "\t")

# 统计：每个基因 LPS vs Control，Welch t-test
stats <- tidy[, {
  x <- relative_expression[group == "Control"]
  y <- relative_expression[group == "LPS"]
  tt <- tryCatch(t.test(y, x), error = function(e) NULL)
  data.table(
    n_control = length(x),
    n_LPS = length(y),
    mean_control = mean(x, na.rm = TRUE),
    sd_control = sd(x, na.rm = TRUE),
    mean_LPS = mean(y, na.rm = TRUE),
    sd_LPS = sd(y, na.rm = TRUE),
    log2FC_LPS_vs_control = log2(mean(y, na.rm = TRUE) / mean(x, na.rm = TRUE)),
    raw_P = if (!is.null(tt)) tt$p.value else NA_real_,
    test = "Welch t-test"
  )
}, by = gene]

stats[, BH_q := p.adjust(raw_P, method = "BH")]
stats[, evidence := fifelse(BH_q < 0.05, "FDR-significant",
                            fifelse(raw_P < 0.05, "Nominal raw P<0.05", "Not significant"))]
stats[, direction := fifelse(mean_LPS > mean_control, "Increased after LPS", "Decreased after LPS")]

fwrite(stats, file.path(outdir, "Figure7_qPCR_statistics_rawP_BHq.tsv"), sep = "\t")

# 注释位置
ann <- tidy[, .(ymax = max(relative_expression, na.rm = TRUE)), by = gene]
ann <- merge(ann, stats[, .(gene, raw_P, BH_q, evidence)], by = "gene", all.x = TRUE)
ann[, label := paste0("P=", signif(raw_P, 3), "\nq=", signif(BH_q, 3))]
ann[, y := ymax * 1.22]
ann[y == 0 | is.na(y), y := 1]

mean_sd <- function(x) {
  m <- mean(x, na.rm = TRUE)
  s <- sd(x, na.rm = TRUE)
  data.frame(y = m, ymin = m - s, ymax = m + s)
}

group_cols <- c("Control" = "#4DBBD5", "LPS" = "#E64B35")

p <- ggplot(tidy, aes(x = group, y = relative_expression, fill = group)) +
  geom_boxplot(width = 0.42, outlier.shape = NA, alpha = 0.20, linewidth = 0.35) +
  stat_summary(fun.data = mean_sd, geom = "errorbar", width = 0.16, linewidth = 0.45, color = "black") +
  stat_summary(fun = mean, geom = "crossbar", width = 0.42, linewidth = 0.35, color = "black") +
  geom_point(aes(color = group), position = position_jitter(width = 0.06, height = 0),
             size = 2.4, alpha = 0.95) +
  geom_text(data = ann, aes(x = 1.5, y = y, label = label), inherit.aes = FALSE, size = 3.0) +
  facet_wrap(~gene, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = group_cols, guide = "none") +
  scale_color_manual(values = group_cols, guide = "none") +
  labs(
    title = "Figure 7. LPS stimulation is associated with transcript-level changes in CD-prioritized epithelial genes",
    x = NULL,
    y = "Relative mRNA expression (2^-ΔΔCt)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
    strip.background = element_rect(fill = "grey92", linewidth = 0.3),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 25, hjust = 1)
  )

ggsave(file.path(outdir, "Figure7_qPCR_individual_points_rawP_BHq.pdf"), p, width = 8.8, height = 5.6)
ggsave(file.path(outdir, "Figure7_qPCR_individual_points_rawP_BHq.png"), p, width = 8.8, height = 5.6, dpi = 300)

# Supplementary Table S5 xlsx
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()

  openxlsx::addWorksheet(wb, "S5A_tidy_expression")
  openxlsx::writeData(wb, "S5A_tidy_expression", tidy)

  openxlsx::addWorksheet(wb, "S5B_statistics")
  openxlsx::writeData(wb, "S5B_statistics", stats)

  if ("Ct_target" %in% names(tidy) || "DeltaCt" %in% names(tidy)) {
    openxlsx::addWorksheet(wb, "S5C_Ct_calculation")
    openxlsx::writeData(wb, "S5C_Ct_calculation", tidy)
  }

  openxlsx::addWorksheet(wb, "S5_note")
  note <- data.table(
    item = c("Cell model", "Treatment", "Normalization", "Statistical test", "Multiple testing", "Interpretation"),
    description = c(
      "NCM460 intestinal epithelial cells",
      "LPS 1 μg/mL for 24 h",
      "Relative mRNA expression normalized to GAPDH using 2^-ΔΔCt when Ct values were available; otherwise parsed relative expression values were used.",
      "Welch t-test comparing LPS versus Control for each gene.",
      "Benjamini-Hochberg correction across the six tested genes.",
      "Results are interpreted as supportive transcript-level evidence, not protein-level or functional validation of barrier integrity."
    )
  )
  openxlsx::writeData(wb, "S5_note", note)

  out_xlsx <- file.path(outdir, "Supplementary_Table_S5_RTqPCR_raw_and_statistics.xlsx")
  openxlsx::saveWorkbook(wb, out_xlsx, overwrite = TRUE)
  cat("Wrote:", out_xlsx, "\n")
} else {
  cat("Package openxlsx not installed; wrote TSV files instead.\n")
}

cat("Done. Figure 7 and qPCR statistics written to:", outdir, "\n")
print(stats)
