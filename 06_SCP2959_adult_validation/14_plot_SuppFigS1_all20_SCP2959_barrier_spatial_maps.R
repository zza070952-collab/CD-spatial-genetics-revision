suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

outdir <- "06_results/SCP2959_CD_SuppFigS1"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

spot_file <- "06_results/SCP2959_CD_barrier_module_all_samples/SCP2959_CD_barrier_module_spot_scores_all20.tsv"
sample_file <- "03_input_h5ad/SCP2959_all/SCP2959_sample_summary.tsv"

spot_dt <- fread(spot_file, na.strings = c("", "NA", "nan"))
sample_dt <- fread(sample_file, na.strings = c("", "NA", "nan"))

# 合并样本信息，避免 dx/inflamed 重名
if ("dx" %in% names(spot_dt)) spot_dt[, dx := NULL]
if ("inflamed" %in% names(spot_dt)) spot_dt[, inflamed := NULL]
if ("n_spots" %in% names(spot_dt)) spot_dt[, n_spots := NULL]

spot_dt <- merge(
  spot_dt,
  sample_dt[, .(sample, dx, inflamed, n_spots)],
  by = "sample",
  all.x = TRUE
)

spot_dt[, dx := factor(dx, levels = c("Adjacent", "Fibrotic"))]
spot_dt[, sample_order := paste0(dx, "_", sample)]
sample_levels <- sample_dt[order(factor(dx, levels = c("Adjacent", "Fibrotic")), -n_spots), sample]
spot_dt[, sample := factor(sample, levels = sample_levels)]

spot_dt[, sample_label := paste0(
  as.character(sample), "\n",
  dx,
  ifelse(inflamed == "Y", " / inflamed", "")
)]

cap <- quantile(spot_dt$Epithelial_barrier_extended_score, 0.99, na.rm = TRUE)
spot_dt[, score_clip := pmin(Epithelial_barrier_extended_score, cap)]

p_all <- ggplot(spot_dt, aes(x = x, y = y, color = score_clip)) +
  geom_point(size = 0.12, alpha = 0.95) +
  scale_color_gradientn(
    colors = c("#132B43", "#56B1F7", "#FEE08B", "#D73027"),
    name = "Epithelial-barrier\nmodule score"
  ) +
  coord_fixed() +
  scale_y_reverse() +
  facet_wrap(~sample_label, ncol = 5) +
  theme_void(base_size = 8) +
  theme(
    strip.text = element_text(face = "bold", size = 6.3),
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
    plot.margin = margin(5, 5, 5, 5)
  ) +
  labs(
    title = "Supplementary Figure S1. Spatial distribution of epithelial-barrier module scores across all SCP2959 adult CD sections"
  )

ggsave(
  file.path(outdir, "Supplementary_Figure_S1_all20_SCP2959_epithelial_barrier_module.pdf"),
  p_all, width = 15.5, height = 12.0
)

ggsave(
  file.path(outdir, "Supplementary_Figure_S1_all20_SCP2959_epithelial_barrier_module.png"),
  p_all, width = 15.5, height = 12.0, dpi = 300
)

# 同时输出每个 section 的单张 PNG，作为备份，不建议投稿时单独提交
single_dir <- file.path(outdir, "individual_section_png")
dir.create(single_dir, recursive = TRUE, showWarnings = FALSE)

for (s in levels(spot_dt$sample)) {
  d <- spot_dt[sample == s]
  lab <- unique(d$sample_label)[1]
  p <- ggplot(d, aes(x = x, y = y, color = score_clip)) +
    geom_point(size = 0.25, alpha = 0.95) +
    scale_color_gradientn(
      colors = c("#132B43", "#56B1F7", "#FEE08B", "#D73027"),
      limits = c(0, cap),
      name = "Barrier\nmodule"
    ) +
    coord_fixed() +
    scale_y_reverse() +
    theme_void(base_size = 8) +
    theme(
      plot.title = element_text(face = "bold", size = 9, hjust = 0.5),
      legend.position = "right"
    ) +
    labs(title = lab)
  ggsave(file.path(single_dir, paste0("SCP2959_", s, "_epithelial_barrier_module.png")),
         p, width = 4.0, height = 3.8, dpi = 300)
}

# 可选：打包单张 PNG，只作备份
oldwd <- getwd()
setwd(single_dir)
zipfile <- file.path("..", "Supplementary_Figure_S1_individual_section_png.zip")
if (file.exists(zipfile)) file.remove(zipfile)
zip(zipfile, files = list.files(pattern = "\\.png$"))
setwd(oldwd)

fwrite(
  spot_dt[, .(sample, dx, inflamed, region, cluster, x, y, Epithelial_barrier_extended_score, score_clip)],
  file.path(outdir, "Supplementary_Figure_S1_source_spot_scores.tsv"),
  sep = "\t"
)

cat("Done. Supplementary Figure S1 outputs written to:", outdir, "\n")
