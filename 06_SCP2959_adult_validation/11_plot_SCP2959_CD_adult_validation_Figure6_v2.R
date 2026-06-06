suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

outdir <- "06_results/SCP2959_CD_Figure6_v2"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

module_dir <- "06_results/SCP2959_CD_barrier_module_all_samples"
sample_file <- "03_input_h5ad/SCP2959_all/SCP2959_sample_summary.tsv"
cluster_acat_file <- "06_results/SCP2959_CD_all_cluster/SCP2959_CD_all_cluster_cauchy_acat_summary.tsv"
region_acat_file <- "06_results/SCP2959_CD_all_region/SCP2959_CD_all_region_cauchy_acat_summary.tsv"
enrich_file <- "/home/asset/IBD/adult_spatial_audit/04_adult_spatial_pilot/SCP2959_CD_fibrosis/final_gwas_enrichment/SCP2959_gwas_enrichment_long_table.tsv"

sample_dt <- fread(sample_file)
spot_dt <- fread(file.path(module_dir, "SCP2959_CD_barrier_module_spot_scores_all20.tsv"), na.strings = c("", "NA", "nan"))
region_dt <- fread(file.path(module_dir, "SCP2959_module_summary_by_region_all20.tsv"), na.strings = c("", "NA", "nan"))
cluster_dt <- fread(file.path(module_dir, "SCP2959_module_summary_by_cluster_all20.tsv"), na.strings = c("", "NA", "nan"))
gene_region_dt <- fread(file.path(module_dir, "SCP2959_candidate_gene_expr_summary_by_region_all20.tsv"), na.strings = c("", "NA", "nan"))
enrich_dt <- fread(enrich_file)
cluster_acat <- fread(cluster_acat_file)
region_acat <- fread(region_acat_file)

theme_pub <- function(base_size = 9) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(linewidth = 0.35),
      strip.background = element_rect(fill = "grey95", linewidth = 0.3),
      strip.text = element_text(face = "bold"),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 1)
    )
}

dx_cols <- c("Adjacent" = "#2B8CBE", "Fibrotic" = "#E34A33")
region_cols <- c("Epithelial" = "#D95F02", "LP" = "#7570B3", "Immune" = "#1B9E77", "Muscle" = "#666666")

# ---------- A. sample composition ----------
sample_dt[, dx := factor(dx, levels = c("Adjacent", "Fibrotic"))]
sample_dt[, sample := factor(sample, levels = sample[order(dx, -n_spots)])]
sample_dt[, inflamed_label := ifelse(inflamed == "Y", "Inflamed", "Non-inflamed")]

pA <- ggplot(sample_dt, aes(x = sample, y = n_spots, fill = dx)) +
  geom_col(width = 0.78) +
  geom_point(aes(y = n_spots + 180, shape = inflamed_label), size = 1.8, color = "black") +
  scale_fill_manual(values = dx_cols, name = "Tissue status") +
  scale_shape_manual(values = c("Inflamed" = 17, "Non-inflamed" = 16), name = "Inflammation") +
  labs(title = "A  SCP2959 adult CD sections", x = NULL, y = "Spatial spots") +
  theme_pub(8) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 6.5),
        legend.position = "right")

# ---------- B. representative spatial maps ----------
rep_samples <- c("V10S15-055_A", "V10A14-143_D", "V10S15-054_A", "V11Y24-011_D")
rep_samples <- intersect(rep_samples, unique(spot_dt$sample))
map_dt <- spot_dt[sample %in% rep_samples]

# 【核心修复】：清理重名列，防止合并后产生 dx.x 和 dx.y
if ("dx" %in% names(map_dt)) map_dt[, dx := NULL]
if ("inflamed" %in% names(map_dt)) map_dt[, inflamed := NULL]
if ("n_spots" %in% names(map_dt)) map_dt[, n_spots := NULL]

map_dt <- merge(map_dt, sample_dt[, .(sample, dx, inflamed, n_spots)], by = "sample", all.x = TRUE)
map_dt[, sample_label := paste0(sample, "\n", dx, ", inflamed=", inflamed)]
cap <- quantile(map_dt$Epithelial_barrier_extended_score, 0.99, na.rm = TRUE)
map_dt[, score_clip := pmin(Epithelial_barrier_extended_score, cap)]

pB <- ggplot(map_dt, aes(x = x, y = y, color = score_clip)) +
  geom_point(size = 0.18, alpha = 0.95) +
  scale_color_gradientn(
    colors = c("#132B43", "#56B1F7", "#FEE08B", "#D73027"),
    name = "Barrier\nmodule"
  ) +
  coord_fixed() +
  scale_y_reverse() +
  facet_wrap(~sample_label, nrow = 1) +
  labs(title = "B  Spatial localization of epithelial-barrier module", x = NULL, y = NULL) +
  theme_void(base_size = 8) +
  theme(
    plot.title = element_text(face = "bold", size = 10),
    strip.text = element_text(face = "bold", size = 7),
    legend.position = "right"
  )

# ---------- C. violin distribution by region ----------
region_keep <- c("Epithelial", "LP", "Immune", "Muscle")
feature_keep <- c("CD_structural_barrier_core_score",
                  "Epithelial_barrier_extended_score",
                  "Inflammatory_sensing_core_score")
feature_lab <- c(
  CD_structural_barrier_core_score = "Structural/barrier core",
  Epithelial_barrier_extended_score = "Epithelial barrier extended",
  Inflammatory_sensing_core_score = "Inflammatory sensing"
)

violin_dt <- spot_dt[region %in% region_keep,
                     c("region", feature_keep), with = FALSE]
violin_long <- melt(violin_dt, id.vars = "region",
                    measure.vars = feature_keep,
                    variable.name = "feature", value.name = "score")
violin_long[, region := factor(region, levels = region_keep)]
violin_long[, feature2 := factor(feature_lab[feature], levels = feature_lab[feature_keep])]
set.seed(1)
violin_sub <- violin_long[, .SD[sample(.N, min(.N, 6000))], by = feature2]

pC <- ggplot(violin_sub, aes(x = region, y = score, fill = region)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.15, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.25, fill = "white", alpha = 0.75) +
  facet_wrap(~feature2, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = region_cols, guide = "none") +
  labs(title = "C  Spot-level module distributions by spatial region", x = NULL, y = "Module score") +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

# ---------- D. cluster module landscape heatmap ----------
cluster_keep <- c("Mature", "TA", "Stem", "Myeloid", "Follicle", "Inflammatory",
                  "Plasma cell", "Endothelium", "Glia", "Myenteric plexus",
                  "Muscle", "ICC", "Neuron", "Blood vessel", "Adipose")
cluster_plot <- cluster_dt[cluster %in% cluster_keep & feature %in% feature_keep]
cluster_plot[, cluster := factor(cluster, levels = rev(cluster_keep))]
cluster_plot[, module := factor(feature_lab[feature], levels = feature_lab[feature_keep])]
cluster_plot[, scaled_score := as.numeric(scale(mean_score)), by = module]
cluster_plot[is.na(scaled_score), scaled_score := 0]

pD <- ggplot(cluster_plot, aes(x = module, y = cluster, fill = scaled_score)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", mean_score)), size = 2.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "Column z") +
  labs(title = "D  Module landscape across adult CD cell-state clusters", x = NULL, y = NULL) +
  theme_pub(8.5) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 25, hjust = 1))

# ---------- E. candidate gene dotplot by region ----------
gene_keep <- c("KRT15", "DSP", "OCLN", "TJP1", "S100A14", "PYCARD",
               "EPCAM", "KRT8", "KRT18", "KRT19", "DSG2", "DSC2", "CLDN4")
expr_cols <- paste0(gene_keep, "_expr")

dot_dt <- spot_dt[region %in% region_keep, c("region", expr_cols), with = FALSE]
dot_long <- melt(dot_dt, id.vars = "region", measure.vars = expr_cols,
                 variable.name = "feature", value.name = "expr")
dot_long[, gene := sub("_expr$", "", feature)]
dot_sum <- dot_long[, .(
  mean_expr = mean(expr, na.rm = TRUE),
  pct_expr = mean(expr > 0, na.rm = TRUE) * 100
), by = .(region, gene)]
dot_sum[, region := factor(region, levels = region_keep)]
dot_sum[, gene := factor(gene, levels = rev(gene_keep))]

pE <- ggplot(dot_sum, aes(x = region, y = gene)) +
  geom_point(aes(size = pct_expr, color = mean_expr), alpha = 0.95) +
  scale_color_gradientn(colors = c("#F7FBFF", "#6BAED6", "#08519C"),
                        name = "Mean\nexpression") +
  scale_size(range = c(1.0, 6.0), name = "% spots\nexpressing") +
  labs(title = "E  Candidate epithelial/barrier gene expression", x = NULL, y = NULL) +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        panel.grid.major = element_line(linewidth = 0.18, color = "grey90"))

# ---------- F. author-derived enrichment bubble heatmap ----------
selected_pairs <- data.table(
  cell_state = c("Mature", "TA", "Stem",
                 "Myeloid", "Plasma cell", "Inflammatory", "Follicle",
                 "Endothelium", "Myenteric plexus", "Muscle", "ICC"),
  spatial_domain = c("Epithelial", "Epithelial", "Epithelial",
                     "Follicle", "Follicle", "Inflammatory", "Inflammatory",
                     "Stromal", "Neuron", "Muscle", "Muscle")
)
edt <- enrich_dt[analysis == "Cell-proportion-adjusted enrichment"]
edt <- merge(selected_pairs, edt, by = c("cell_state", "spatial_domain"), all.x = TRUE)
edt[, pair := paste(cell_state, spatial_domain, sep = " × ")]
edt[, pair := factor(pair, levels = rev(unique(pair)))]
edt[, mlog10p := -log10(pvalue)]
edt[, evidence := ifelse(pvalue < 0.05, "Nominal P<0.05", "Trend/non-significant")]

pF <- ggplot(edt, aes(x = spatial_domain, y = cell_state)) +
  geom_point(aes(size = mlog10p, fill = mlog10p, shape = evidence),
             color = "black", alpha = 0.95) +
  scale_shape_manual(values = c("Nominal P<0.05" = 21, "Trend/non-significant" = 24),
                     name = "Evidence") +
  scale_fill_gradientn(colors = c("#FEE5D9", "#FCAE91", "#FB6A4A", "#A50F15"),
                       name = "-log10(P)") +
  scale_size(range = c(2.0, 7.0), name = "-log10(P)") +
  labs(title = "F  SCP2959 spatial GWAS enrichment", x = "Spatial domain", y = "Cell state") +
  theme_pub(8.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

# ---------- G. official adult gsMap ACAT lollipop ----------
acat_keep <- rbind(
  cluster_acat[subset == "all_samples"][order(acat_p)][1:8, .(annotation, acat_p, source = "Cluster")],
  region_acat[subset == "all_samples"][order(acat_p)][1:4, .(annotation, acat_p, source = "Region")]
)
acat_keep[, label := paste0(source, ": ", annotation)]
acat_keep[, label := factor(label, levels = rev(label[order(acat_p)]))]
acat_keep[, neglog10 := -log10(acat_p)]
acat_keep[, source := factor(source, levels = c("Region", "Cluster"))]

pG <- ggplot(acat_keep, aes(x = neglog10, y = label, color = source)) +
  geom_segment(aes(x = 0, xend = neglog10, y = label, yend = label), linewidth = 0.6, alpha = 0.85) +
  geom_point(size = 2.4) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", linewidth = 0.35, color = "grey30") +
  scale_color_manual(values = c("Region" = "#E7298A", "Cluster" = "#1F78B4"), name = NULL) +
  labs(title = "G  Adult CD gsMap ACAT summary", x = "-log10(ACAT P)", y = NULL) +
  theme_pub(8.5) +
  theme(legend.position = "bottom")

# Save individual panels
ggsave(file.path(outdir, "Figure6A_sample_composition_v2.png"), pA, width = 5.0, height = 3.1, dpi = 300)
ggsave(file.path(outdir, "Figure6B_spatial_maps_v2.png"), pB, width = 8.5, height = 3.1, dpi = 300)
ggsave(file.path(outdir, "Figure6C_violin_region_modules_v2.png"), pC, width = 8.5, height = 3.4, dpi = 300)
ggsave(file.path(outdir, "Figure6D_cluster_module_heatmap_v2.png"), pD, width = 5.0, height = 5.0, dpi = 300)
ggsave(file.path(outdir, "Figure6E_gene_dotplot_v2.png"), pE, width = 5.0, height = 5.0, dpi = 300)
ggsave(file.path(outdir, "Figure6F_enrichment_bubble_v2.png"), pF, width = 5.0, height = 5.0, dpi = 300)
ggsave(file.path(outdir, "Figure6G_ACAT_lollipop_v2.png"), pG, width = 5.0, height = 5.0, dpi = 300)

# Manual layout
pdf(file.path(outdir, "Figure6_SCP2959_CD_adult_validation_v2.pdf"), width = 15.5, height = 12.5)
grid.newpage()
pushViewport(viewport(layout = grid.layout(
  nrow = 3, ncol = 3,
  heights = unit(c(0.27, 0.31, 0.42), "npc"),
  widths = unit(c(0.33, 0.34, 0.33), "npc")
)))
grid.text(
  "Figure 6. Adult human Crohn's disease spatial transcriptomics supports epithelial/barrier and lesion-context localization of prioritized programs",
  x = 0.5, y = 0.988,
  gp = gpar(fontface = "bold", fontsize = 13)
)

print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 2:3))
print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2))
print(pD, vp = viewport(layout.pos.row = 2, layout.pos.col = 3))
print(pE, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
print(pF, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
print(pG, vp = viewport(layout.pos.row = 3, layout.pos.col = 3))
dev.off()

png(file.path(outdir, "Figure6_SCP2959_CD_adult_validation_v2.png"),
    width = 15.5, height = 12.5, units = "in", res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(
  nrow = 3, ncol = 3,
  heights = unit(c(0.27, 0.31, 0.42), "npc"),
  widths = unit(c(0.33, 0.34, 0.33), "npc")
)))
grid.text(
  "Figure 6. Adult human Crohn's disease spatial transcriptomics supports epithelial/barrier and lesion-context localization of prioritized programs",
  x = 0.5, y = 0.988,
  gp = gpar(fontface = "bold", fontsize = 13)
)

print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 2:3))
print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2))
print(pD, vp = viewport(layout.pos.row = 2, layout.pos.col = 3))
print(pE, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
print(pF, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
print(pG, vp = viewport(layout.pos.row = 3, layout.pos.col = 3))
dev.off()

# Source data
fwrite(sample_dt, file.path(outdir, "Figure6A_sample_source.tsv"), sep = "\t")
fwrite(map_dt, file.path(outdir, "Figure6B_spatial_map_source.tsv"), sep = "\t")
fwrite(violin_long, file.path(outdir, "Figure6C_violin_source.tsv"), sep = "\t")
fwrite(cluster_plot, file.path(outdir, "Figure6D_cluster_module_heatmap_source.tsv"), sep = "\t")
fwrite(dot_sum, file.path(outdir, "Figure6E_gene_dotplot_source.tsv"), sep = "\t")
fwrite(edt, file.path(outdir, "Figure6F_enrichment_bubble_source.tsv"), sep = "\t")
fwrite(acat_keep, file.path(outdir, "Figure6G_ACAT_lollipop_source.tsv"), sep = "\t")

cat("Done. Figure 6 v2 files written to:", outdir, "\n")
