suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

indir <- "06_results/SCP2959_CD_Figure6_v2"
outdir <- "06_results/SCP2959_CD_Figure6_v3"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

sample_dt <- fread(file.path(indir, "Figure6A_sample_source.tsv"))
map_dt <- fread(file.path(indir, "Figure6B_spatial_map_source.tsv"))
violin_long <- fread(file.path(indir, "Figure6C_violin_source.tsv"))
cluster_plot <- fread(file.path(indir, "Figure6D_cluster_module_heatmap_source.tsv"))
dot_sum <- fread(file.path(indir, "Figure6E_gene_dotplot_source.tsv"))
edt <- fread(file.path(indir, "Figure6F_enrichment_bubble_source.tsv"))
acat_keep <- fread(file.path(indir, "Figure6G_ACAT_lollipop_source.tsv"))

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

# A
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
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, size = 6.5),
    legend.position = "right",
    plot.margin = margin(4, 4, 4, 4)
  )

# B
map_dt[, sample_label_v3 := paste0(sample, "\n", dx, ifelse(inflamed == "Y", " / inflamed", ""))]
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
  facet_wrap(~sample_label_v3, nrow = 1) +
  labs(title = "B  Spatial maps of epithelial-barrier module", x = NULL, y = NULL) +
  theme_void(base_size = 8) +
  theme(
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    strip.text = element_text(face = "bold", size = 7),
    legend.position = "right",
    plot.margin = margin(4, 4, 4, 4)
  )

# C
violin_long[, region := factor(region, levels = c("Epithelial", "LP", "Immune", "Muscle"))]
violin_long[, feature2 := factor(feature2, levels = c("Structural/barrier core", "Epithelial barrier extended", "Inflammatory sensing"))]
set.seed(1)
violin_sub <- violin_long[, .SD[sample(.N, min(.N, 6000))], by = feature2]

pC <- ggplot(violin_sub, aes(x = region, y = score, fill = region)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.15, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.25, fill = "white", alpha = 0.75) +
  facet_wrap(~feature2, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = region_cols, guide = "none") +
  labs(title = "C  Spot-level module distributions by spatial region", x = NULL, y = "Module score") +
  theme_pub(8.5) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    plot.margin = margin(4, 4, 4, 4)
  )

# D
cluster_plot[, cluster := factor(cluster, levels = rev(c(
  "Mature", "TA", "Stem", "Myeloid", "Follicle", "Inflammatory",
  "Plasma cell", "Endothelium", "Glia", "Myenteric plexus",
  "Muscle", "ICC", "Neuron", "Blood vessel", "Adipose"
)))]
cluster_plot[, module := factor(module, levels = c("Structural/barrier core", "Epithelial barrier extended", "Inflammatory sensing"))]

pD <- ggplot(cluster_plot, aes(x = module, y = cluster, fill = scaled_score)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", mean_score)), size = 2.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "Column z") +
  labs(title = "D  Module landscape across adult CD cell-state clusters", x = NULL, y = NULL) +
  theme_pub(8.5) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 25, hjust = 1),
    plot.margin = margin(4, 4, 4, 4)
  )

# E
dot_sum[, region := factor(region, levels = c("Epithelial", "LP", "Immune", "Muscle"))]
gene_keep <- c("KRT15", "DSP", "OCLN", "TJP1", "S100A14", "PYCARD",
               "EPCAM", "KRT8", "KRT18", "KRT19", "DSG2", "DSC2", "CLDN4")
dot_sum[, gene := factor(gene, levels = rev(gene_keep))]

pE <- ggplot(dot_sum, aes(x = region, y = gene)) +
  geom_point(aes(size = pct_expr, color = mean_expr), alpha = 0.95) +
  scale_color_gradientn(colors = c("#F7FBFF", "#6BAED6", "#08519C"),
                        name = "Mean\nexpression") +
  scale_size(range = c(1.0, 6.0), name = "% spots\nexpressing") +
  labs(title = "E  Candidate epithelial/barrier gene expression", x = NULL, y = NULL) +
  theme_pub(8.5) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid.major = element_line(linewidth = 0.18, color = "grey90"),
    plot.margin = margin(4, 4, 4, 4)
  )

# F
edt[, evidence := factor(evidence, levels = c("Nominal P<0.05", "Trend/non-significant"))]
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
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    plot.margin = margin(4, 4, 4, 4)
  )

# G
acat_keep[, label := factor(label, levels = rev(as.character(label)[order(acat_p)]))]
acat_keep[, source := factor(source, levels = c("Region", "Cluster"))]

pG <- ggplot(acat_keep, aes(x = neglog10, y = label, color = source)) +
  geom_segment(aes(x = 0, xend = neglog10, y = label, yend = label), linewidth = 0.6, alpha = 0.85) +
  geom_point(size = 2.4) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", linewidth = 0.35, color = "grey30") +
  scale_color_manual(values = c("Region" = "#E7298A", "Cluster" = "#1F78B4"), name = NULL) +
  labs(title = "G  Adult CD gsMap ACAT summary", x = "-log10(ACAT P)", y = NULL) +
  theme_pub(8.5) +
  theme(
    legend.position = "bottom",
    plot.margin = margin(4, 4, 4, 4)
  )

# Individual panels
ggsave(file.path(outdir, "Figure6A_sample_composition_v3.png"), pA, width = 5.0, height = 3.2, dpi = 300)
ggsave(file.path(outdir, "Figure6B_spatial_maps_v3.png"), pB, width = 9.8, height = 3.2, dpi = 300)
ggsave(file.path(outdir, "Figure6C_violin_region_modules_v3.png"), pC, width = 10.0, height = 3.7, dpi = 300)
ggsave(file.path(outdir, "Figure6D_cluster_module_heatmap_v3.png"), pD, width = 5.1, height = 5.2, dpi = 300)
ggsave(file.path(outdir, "Figure6E_gene_dotplot_v3.png"), pE, width = 5.1, height = 5.2, dpi = 300)
ggsave(file.path(outdir, "Figure6F_enrichment_bubble_v3.png"), pF, width = 5.1, height = 5.2, dpi = 300)
ggsave(file.path(outdir, "Figure6G_ACAT_lollipop_v3.png"), pG, width = 5.1, height = 5.2, dpi = 300)

# Combined figure without internal global title
pdf(file.path(outdir, "Figure6_SCP2959_CD_adult_validation_v3.pdf"), width = 15.8, height = 12.3)
grid.newpage()
pushViewport(viewport(layout = grid.layout(
  nrow = 3, ncol = 3,
  heights = unit(c(0.27, 0.32, 0.41), "npc"),
  widths = unit(c(0.33, 0.34, 0.33), "npc")
)))
print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 2:3))
print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2))
print(pD, vp = viewport(layout.pos.row = 2, layout.pos.col = 3))
print(pE, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
print(pF, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
print(pG, vp = viewport(layout.pos.row = 3, layout.pos.col = 3))
dev.off()

png(file.path(outdir, "Figure6_SCP2959_CD_adult_validation_v3.png"),
    width = 15.8, height = 12.3, units = "in", res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(
  nrow = 3, ncol = 3,
  heights = unit(c(0.27, 0.32, 0.41), "npc"),
  widths = unit(c(0.33, 0.34, 0.33), "npc")
)))
print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 2:3))
print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:2))
print(pD, vp = viewport(layout.pos.row = 2, layout.pos.col = 3))
print(pE, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
print(pF, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
print(pG, vp = viewport(layout.pos.row = 3, layout.pos.col = 3))
dev.off()

cat("Done. Figure 6 v3 written to:", outdir, "\n")
