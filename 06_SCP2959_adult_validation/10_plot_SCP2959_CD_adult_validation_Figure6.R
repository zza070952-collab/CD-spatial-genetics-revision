suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

outdir <- "06_results/SCP2959_CD_Figure6"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

module_dir <- "06_results/SCP2959_CD_barrier_module_all_samples"
sample_file <- "03_input_h5ad/SCP2959_all/SCP2959_sample_summary.tsv"
cluster_acat_file <- "06_results/SCP2959_CD_all_cluster/SCP2959_CD_all_cluster_cauchy_acat_summary.tsv"
region_acat_file <- "06_results/SCP2959_CD_all_region/SCP2959_CD_all_region_cauchy_acat_summary.tsv"
enrich_file <- "/home/asset/IBD/adult_spatial_audit/04_adult_spatial_pilot/SCP2959_CD_fibrosis/final_gwas_enrichment/SCP2959_gwas_enrichment_long_table.tsv"

sample_dt <- fread(sample_file)
region_dt <- fread(file.path(module_dir, "SCP2959_module_summary_by_region_all20.tsv"))
cluster_dt <- fread(file.path(module_dir, "SCP2959_module_summary_by_cluster_all20.tsv"))
gene_region_dt <- fread(file.path(module_dir, "SCP2959_candidate_gene_expr_summary_by_region_all20.tsv"))
enrich_dt <- fread(enrich_file)
cluster_acat <- fread(cluster_acat_file)
region_acat <- fread(region_acat_file)

sample_dt[, dx := factor(dx, levels = c("Adjacent", "Fibrotic"))]

pA <- ggplot(sample_dt, aes(x = dx, y = n_spots)) +
  geom_boxplot(width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 1.5, alpha = 0.85) +
  labs(title = "A  Adult CD spatial sections", x = NULL, y = "Spots per section") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

region_keep <- c("Epithelial", "LP", "Immune", "Muscle")
feature_keep <- c("CD_structural_barrier_core_score",
                  "Epithelial_barrier_extended_score",
                  "Inflammatory_sensing_core_score")
feature_lab <- c(
  CD_structural_barrier_core_score = "Structural/barrier core",
  Epithelial_barrier_extended_score = "Epithelial barrier extended",
  Inflammatory_sensing_core_score = "Inflammatory sensing"
)

region_plot <- region_dt[region %in% region_keep & feature %in% feature_keep]
region_plot[, region := factor(region, levels = region_keep)]
region_plot[, feature2 := factor(feature_lab[feature], levels = feature_lab[feature_keep])]

pB <- ggplot(region_plot, aes(x = region, y = mean_score)) +
  geom_col(width = 0.65) +
  facet_wrap(~feature2, nrow = 1, scales = "free_y") +
  labs(title = "B  Module scores by spatial region", x = NULL, y = "Mean module score") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_rect(fill = "grey92"),
        panel.grid.minor = element_blank())

cluster_keep <- c("Mature", "TA", "Stem", "Myeloid", "Follicle", "Inflammatory",
                  "Plasma cell", "Endothelium", "Glia", "Myenteric plexus",
                  "Muscle", "ICC", "Neuron", "Blood vessel", "Adipose")
cluster_plot <- cluster_dt[cluster %in% cluster_keep & feature %in% feature_keep]
cluster_plot[, cluster := factor(cluster, levels = cluster_keep)]
cluster_plot[, feature2 := factor(feature_lab[feature], levels = feature_lab[feature_keep])]

pC <- ggplot(cluster_plot, aes(x = cluster, y = mean_score)) +
  geom_col(width = 0.65) +
  facet_wrap(~feature2, nrow = 1, scales = "free_y") +
  labs(title = "C  Module scores by cell-state cluster", x = NULL, y = "Mean module score") +
  theme_bw(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 60, hjust = 1),
        strip.background = element_rect(fill = "grey92"),
        panel.grid.minor = element_blank())

gene_keep <- c("KRT15", "DSP", "OCLN", "TJP1", "S100A14", "PYCARD",
               "EPCAM", "KRT8", "KRT18", "KRT19", "DSG2", "DSC2", "CLDN4")
gene_feature_keep <- paste0(gene_keep, "_expr")

gdt <- gene_region_dt[region %in% region_keep & feature %in% gene_feature_keep]
gdt[, gene := sub("_expr$", "", feature)]
gdt[, region := factor(region, levels = region_keep)]
gdt[, gene := factor(gene, levels = rev(gene_keep))]
gdt[, z := as.numeric(scale(mean_score)), by = gene]
gdt[is.na(z), z := 0]

pD <- ggplot(gdt, aes(x = region, y = gene, fill = z)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c",
                       midpoint = 0, name = "Row z") +
  labs(title = "D  Candidate gene expression by region", x = NULL, y = NULL) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))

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

pE <- ggplot(edt, aes(x = "Adjusted enrichment", y = pair, fill = mlog10p)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = ifelse(pvalue < 0.05, paste0("P=", signif(pvalue, 2)), "")),
            size = 2.6) +
  scale_fill_gradient(low = "white", high = "#b2182b", name = "-log10(P)") +
  labs(title = "E  Author-derived spatial GWAS enrichment", x = NULL, y = NULL) +
  theme_bw(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold"),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 25, hjust = 1))

acat_keep <- rbind(
  cluster_acat[subset == "all_samples"][order(acat_p)][1:8, .(annotation, acat_p, source = "Cluster")],
  region_acat[subset == "all_samples"][order(acat_p)][1:4, .(annotation, acat_p, source = "Region")]
)
acat_keep[, label := paste0(source, ": ", annotation)]
acat_keep[, label := factor(label, levels = rev(label[order(acat_p)]))]
acat_keep[, neglog10 := -log10(acat_p)]

pF <- ggplot(acat_keep, aes(x = neglog10, y = label)) +
  geom_col(width = 0.65) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3) +
  labs(title = "F  Adult CD gsMap ACAT summary", x = "-log10(ACAT P)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

# Save individual panels first
ggsave(file.path(outdir, "Figure6A_sample_composition.png"), pA, width = 4.0, height = 3.2, dpi = 300)
ggsave(file.path(outdir, "Figure6B_region_modules.png"), pB, width = 8.6, height = 3.2, dpi = 300)
ggsave(file.path(outdir, "Figure6C_cluster_modules.png"), pC, width = 13.2, height = 3.6, dpi = 300)
ggsave(file.path(outdir, "Figure6D_gene_region_heatmap.png"), pD, width = 4.8, height = 4.2, dpi = 300)
ggsave(file.path(outdir, "Figure6E_selected_enrichment.png"), pE, width = 4.9, height = 4.2, dpi = 300)
ggsave(file.path(outdir, "Figure6F_ACAT_summary.png"), pF, width = 4.9, height = 4.2, dpi = 300)

# Manual grid layout, avoiding patchwork
pdf(file.path(outdir, "Figure6_SCP2959_CD_adult_validation_v1.pdf"), width = 14.5, height = 11.2)
grid.newpage()
pushViewport(viewport(layout = grid.layout(
  nrow = 3, ncol = 3,
  heights = unit(c(0.29, 0.32, 0.39), "npc"),
  widths = unit(c(0.32, 0.34, 0.34), "npc")
)))

grid.text(
  "Figure 6. Adult human CD spatial transcriptomics supports epithelial and lesion-context localization of the prioritized barrier-remodeling program",
  x = 0.5, y = 0.985,
  gp = gpar(fontface = "bold", fontsize = 13)
)

print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 2:3))
print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:3))
print(pD, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
print(pE, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
print(pF, vp = viewport(layout.pos.row = 3, layout.pos.col = 3))
dev.off()

png(file.path(outdir, "Figure6_SCP2959_CD_adult_validation_v1.png"),
    width = 14.5, height = 11.2, units = "in", res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(
  nrow = 3, ncol = 3,
  heights = unit(c(0.29, 0.32, 0.39), "npc"),
  widths = unit(c(0.32, 0.34, 0.34), "npc")
)))

grid.text(
  "Figure 6. Adult human CD spatial transcriptomics supports epithelial and lesion-context localization of the prioritized barrier-remodeling program",
  x = 0.5, y = 0.985,
  gp = gpar(fontface = "bold", fontsize = 13)
)

print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 2:3))
print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 1:3))
print(pD, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
print(pE, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
print(pF, vp = viewport(layout.pos.row = 3, layout.pos.col = 3))
dev.off()

fwrite(region_plot, file.path(outdir, "Figure6B_region_module_source.tsv"), sep = "\t")
fwrite(cluster_plot, file.path(outdir, "Figure6C_cluster_module_source.tsv"), sep = "\t")
fwrite(gdt, file.path(outdir, "Figure6D_gene_region_heatmap_source.tsv"), sep = "\t")
fwrite(edt, file.path(outdir, "Figure6E_selected_enrichment_source.tsv"), sep = "\t")
fwrite(acat_keep, file.path(outdir, "Figure6F_ACAT_source.tsv"), sep = "\t")

cat("Done. Figure 6 files written to:", outdir, "\n")
