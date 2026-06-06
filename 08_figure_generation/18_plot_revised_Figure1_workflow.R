suppressPackageStartupMessages({
  library(grid)
})

outdir <- "06_results/Figure1_revised"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---------- helpers ----------
draw_round_rect <- function(x, y, w, h, label,
                            fill = "#EAF2EF",
                            col = "#6B7C7D",
                            lwd = 1,
                            fontsize = 8.5,
                            fontface = "plain",
                            r = unit(0.04, "snpc")) {
  grid.roundrect(
    x = x, y = y, width = w, height = h,
    r = r,
    gp = gpar(fill = fill, col = col, lwd = lwd)
  )
  grid.text(
    label,
    x = x, y = y,
    gp = gpar(fontsize = fontsize, fontface = fontface, col = "#2F3437"),
    just = "center"
  )
}

draw_rect <- function(x, y, w, h, label,
                      fill = "#F7F1EA",
                      col = "#8A8A8A",
                      lwd = 0.8,
                      fontsize = 8.2,
                      fontface = "plain") {
  grid.rect(
    x = x, y = y, width = w, height = h,
    gp = gpar(fill = fill, col = col, lwd = lwd)
  )
  grid.text(
    label,
    x = x, y = y,
    gp = gpar(fontsize = fontsize, fontface = fontface, col = "#2F3437"),
    just = "center"
  )
}

draw_arrow <- function(x0, y0, x1, y1, col = "#5E6A6D", lwd = 1.2) {
  grid.segments(
    x0 = x0, y0 = y0, x1 = x1, y1 = y1,
    arrow = arrow(length = unit(0.12, "inches"), type = "closed"),
    gp = gpar(col = col, lwd = lwd)
  )
}

draw_line <- function(x0, y0, x1, y1, col = "#5E6A6D", lwd = 1.0, lty = 1) {
  grid.segments(
    x0 = x0, y0 = y0, x1 = x1, y1 = y1,
    gp = gpar(col = col, lwd = lwd, lty = lty)
  )
}

draw_stage <- function(i, y, left_label, header, b1, b2, b3, tool_label) {
  # left box
  draw_round_rect(
    x = 0.095, y = y, w = 0.145, h = 0.057,
    label = left_label,
    fill = "#BFD3DC", col = "#5D7D87",
    fontsize = 7.8
  )

  # center outer dashed box
  grid.roundrect(
    x = 0.505, y = y, width = 0.555, height = 0.115,
    r = unit(0.018, "snpc"),
    gp = gpar(fill = NA, col = "#7B8588", lwd = 1.0, lty = "dashed")
  )

  # header
  draw_rect(
    x = 0.505, y = y + 0.038, w = 0.525, h = 0.027,
    label = header,
    fill = "#E8F0EA", col = "#7A8E86",
    fontsize = 8.1,
    fontface = "plain"
  )

  # three sub-boxes
  draw_rect(
    x = 0.335, y = y - 0.016, w = 0.166, h = 0.053,
    label = b1,
    fill = "#F7F2EA", col = "#9C9488",
    fontsize = 7.4
  )
  draw_rect(
    x = 0.505, y = y - 0.016, w = 0.166, h = 0.053,
    label = b2,
    fill = "#EEF5EF", col = "#8A9A90",
    fontsize = 7.4
  )
  draw_rect(
    x = 0.675, y = y - 0.016, w = 0.166, h = 0.053,
    label = b3,
    fill = "#F2EEF8", col = "#8E819B",
    fontsize = 7.4
  )

  # right tool
  draw_round_rect(
    x = 0.875, y = y, w = 0.145, h = 0.057,
    label = tool_label,
    fill = "#BFD3DC", col = "#5D7D87",
    fontsize = 8.0
  )

  # side arrows from left to center and center to tool
  draw_arrow(0.178, y, 0.225, y)
  draw_arrow(0.785, y, 0.810, y)
}

# ---------- canvas ----------
plot_file_pdf <- file.path(outdir, "Figure1_revised_workflow_v2.pdf")
plot_file_png <- file.path(outdir, "Figure1_revised_workflow_v2.png")

make_plot <- function() {
  grid.newpage()

  # background
  grid.rect(
    x = 0.5, y = 0.5, width = 0.98, height = 0.96,
    gp = gpar(fill = "#F4F8F5", col = NA)
  )

  # top headers
  draw_round_rect(
    x = 0.095, y = 0.955, w = 0.19, h = 0.040,
    label = "Research\nframework",
    fill = "#F4EEF4", col = "#8A8297",
    fontsize = 8.4
  )
  draw_round_rect(
    x = 0.505, y = 0.955, w = 0.19, h = 0.040,
    label = "Analytical workflow",
    fill = "#F4EEF4", col = "#8A8297",
    fontsize = 8.4
  )
  draw_round_rect(
    x = 0.875, y = 0.955, w = 0.19, h = 0.040,
    label = "Core\ntools",
    fill = "#F4EEF4", col = "#8A8297",
    fontsize = 8.4
  )

  # y positions for 6 rows
  ys <- c(0.850, 0.705, 0.560, 0.415, 0.270, 0.125)

  # vertical arrows left and right
  draw_arrow(0.095, 0.930, 0.095, ys[1] + 0.040)
  draw_arrow(0.875, 0.930, 0.875, ys[1] + 0.040)
  for (i in 1:5) {
    draw_arrow(0.095, ys[i] - 0.035, 0.095, ys[i+1] + 0.035)
    draw_arrow(0.875, ys[i] - 0.035, 0.875, ys[i+1] + 0.035)
    draw_arrow(0.505, ys[i] - 0.070, 0.505, ys[i+1] + 0.070)
  }

  # stages
  draw_stage(
    i = 1, y = ys[1],
    left_label = "1. Data\nacquisition",
    header = "Study design and input preparation",
    b1 = "European-ancestry\nCD GWAS\nsummary statistics",
    b2 = "Baseline annotations,\nGTEx v8, 1000G EUR,\nE16.5 atlas, SCP2959",
    b3 = "Quality control,\nharmonization, and\ntool-specific formatting",
    tool_label = "GWAS\nformatting"
  )

  draw_stage(
    i = 2, y = ys[2],
    left_label = "2. Heritability\ncontext analysis",
    header = "Heritability partitioning and tissue/cell-context enrichment",
    b1 = "S-LDSC across\nbaseline functional\nannotations",
    b2 = "LDSC-SEG with\nGTEx v8 tissue /\ncell expression",
    b3 = "Nominal and\nsuggestive regulatory /\ntissue-context signals",
    tool_label = "S-LDSC\nLDSC-SEG"
  )

  draw_stage(
    i = 3, y = ys[3],
    left_label = "3. Gene\nprioritization",
    header = "Gene-level association and polygenic prioritization",
    b1 = "MAGMA gene-level\nassociation using\n1000 Genomes EUR LD",
    b2 = "PoPS polygenic\nprioritization using\ngenome-wide features",
    b3 = "Concordant core\ngenes and supportive\ncandidate genes",
    tool_label = "MAGMA\nPoPS"
  )

  draw_stage(
    i = 4, y = ys[4],
    left_label = "4. Spatial and\nfunctional mapping",
    header = "Developmental spatial genetic mapping and functional characterization",
    b1 = "gsMap projection onto\nthe E16.5 murine\nspatial atlas",
    b2 = "Ortholog mapping,\nGSS, spatial LD score,\nand Cauchy testing",
    b3 = "GO biological process\nenrichment of top\nGSS genes",
    tool_label = "gsMap\nGO analysis"
  )

  draw_stage(
    i = 5, y = ys[5],
    left_label = "5. Adult human\nspatial validation",
    header = "Adult human CD spatial validation",
    b1 = "SCP2959 stricturing\nCD Visium sections\n20 sections, 58,815 spots",
    b2 = "Epithelial/barrier\nmodule scores and\ncandidate gene mapping",
    b3 = "Author GWAS enrichment\nand adult gsMap\nACAT summaries",
    tool_label = "SCP2959\nVisium"
  )

  draw_stage(
    i = 6, y = ys[6],
    left_label = "6. Supportive\nRT-qPCR evidence",
    header = "Supportive epithelial perturbation and integrative interpretation",
    b1 = "Inflammatory epithelial\nmodel: NCM460 cells\ntreated with LPS",
    b2 = "RT-qPCR of KRT15,\nDSP, S100A14, OCLN,\nTJP1, and PYCARD",
    b3 = "Integrated model across\nregulatory, spatial,\nadult tissue, and cell layers",
    tool_label = "NCM460 + LPS\nRT-qPCR"
  )
}

# PDF
pdf(plot_file_pdf, width = 12.5, height = 13.0)
make_plot()
dev.off()

# PNG
png(plot_file_png, width = 12.5, height = 13.0, units = "in", res = 300)
make_plot()
dev.off()

cat("Done. Figure 1 written to:\n")
cat(plot_file_pdf, "\n")
cat(plot_file_png, "\n")
