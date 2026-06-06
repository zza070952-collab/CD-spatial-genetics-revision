suppressPackageStartupMessages({
  library(data.table)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

# GO BP enrichment for gsMap-prioritized genes.
# Usage:
# Rscript 01_GO_enrichment_gsMap_prioritized_genes.R input_genes.tsv output_prefix
#
# input_genes.tsv should contain a column named gene or SYMBOL.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 01_GO_enrichment_gsMap_prioritized_genes.R input_genes.tsv output_prefix")
}

infile <- args[1]
prefix <- args[2]

dt <- fread(infile)
gene_col <- grep("^gene$|symbol|gene_symbol", names(dt), ignore.case = TRUE, value = TRUE)[1]
if (is.na(gene_col)) stop("No gene column found.")

genes <- unique(na.omit(dt[[gene_col]]))

ego <- enrichGO(
  gene = genes,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

res <- as.data.table(ego@result)
fwrite(res, paste0(prefix, "_GO_BP_enrichment.tsv"), sep = "\t")

pdf(paste0(prefix, "_GO_BP_dotplot.pdf"), width = 7, height = 5)
print(dotplot(ego, showCategory = 20))
dev.off()
