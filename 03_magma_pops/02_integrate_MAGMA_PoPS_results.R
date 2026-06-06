suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# Integrate MAGMA genes.out and PoPS predictions into a ranked table.
# Usage:
# Rscript 02_integrate_MAGMA_PoPS_results.R CD.genes.out CD.preds output_prefix

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 02_integrate_MAGMA_PoPS_results.R magma.genes.out pops.preds output_prefix")
}

magma_file <- args[1]
pops_file <- args[2]
prefix <- args[3]

magma <- fread(magma_file)
pops <- fread(pops_file)

# Common MAGMA columns: GENE, CHR, START, STOP, NSNPS, NPARAM, N, ZSTAT, P
# Common PoPS columns vary; try to detect gene symbol and score.
gene_col_m <- grep("^GENE$|gene|symbol", names(magma), ignore.case = TRUE, value = TRUE)[1]
p_col_m <- grep("^P$|pvalue|p_value", names(magma), ignore.case = TRUE, value = TRUE)[1]

gene_col_p <- grep("^gene$|symbol|gene_symbol", names(pops), ignore.case = TRUE, value = TRUE)[1]
score_col_p <- grep("score|pops", names(pops), ignore.case = TRUE, value = TRUE)[1]

setnames(magma, c(gene_col_m, p_col_m), c("gene", "MAGMA_P"))
setnames(pops, c(gene_col_p, score_col_p), c("gene", "PoPS_score"))

res <- merge(magma, pops[, .(gene, PoPS_score)], by = "gene", all.x = TRUE)
res[, MAGMA_Bonferroni_threshold := 0.05 / .N]
res[, MAGMA_Bonferroni_significant := MAGMA_P < MAGMA_Bonferroni_threshold]
res[, evidence_class := fifelse(
  MAGMA_Bonferroni_significant & !is.na(PoPS_score) & PoPS_score > 0,
  "Dual-supported core",
  fifelse(MAGMA_Bonferroni_significant, "MAGMA-led supportive",
          fifelse(!is.na(PoPS_score) & PoPS_score > quantile(PoPS_score, 0.99, na.rm = TRUE),
                  "PoPS-led supportive", "Other"))
)]

fwrite(res, paste0(prefix, "_MAGMA_PoPS_integrated.tsv"), sep = "\t")

top <- res[order(MAGMA_P)][1:min(.N, 50)]
fwrite(top, paste0(prefix, "_MAGMA_top50.tsv"), sep = "\t")
