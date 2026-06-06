suppressPackageStartupMessages({
  library(data.table)
})

# This script adds BH q values and evidence labels to parsed S-LDSC/LDSC-SEG tables.
# Input tables should contain at least: annotation, enrichment, P.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 02_label_S-LDSC_LDSC-SEG_evidence.R input.tsv output.tsv")
}

infile <- args[1]
outfile <- args[2]

dt <- fread(infile)
pcol <- grep("^P$|^p$|pvalue|P_value|p_value", names(dt), value = TRUE)[1]
if (is.na(pcol)) stop("No P-value column detected.")

dt[, raw_P := as.numeric(get(pcol))]
dt[, BH_q := p.adjust(raw_P, method = "BH")]
dt[, evidence_label := fifelse(
  BH_q < 0.05, "FDR-significant",
  fifelse(raw_P < 0.05, "Nominal raw P<0.05",
          fifelse(raw_P < 0.10, "Suggestive 0.05<=P<0.10", "Not significant"))
)]

fwrite(dt, outfile, sep = "\t")
