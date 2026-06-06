suppressPackageStartupMessages({
  library(data.table)
})

# Collect E16.5 gsMap organ-level Cauchy and GSS outputs.
# Usage:
# Rscript 02_collect_E16p5_gsMap_outputs.R gsmap_result_dir output_prefix

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 02_collect_E16p5_gsMap_outputs.R gsmap_result_dir output_prefix")
}

resdir <- args[1]
prefix <- args[2]

cauchy_files <- list.files(resdir, pattern = "Cauchy.*csv|cauchy.*csv", recursive = TRUE, full.names = TRUE)
if (length(cauchy_files) > 0) {
  dt <- rbindlist(lapply(cauchy_files, fread), fill = TRUE, idcol = "source_file")
  pcol <- grep("p|P|cauchy", names(dt), value = TRUE)[1]
  if (!is.na(pcol)) {
    dt[, raw_P := as.numeric(get(pcol))]
    dt[, BH_q := p.adjust(raw_P, method = "BH")]
    dt[, evidence_label := fifelse(raw_P < 0.05, "Nominal raw P<0.05",
                                   fifelse(raw_P < 0.10, "Suggestive 0.05<=P<0.10", "Not significant"))]
  }
  fwrite(dt, paste0(prefix, "_organ_cauchy_collected.tsv"), sep = "\t")
}

gss_files <- list.files(resdir, pattern = "GSS|gene.*score|gsMap_plot", recursive = TRUE, full.names = TRUE)
if (length(gss_files) > 0) {
  manifest <- data.table(file = gss_files)
  fwrite(manifest, paste0(prefix, "_GSS_file_manifest.tsv"), sep = "\t")
}
