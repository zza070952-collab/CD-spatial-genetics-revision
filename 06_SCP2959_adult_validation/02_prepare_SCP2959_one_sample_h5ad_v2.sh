#!/usr/bin/env bash
set -euo pipefail

LOG="/home/asset/IBD/adult_gsmap_official_run/00_logs/02_prepare_SCP2959_one_sample_h5ad_v2_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate gsmap_adult_310

SRC="/home/asset/IBD/adult_spatial_audit/02_SCP2959_CD_fibrosis/github_bundle/extracted_key/github/vis.rds"
OUT="/home/asset/IBD/adult_gsmap_official_run/03_input_h5ad/SCP2959"
mkdir -p "$OUT"

echo "===== export SCP2959 one pilot sample ====="
date

Rscript - <<'RS'
suppressPackageStartupMessages({
  library(Matrix)
})

src <- "/home/asset/IBD/adult_spatial_audit/02_SCP2959_CD_fibrosis/github_bundle/extracted_key/github/vis.rds"
out <- "/home/asset/IBD/adult_gsmap_official_run/03_input_h5ad/SCP2959"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

vis <- readRDS(src)
md <- vis$meta.data
md$sample <- as.character(md$sample)
md$dx <- as.character(md$dx)
md$inflamed <- as.character(md$inflamed)

sample_summary <- as.data.frame(table(md$sample, md$dx, md$inflamed), stringsAsFactors = FALSE)
colnames(sample_summary) <- c("sample", "dx", "inflamed", "n_spots")
sample_summary$n_spots <- as.integer(sample_summary$n_spots)
sample_summary <- sample_summary[sample_summary$n_spots > 0, ]
sample_summary <- sample_summary[order(sample_summary$inflamed, -sample_summary$n_spots), ]

write.table(
  sample_summary,
  file = file.path(out, "SCP2959_sample_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("===== sample summary =====\n")
print(sample_summary)

pilot_sample <- "V10A14-143_D"
if (!(pilot_sample %in% md$sample)) {
  stop("Pilot sample V10A14-143_D not found in vis$meta.data$sample")
}

cat("PILOT_SAMPLE=", pilot_sample, "\n", sep = "")
writeLines(as.character(pilot_sample), file.path(out, "PILOT_SAMPLE.txt"))

mat <- vis$counts
if (is.null(rownames(mat)) || is.null(colnames(mat))) {
  mat <- vis$data
}
stopifnot(!is.null(rownames(mat)))
stopifnot(!is.null(colnames(mat)))

cols <- rownames(md)[md$sample == pilot_sample]
cols <- intersect(cols, colnames(mat))
stopifnot(length(cols) > 100)

submat <- mat[, cols, drop = FALSE]
submd <- md[cols, , drop = FALSE]

coords <- vis$impos[[pilot_sample]]
stopifnot(!is.null(coords))

common <- intersect(rownames(submd), rownames(coords))
submat <- submat[, common, drop = FALSE]
submd <- submd[common, , drop = FALSE]
coords <- coords[common, , drop = FALSE]

sample_dir <- file.path(out, pilot_sample)
dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)

Matrix::writeMM(as(submat, "dgTMatrix"), file.path(sample_dir, "matrix_genes_by_spots.mtx"))

write.table(
  data.frame(gene = rownames(submat)),
  file = file.path(sample_dir, "genes.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)

write.table(
  data.frame(spot = colnames(submat)),
  file = file.path(sample_dir, "spots.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)

write.table(
  submd,
  file = file.path(sample_dir, "obs.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

write.table(
  coords[, 1:2, drop = FALSE],
  file = file.path(sample_dir, "spatial.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

cat("exported sample_dir:", sample_dir, "\n")
cat("genes:", nrow(submat), "spots:", ncol(submat), "\n")
cat("dx table:\n")
print(table(submd$dx))
cat("inflamed table:\n")
print(table(submd$inflamed))
cat("cluster table:\n")
print(sort(table(submd$cluster), decreasing = TRUE))
cat("region table:\n")
print(sort(table(submd$region), decreasing = TRUE))
RS

PILOT_SAMPLE=$(cat "$OUT/PILOT_SAMPLE.txt")
SAMPLE_DIR="$OUT/$PILOT_SAMPLE"

echo
echo "===== build h5ad ====="

python - <<PY
from pathlib import Path
import pandas as pd
import anndata as ad
import scipy.io

sample_dir = Path("$SAMPLE_DIR")
out_h5ad = sample_dir / f"{sample_dir.name}.h5ad"

mtx = scipy.io.mmread(sample_dir / "matrix_genes_by_spots.mtx").tocsr()
genes = pd.read_csv(sample_dir / "genes.tsv", sep="\\t", header=None)[0].astype(str).tolist()
spots = pd.read_csv(sample_dir / "spots.tsv", sep="\\t", header=None)[0].astype(str).tolist()
obs = pd.read_csv(sample_dir / "obs.tsv", sep="\\t", index_col=0)
spatial = pd.read_csv(sample_dir / "spatial.tsv", sep="\\t", index_col=0)

common = [s for s in spots if s in obs.index and s in spatial.index]
idx = [spots.index(s) for s in common]

X = mtx[:, idx].T.tocsr()
obs = obs.loc[common].copy()
spatial = spatial.loc[common].iloc[:, :2].to_numpy()

# 避免 h5ad 写入 object/categorical 混合类型报错
for col in obs.columns:
    if obs[col].dtype == "object":
        obs[col] = obs[col].astype(str)

var = pd.DataFrame(index=pd.Index(genes, name="gene"))
var.index = var.index.astype(str)
var = var[~var.index.duplicated(keep="first")]

# 如果有重复 gene，X 也需要同步；一般不会重复，但这里保守处理
if X.shape[1] != var.shape[0]:
    keep = ~pd.Index(genes).duplicated(keep="first")
    X = X[:, keep]

adata = ad.AnnData(X=X, obs=obs, var=var)
adata.layers["counts"] = X.copy()
adata.obsm["spatial"] = spatial

adata.write_h5ad(out_h5ad)

print("written:", out_h5ad)
print(adata)
print("obs columns:", list(adata.obs.columns))
print("cluster:")
print(adata.obs["cluster"].value_counts().head(20))
print("region:")
print(adata.obs["region"].value_counts().head(20))
PY

echo
echo "===== final h5ad ====="
ls -lh "$SAMPLE_DIR"/*.h5ad

echo "LOG=$LOG"
