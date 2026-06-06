#!/usr/bin/env bash
set -uo pipefail

MAIN_LOG="/home/asset/IBD/adult_gsmap_official_run/00_logs/06_SCP2959_all_cluster_batch_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$MAIN_LOG") 2>&1

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate gsmap_adult_310

BASE="/home/asset/IBD/adult_gsmap_official_run"
VIS_RDS="/home/asset/IBD/adult_spatial_audit/02_SCP2959_CD_fibrosis/github_bundle/extracted_key/github/vis.rds"
H5AD_DIR="$BASE/03_input_h5ad/SCP2959_all"
RESOURCE="$BASE/02_resource/gsMap_resource"
SUMSTATS="$BASE/04_sumstats/CD.sumstats.gz"
WORKDIR="$BASE/05_workdir/SCP2959_CD_all_cluster"
OUT_SUMMARY="$BASE/06_results/SCP2959_CD_all_cluster"

mkdir -p "$H5AD_DIR" "$WORKDIR" "$OUT_SUMMARY" "$BASE/00_logs"

echo "===== SCP2959 all-sample adult CD gsMap cluster batch ====="
date
echo "MAIN_LOG=$MAIN_LOG"

echo
echo "===== 1) Export all samples to h5ad if needed ====="

if [ ! -f "$H5AD_DIR/SCP2959_sample_summary.tsv" ]; then
Rscript - <<'RS'
suppressPackageStartupMessages({
  library(Matrix)
})

vis_rds <- "/home/asset/IBD/adult_spatial_audit/02_SCP2959_CD_fibrosis/github_bundle/extracted_key/github/vis.rds"
out <- "/home/asset/IBD/adult_gsmap_official_run/03_input_h5ad/SCP2959_all"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

vis <- readRDS(vis_rds)
md <- vis$meta.data
md$sample <- as.character(md$sample)
md$dx <- as.character(md$dx)
md$inflamed <- as.character(md$inflamed)

sample_summary <- as.data.frame(table(md$sample, md$dx, md$inflamed), stringsAsFactors = FALSE)
colnames(sample_summary) <- c("sample", "dx", "inflamed", "n_spots")
sample_summary$n_spots <- as.integer(sample_summary$n_spots)
sample_summary <- sample_summary[sample_summary$n_spots > 0, ]
sample_summary <- sample_summary[order(sample_summary$dx, sample_summary$sample), ]

write.table(sample_summary, file=file.path(out, "SCP2959_sample_summary.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

mat <- vis$counts
if (is.null(rownames(mat)) || is.null(colnames(mat))) mat <- vis$data

for (s in sample_summary$sample) {
  cat("Export sample:", s, "\n")
  sample_dir <- file.path(out, s)
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)

  if (file.exists(file.path(sample_dir, paste0(s, ".h5ad")))) {
    cat("  h5ad already exists, skip R export\n")
    next
  }

  cols <- rownames(md)[md$sample == s]
  cols <- intersect(cols, colnames(mat))
  coords <- vis$impos[[s]]
  common <- intersect(cols, rownames(coords))

  if (length(common) < 100) {
    cat("  too few common spots, skip:", length(common), "\n")
    next
  }

  submat <- mat[, common, drop=FALSE]
  submd <- md[common, , drop=FALSE]
  subcoords <- coords[common, 1:2, drop=FALSE]

  Matrix::writeMM(as(submat, "dgTMatrix"), file.path(sample_dir, "matrix_genes_by_spots.mtx"))
  write.table(data.frame(gene=rownames(submat)), file=file.path(sample_dir, "genes.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
  write.table(data.frame(spot=colnames(submat)), file=file.path(sample_dir, "spots.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
  write.table(submd, file=file.path(sample_dir, "obs.tsv"),
              sep="\t", quote=FALSE, col.names=NA)
  write.table(subcoords, file=file.path(sample_dir, "spatial.tsv"),
              sep="\t", quote=FALSE, col.names=NA)

  cat("  exported genes:", nrow(submat), "spots:", ncol(submat), "\n")
}
RS
fi

python - <<'PY'
from pathlib import Path
import pandas as pd
import scipy.io
import anndata as ad

base = Path("/home/asset/IBD/adult_gsmap_official_run/03_input_h5ad/SCP2959_all")
summary = pd.read_csv(base / "SCP2959_sample_summary.tsv", sep="\t")

for s in summary["sample"].astype(str):
    sample_dir = base / s
    out_h5ad = sample_dir / f"{s}.h5ad"
    if out_h5ad.exists():
        print("[skip h5ad exists]", out_h5ad)
        continue

    required = ["matrix_genes_by_spots.mtx", "genes.tsv", "spots.tsv", "obs.tsv", "spatial.tsv"]
    if not all((sample_dir / x).exists() for x in required):
        print("[missing files, skip]", s)
        continue

    print("[build h5ad]", s)
    mtx = scipy.io.mmread(sample_dir / "matrix_genes_by_spots.mtx").tocsr()
    genes = pd.read_csv(sample_dir / "genes.tsv", sep="\t", header=None)[0].astype(str).tolist()
    spots = pd.read_csv(sample_dir / "spots.tsv", sep="\t", header=None)[0].astype(str).tolist()
    obs = pd.read_csv(sample_dir / "obs.tsv", sep="\t", index_col=0)
    spatial = pd.read_csv(sample_dir / "spatial.tsv", sep="\t", index_col=0)

    common = [x for x in spots if x in obs.index and x in spatial.index]
    idx = [spots.index(x) for x in common]

    X = mtx[:, idx].T.tocsr()
    obs = obs.loc[common].copy()
    spatial = spatial.loc[common].iloc[:, :2].to_numpy()

    for col in obs.columns:
        if obs[col].dtype == "object":
            obs[col] = obs[col].astype(str)

    gene_index = pd.Index(genes, name="gene")
    keep = ~gene_index.duplicated(keep="first")
    gene_index = gene_index[keep]
    X = X[:, keep]

    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=gene_index))
    adata.layers["counts"] = X.copy()
    adata.obsm["spatial"] = spatial
    adata.write_h5ad(out_h5ad)
    print("  written", out_h5ad, adata.shape)
PY

echo
echo "===== 2) Run gsMap quick_mode, annotation=cluster, sequentially ====="

SAMPLES=$(awk 'NR>1 {print $1}' "$H5AD_DIR/SCP2959_sample_summary.tsv")

for SAMPLE in $SAMPLES; do
  H5AD="$H5AD_DIR/$SAMPLE/$SAMPLE.h5ad"
  CAUCHY="$WORKDIR/$SAMPLE/cauchy_combination/${SAMPLE}_CD.Cauchy.csv.gz"
  SAMPLE_LOG="$BASE/00_logs/06_gsmap_cluster_${SAMPLE}_$(date +%Y%m%d_%H%M%S).log"

  echo
  echo "===== SAMPLE: $SAMPLE ====="
  date

  if [ ! -f "$H5AD" ]; then
    echo "Missing h5ad: $H5AD ; skip"
    continue
  fi

  if [ -f "$CAUCHY" ]; then
    echo "Already done: $CAUCHY ; skip"
    continue
  fi

  gsmap quick_mode \
    --workdir "$WORKDIR" \
    --sample_name "$SAMPLE" \
    --gsMap_resource_dir "$RESOURCE" \
    --hdf5_path "$H5AD" \
    --annotation "cluster" \
    --data_layer "counts" \
    --sumstats_file "$SUMSTATS" \
    --trait_name "CD" \
    --max_processes 16 \
    > "$SAMPLE_LOG" 2>&1

  STATUS=$?
  echo "Sample $SAMPLE finished with status=$STATUS"
  echo "Sample log: $SAMPLE_LOG"

  if [ "$STATUS" -ne 0 ]; then
    echo "WARNING: sample failed: $SAMPLE"
  fi
done

echo
echo "===== 3) Collect all cluster Cauchy results ====="

python - <<'PY'
from pathlib import Path
import pandas as pd
import math

base = Path("/home/asset/IBD/adult_gsmap_official_run")
summary = pd.read_csv(base / "03_input_h5ad/SCP2959_all/SCP2959_sample_summary.tsv", sep="\t")
meta = summary.set_index("sample").to_dict("index")

workdir = base / "05_workdir/SCP2959_CD_all_cluster"
outdir = base / "06_results/SCP2959_CD_all_cluster"
outdir.mkdir(parents=True, exist_ok=True)

rows = []
for p in sorted(workdir.glob("*/cauchy_combination/*_CD.Cauchy.csv.gz")):
    sample = p.parts[-3]
    df = pd.read_csv(p)
    for _, r in df.iterrows():
        m = meta.get(sample, {})
        rows.append({
            "sample": sample,
            "dx": m.get("dx", "NA"),
            "inflamed": m.get("inflamed", "NA"),
            "n_spots": m.get("n_spots", "NA"),
            "annotation": r["annotation"],
            "p_cauchy": float(r["p_cauchy"]),
            "p_median": float(r["p_median"]),
            "source_file": str(p)
        })

long = pd.DataFrame(rows)
long.to_csv(outdir / "SCP2959_CD_all_cluster_cauchy_long.tsv", sep="\t", index=False)

def acat(ps):
    vals = []
    for p in ps:
        if pd.isna(p):
            continue
        p = min(max(float(p), 1e-15), 1 - 1e-15)
        vals.append(math.tan((0.5 - p) * math.pi))
    if not vals:
        return float("nan")
    t = sum(vals) / len(vals)
    return 0.5 - math.atan(t) / math.pi

agg_rows = []
for group_name, sub in long.groupby("annotation"):
    for subset_name, sub2 in [
        ("all_samples", sub),
        ("fibrotic_only", sub[sub["dx"] == "Fibrotic"]),
        ("adjacent_only", sub[sub["dx"] == "Adjacent"]),
        ("inflamed_Y_only", sub[sub["inflamed"] == "Y"]),
        ("noninflamed_N_only", sub[sub["inflamed"] == "N"]),
    ]:
        if len(sub2) == 0:
            continue
        agg_rows.append({
            "annotation": group_name,
            "subset": subset_name,
            "n_samples": sub2["sample"].nunique(),
            "min_p": sub2["p_cauchy"].min(),
            "median_p": sub2["p_cauchy"].median(),
            "acat_p": acat(sub2["p_cauchy"].tolist())
        })

agg = pd.DataFrame(agg_rows)
agg = agg.sort_values(["subset", "acat_p"])
agg.to_csv(outdir / "SCP2959_CD_all_cluster_cauchy_acat_summary.tsv", sep="\t", index=False)

print("long:", outdir / "SCP2959_CD_all_cluster_cauchy_long.tsv", long.shape)
print("agg:", outdir / "SCP2959_CD_all_cluster_cauchy_acat_summary.tsv", agg.shape)
print(agg.head(30).to_string(index=False))
PY

echo
echo "===== batch finished ====="
date
echo "MAIN_LOG=$MAIN_LOG"
