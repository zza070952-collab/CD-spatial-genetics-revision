#!/usr/bin/env bash
set -uo pipefail

MAIN_LOG="/home/asset/IBD/adult_gsmap_official_run/00_logs/07_SCP2959_all_region_batch_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$MAIN_LOG") 2>&1

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate gsmap_adult_310

BASE="/home/asset/IBD/adult_gsmap_official_run"
H5AD_DIR="$BASE/03_input_h5ad/SCP2959_all"
RESOURCE="$BASE/02_resource/gsMap_resource"
SUMSTATS="$BASE/04_sumstats/CD.sumstats.gz"
WORKDIR="$BASE/05_workdir/SCP2959_CD_all_region"
OUT_SUMMARY="$BASE/06_results/SCP2959_CD_all_region"

mkdir -p "$WORKDIR" "$OUT_SUMMARY" "$BASE/00_logs"

echo "===== SCP2959 all-sample adult CD gsMap REGION batch ====="
date
echo "MAIN_LOG=$MAIN_LOG"
echo "H5AD_DIR=$H5AD_DIR"
echo "WORKDIR=$WORKDIR"

echo
echo "===== wait for sample summary from cluster-prep job ====="
while [ ! -f "$H5AD_DIR/SCP2959_sample_summary.tsv" ]; do
  echo "Waiting for $H5AD_DIR/SCP2959_sample_summary.tsv ..."
  sleep 60
done

echo "Found sample summary:"
cat "$H5AD_DIR/SCP2959_sample_summary.tsv"

SAMPLES=$(awk 'NR>1 {print $1}' "$H5AD_DIR/SCP2959_sample_summary.tsv")

echo
echo "===== run gsMap quick_mode, annotation=region, sequentially ====="

for SAMPLE in $SAMPLES; do
  H5AD="$H5AD_DIR/$SAMPLE/$SAMPLE.h5ad"
  CAUCHY="$WORKDIR/$SAMPLE/cauchy_combination/${SAMPLE}_CD.Cauchy.csv.gz"
  SAMPLE_LOG="$BASE/00_logs/07_gsmap_region_${SAMPLE}_$(date +%Y%m%d_%H%M%S).log"

  echo
  echo "===== REGION SAMPLE: $SAMPLE ====="
  date

  # 等待 cluster batch 那边生成 h5ad
  WAIT_MIN=0
  while [ ! -f "$H5AD" ]; do
    echo "Waiting for h5ad: $H5AD ; waited ${WAIT_MIN} min"
    sleep 60
    WAIT_MIN=$((WAIT_MIN + 1))
    if [ "$WAIT_MIN" -gt 180 ]; then
      echo "ERROR: waited >180 min for $H5AD, skip $SAMPLE"
      break
    fi
  done

  if [ ! -f "$H5AD" ]; then
    echo "Missing h5ad after waiting: $H5AD ; skip"
    continue
  fi

  if [ -f "$CAUCHY" ]; then
    echo "Already done: $CAUCHY ; skip"
    continue
  fi

  echo "Run gsMap region for $SAMPLE"
  echo "Sample log: $SAMPLE_LOG"

  gsmap quick_mode \
    --workdir "$WORKDIR" \
    --sample_name "$SAMPLE" \
    --gsMap_resource_dir "$RESOURCE" \
    --hdf5_path "$H5AD" \
    --annotation "region" \
    --data_layer "counts" \
    --sumstats_file "$SUMSTATS" \
    --trait_name "CD" \
    --max_processes 12 \
    > "$SAMPLE_LOG" 2>&1

  STATUS=$?
  echo "Sample $SAMPLE finished with status=$STATUS"

  if [ "$STATUS" -ne 0 ]; then
    echo "WARNING: sample failed: $SAMPLE"
  fi
done

echo
echo "===== collect all REGION Cauchy results ====="

python - <<'PY'
from pathlib import Path
import pandas as pd
import math

base = Path("/home/asset/IBD/adult_gsmap_official_run")
summary_path = base / "03_input_h5ad/SCP2959_all/SCP2959_sample_summary.tsv"
workdir = base / "05_workdir/SCP2959_CD_all_region"
outdir = base / "06_results/SCP2959_CD_all_region"
outdir.mkdir(parents=True, exist_ok=True)

summary = pd.read_csv(summary_path, sep="\t")
meta = summary.set_index("sample").to_dict("index")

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
long_path = outdir / "SCP2959_CD_all_region_cauchy_long.tsv"
long.to_csv(long_path, sep="\t", index=False)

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
if len(long) > 0:
    for anno, sub in long.groupby("annotation"):
        subsets = [
            ("all_samples", sub),
            ("fibrotic_only", sub[sub["dx"] == "Fibrotic"]),
            ("adjacent_only", sub[sub["dx"] == "Adjacent"]),
            ("inflamed_Y_only", sub[sub["inflamed"] == "Y"]),
            ("noninflamed_N_only", sub[sub["inflamed"] == "N"]),
        ]
        for subset_name, sub2 in subsets:
            if len(sub2) == 0:
                continue
            agg_rows.append({
                "annotation": anno,
                "subset": subset_name,
                "n_samples": sub2["sample"].nunique(),
                "min_p": sub2["p_cauchy"].min(),
                "median_p": sub2["p_cauchy"].median(),
                "acat_p": acat(sub2["p_cauchy"].tolist())
            })

agg = pd.DataFrame(agg_rows)
if len(agg) > 0:
    agg = agg.sort_values(["subset", "acat_p"])

agg_path = outdir / "SCP2959_CD_all_region_cauchy_acat_summary.tsv"
agg.to_csv(agg_path, sep="\t", index=False)

print("long:", long_path, long.shape)
print("agg:", agg_path, agg.shape)
if len(agg) > 0:
    print(agg.head(50).to_string(index=False))
PY

echo
echo "===== REGION batch finished ====="
date
echo "MAIN_LOG=$MAIN_LOG"
