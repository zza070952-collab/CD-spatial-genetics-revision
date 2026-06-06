#!/usr/bin/env bash
set -euo pipefail

LOG="/home/asset/IBD/adult_gsmap_official_run/00_logs/03_prepare_CD_sumstats_v2_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate gsmap_adult_310

RAW="/home/asset/IBD/CD_Loya_2025_EUR.tsv.gz"
EXISTING="/home/asset/IBD/CD_Loya_2025_EUR.sumstats.gz"
OUTDIR="/home/asset/IBD/adult_gsmap_official_run/04_sumstats"
OUT="$OUTDIR/CD.sumstats.gz"

mkdir -p "$OUTDIR"

echo "===== prepare CD sumstats for gsMap ====="
date
echo "RAW=$RAW"
echo "EXISTING=$EXISTING"
echo "OUT=$OUT"

if [ -f "$EXISTING" ]; then
  echo
  echo "===== inspect existing formatted sumstats ====="
  zcat "$EXISTING" | head -5 || true
  HEADER=$(zcat "$EXISTING" | head -1 || true)
  if echo "$HEADER" | tr '\t' '\n' | grep -qx "SNP" && \
     echo "$HEADER" | tr '\t' '\n' | grep -qx "Z" && \
     echo "$HEADER" | tr '\t' '\n' | grep -qx "N"; then
    echo "Existing file appears gsMap-compatible. Copying to $OUT"
    cp "$EXISTING" "$OUT"
  else
    echo "Existing file does not look gsMap-compatible. Rebuilding from RAW."
  fi
fi

if [ ! -f "$OUT" ]; then
  echo
  echo "===== build SNP A1 A2 Z N from raw Loya 2025 CD GWAS ====="
  python - <<'PY'
import gzip
import math
from pathlib import Path

raw = Path("/home/asset/IBD/CD_Loya_2025_EUR.tsv.gz")
out = Path("/home/asset/IBD/adult_gsmap_official_run/04_sumstats/CD.sumstats.gz")

n_total = 0
n_written = 0
n_skip_no_rsid = 0
n_skip_indel = 0
n_skip_bad = 0

with gzip.open(raw, "rt") as fin, gzip.open(out, "wt") as fout:
    header = fin.readline().rstrip("\n").split("\t")
    idx = {c:i for i,c in enumerate(header)}

    required = [
        "effect_allele", "other_allele", "beta",
        "standard_error", "rs_id", "n"
    ]
    for c in required:
        if c not in idx:
            raise ValueError(f"Missing column: {c}")

    fout.write("SNP\tA1\tA2\tZ\tN\n")

    for line in fin:
        n_total += 1
        parts = line.rstrip("\n").split("\t")
        try:
            rsid = parts[idx["rs_id"]]
            a1 = parts[idx["effect_allele"]].upper()
            a2 = parts[idx["other_allele"]].upper()
            beta = float(parts[idx["beta"]])
            se = float(parts[idx["standard_error"]])
            n = parts[idx["n"]]

            if rsid == "NA" or not rsid.startswith("rs"):
                n_skip_no_rsid += 1
                continue
            if len(a1) != 1 or len(a2) != 1 or a1 not in "ACGT" or a2 not in "ACGT":
                n_skip_indel += 1
                continue
            if se <= 0 or not math.isfinite(beta) or not math.isfinite(se):
                n_skip_bad += 1
                continue

            z = beta / se
            fout.write(f"{rsid}\t{a1}\t{a2}\t{z:.8g}\t{n}\n")
            n_written += 1
        except Exception:
            n_skip_bad += 1
            continue

print("n_total", n_total)
print("n_written", n_written)
print("n_skip_no_rsid", n_skip_no_rsid)
print("n_skip_indel", n_skip_indel)
print("n_skip_bad", n_skip_bad)
print("out", out)
PY
fi

echo
echo "===== final CD.sumstats.gz ====="
ls -lh "$OUT"
zcat "$OUT" | head -5
echo
echo "n_lines:"
zcat "$OUT" | wc -l

echo "LOG=$LOG"
