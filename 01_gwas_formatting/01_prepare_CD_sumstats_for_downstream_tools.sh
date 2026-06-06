#!/usr/bin/env bash
set -euo pipefail

# Reproducible wrapper for formatting Crohn's disease GWAS summary statistics
# for LDSC, MAGMA, PoPS and gsMap.
#
# Update the paths below before running.

RAW_GWAS="/path/to/CD_GWAS_raw.tsv.gz"
OUTDIR="01_gwas_formatting/output"
mkdir -p "${OUTDIR}"

# Expected raw columns include chromosome, position, effect allele, other allele,
# beta, standard error, P value, rsID and sample size. Modify awk/python parsing
# if the input column names differ.

python - <<'PY'
import pandas as pd
import gzip
import os

raw = os.environ.get("RAW_GWAS", "/path/to/CD_GWAS_raw.tsv.gz")
outdir = os.environ.get("OUTDIR", "01_gwas_formatting/output")
os.makedirs(outdir, exist_ok=True)

df = pd.read_csv(raw, sep="\t", compression="gzip")

# Map common column names. Edit as needed.
rename = {}
for c in df.columns:
    lc = c.lower()
    if lc in ["snp", "rsid", "rs_id", "variant_id"]:
        rename[c] = "SNP"
    elif lc in ["a1", "effect_allele", "ea"]:
        rename[c] = "A1"
    elif lc in ["a2", "other_allele", "nea"]:
        rename[c] = "A2"
    elif lc in ["beta", "b"]:
        rename[c] = "BETA"
    elif lc in ["se", "stderr", "standard_error"]:
        rename[c] = "SE"
    elif lc in ["p", "pval", "p_value", "pvalue"]:
        rename[c] = "P"
    elif lc in ["n", "samplesize", "sample_size"]:
        rename[c] = "N"

df = df.rename(columns=rename)

required = ["SNP", "A1", "A2", "BETA", "SE", "P", "N"]
missing = [c for c in required if c not in df.columns]
if missing:
    raise ValueError(f"Missing required columns after renaming: {missing}")

df = df[required].copy()
df = df[df["SNP"].astype(str).str.startswith("rs")]
df = df[df["A1"].isin(list("ACGT")) & df["A2"].isin(list("ACGT"))]
df["Z"] = df["BETA"] / df["SE"]

# LDSC/MAGMA style table
df.to_csv(f"{outdir}/CD_formatted_for_ldsc_magma.tsv.gz", sep="\t", index=False, compression="gzip")

# gsMap quick-mode trait input
df[["SNP","A1","A2","Z","N"]].to_csv(f"{outdir}/CD.sumstats.gz", sep="\t", index=False, compression="gzip")
PY
