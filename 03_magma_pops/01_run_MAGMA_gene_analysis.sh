#!/usr/bin/env bash
set -euo pipefail

# Reproducible wrapper for MAGMA gene-level association analysis.

MAGMA="/path/to/magma"
GWAS="/path/to/CD_formatted_for_ldsc_magma.tsv.gz"
GENE_LOC="/path/to/NCBI37.3.gene.loc"
BFILE="/path/to/1000G_EUR_Phase3_plink/1000G.EUR.QC"
OUTDIR="03_magma_pops/output"
mkdir -p "${OUTDIR}"

# Step 1: SNP-to-gene annotation
"${MAGMA}" \
  --annotate \
  --snp-loc "${GWAS}" \
  --gene-loc "${GENE_LOC}" \
  --out "${OUTDIR}/CD"

# Step 2: gene-level association
"${MAGMA}" \
  --bfile "${BFILE}" \
  --pval "${GWAS}" N=YOUR_SAMPLE_SIZE \
  --gene-annot "${OUTDIR}/CD.genes.annot" \
  --out "${OUTDIR}/CD"
