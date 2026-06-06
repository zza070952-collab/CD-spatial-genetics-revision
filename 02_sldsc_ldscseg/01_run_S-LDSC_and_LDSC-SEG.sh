#!/usr/bin/env bash
set -euo pipefail

# Reproducible command wrapper for S-LDSC baseline annotation analysis
# and LDSC-SEG tissue/cell-context enrichment.
#
# Update paths before running.

LDSC_DIR="/path/to/ldsc"
SUMSTATS="/path/to/CD.sumstats.gz"
BASELINE="/path/to/baselineLD."
WEIGHTS="/path/to/weights_hm3_no_hla/weights."
FRQ="/path/to/1000G_Phase3_frq/1000G.EUR.QC."
OUTDIR="02_sldsc_ldscseg/output"
mkdir -p "${OUTDIR}"

python "${LDSC_DIR}/ldsc.py" \
  --h2 "${SUMSTATS}" \
  --ref-ld-chr "${BASELINE}" \
  --w-ld-chr "${WEIGHTS}" \
  --overlap-annot \
  --frqfile-chr "${FRQ}" \
  --out "${OUTDIR}/CD_baselineLD"

# LDSC-SEG example. Replace SEG_REF with the GTEx/tissue-specific LD-score prefix.
SEG_REF="/path/to/Multi_tissue_gene_expr_1000Gv3_ldscores/Franke."
SEG_CONTROL="/path/to/Multi_tissue_gene_expr_1000Gv3_ldscores/Franke.control."

python "${LDSC_DIR}/ldsc.py" \
  --h2 "${SUMSTATS}" \
  --ref-ld-chr "${SEG_REF},${SEG_CONTROL}" \
  --w-ld-chr "${WEIGHTS}" \
  --overlap-annot \
  --frqfile-chr "${FRQ}" \
  --out "${OUTDIR}/CD_LDSC_SEG"
