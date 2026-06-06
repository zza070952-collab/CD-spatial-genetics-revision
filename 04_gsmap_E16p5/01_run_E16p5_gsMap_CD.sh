#!/usr/bin/env bash
set -euo pipefail

# Reproducible wrapper for E16.5 murine atlas gsMap analysis.
# Update paths before running.

GSMAP_ENV="gsmap_310"
RESOURCE="/path/to/gsMap_resource"
H5AD="/path/to/E16.5_E1S1.MOSTA.h5ad"
SUMSTATS="/path/to/CD.sumstats.gz"
OUTDIR="04_gsmap_E16p5/output/E16.5_E1S1_MOSTA_CD"
SAMPLE="E16.5_E1S1_MOSTA"
TRAIT="CD"

mkdir -p "${OUTDIR}"

# Example command structure. Adapt to the installed gsMap CLI in your environment.
# gsMap quick_mode \
#   --workdir "${OUTDIR}" \
#   --sample_name "${SAMPLE}" \
#   --h5ad "${H5AD}" \
#   --sumstats "${SUMSTATS}" \
#   --trait_name "${TRAIT}" \
#   --resource_dir "${RESOURCE}" \
#   --annotation organ

echo "Run gsMap using local gsMap installation and resource directory:"
echo "RESOURCE=${RESOURCE}"
echo "H5AD=${H5AD}"
echo "SUMSTATS=${SUMSTATS}"
echo "OUTDIR=${OUTDIR}"
