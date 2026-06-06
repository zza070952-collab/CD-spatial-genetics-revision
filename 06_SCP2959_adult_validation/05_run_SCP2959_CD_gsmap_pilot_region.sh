#!/usr/bin/env bash
set -euo pipefail

LOG="/home/asset/IBD/adult_gsmap_official_run/00_logs/05_run_SCP2959_CD_gsmap_pilot_region_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate gsmap_adult_310

RESOURCE="/home/asset/IBD/adult_gsmap_official_run/02_resource/gsMap_resource"
SUMSTATS="/home/asset/IBD/adult_gsmap_official_run/04_sumstats/CD.sumstats.gz"
SCP_DIR="/home/asset/IBD/adult_gsmap_official_run/03_input_h5ad/SCP2959"
PILOT_SAMPLE=$(cat "$SCP_DIR/PILOT_SAMPLE.txt")
H5AD="$SCP_DIR/$PILOT_SAMPLE/$PILOT_SAMPLE.h5ad"

WORKDIR="/home/asset/IBD/adult_gsmap_official_run/05_workdir/SCP2959_CD_pilot_region"

gsmap quick_mode \
  --workdir "$WORKDIR" \
  --sample_name "$PILOT_SAMPLE" \
  --gsMap_resource_dir "$RESOURCE" \
  --hdf5_path "$H5AD" \
  --annotation "region" \
  --data_layer "counts" \
  --sumstats_file "$SUMSTATS" \
  --trait_name "CD" \
  --max_processes 20

echo
echo "===== Cauchy region result ====="
zcat "$WORKDIR/$PILOT_SAMPLE/cauchy_combination/${PILOT_SAMPLE}_CD.Cauchy.csv.gz"

echo "LOG=$LOG"
