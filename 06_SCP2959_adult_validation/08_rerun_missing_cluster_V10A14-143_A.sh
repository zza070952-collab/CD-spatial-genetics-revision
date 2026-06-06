#!/usr/bin/env bash
set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate gsmap_adult_310

SAMPLE="V10A14-143_A"

gsmap quick_mode \
  --workdir /home/asset/IBD/adult_gsmap_official_run/05_workdir/SCP2959_CD_all_cluster \
  --sample_name "$SAMPLE" \
  --gsMap_resource_dir /home/asset/IBD/adult_gsmap_official_run/02_resource/gsMap_resource \
  --hdf5_path /home/asset/IBD/adult_gsmap_official_run/03_input_h5ad/SCP2959_all/$SAMPLE/$SAMPLE.h5ad \
  --annotation "cluster" \
  --data_layer "counts" \
  --sumstats_file /home/asset/IBD/adult_gsmap_official_run/04_sumstats/CD.sumstats.gz \
  --trait_name "CD" \
  --max_processes 16
