#!/usr/bin/env bash
set -euo pipefail

LOG="/home/asset/IBD/adult_gsmap_official_run/00_logs/00_setup_gsmap_env_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1

echo "===== setup clean gsMap environment ====="
date

source "$(conda info --base)/etc/profile.d/conda.sh"

# 如果环境已存在，conda 会自动跳过创建
conda create -y -n gsmap_adult_310 python=3.10
conda activate gsmap_adult_310

python -m pip install --upgrade pip

# 官方推荐 pip install gsMap
pip install gsMap anndata scanpy pandas numpy scipy h5py matplotlib

echo
echo "===== gsmap version/help ====="
which gsmap
gsmap -v || true
gsmap --help | head -80

echo
echo "===== python package check ====="
python - <<'PY'
import gsMap, anndata, scanpy, pandas, scipy  # 修复此处：改成大写的 M
print("gsMap:", gsMap.__file__)               # 修复此处
print("anndata:", anndata.__version__)
print("scanpy:", scanpy.__version__)
PY

echo "LOG=$LOG"
