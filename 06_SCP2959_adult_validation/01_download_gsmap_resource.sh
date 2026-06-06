#!/usr/bin/env bash
set -euo pipefail

LOG="/home/asset/IBD/adult_gsmap_official_run/00_logs/01_download_gsmap_resource_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG") 2>&1

echo "===== download official gsMap resource ====="
date

cd /home/asset/IBD/adult_gsmap_official_run/02_resource

wget -c https://yanglab.westlake.edu.cn/data/gsMap/gsMap_resource.tar.gz

tar -xzf gsMap_resource.tar.gz

echo
echo "===== resource structure ====="
find gsMap_resource -maxdepth 3 -type d | sort | head -100
find gsMap_resource -maxdepth 3 -type f | sort | head -100

echo
echo "===== size ====="
du -sh gsMap_resource gsMap_resource.tar.gz

echo "LOG=$LOG"
