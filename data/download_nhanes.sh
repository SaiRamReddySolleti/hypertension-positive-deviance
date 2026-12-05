#!/bin/bash
# Downloads the 18 public-use NHANES files this analysis reads, from the National Center for
# Health Statistics, into data/NHANES_2017_2018/xpt and data/NHANES_2021_2023/xpt.
# Usage (from anywhere):  bash data/download_nhanes.sh
set -euo pipefail
cd "$(dirname "$0")"
BASE="https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public"
FILES="DEMO BPXO BPQ BMX DR1TOT DR2TOT ALQ PAQ SMQ"

fetch() {  # cycle-year  suffix  folder
  mkdir -p "$3/xpt"
  for f in $FILES; do
    out="$3/xpt/${f}_$2.xpt"
    if [ -s "$out" ]; then echo "  have  $out"; continue; fi
    echo "  get   $out"
    curl -fsSL --retry 3 -o "$out" "$BASE/$1/DataFiles/${f}_$2.xpt"
  done
}

echo "NHANES 2017-2018 (suffix J)";            fetch 2017 J NHANES_2017_2018
echo "NHANES August 2021-August 2023 (suffix L)"; fetch 2021 L NHANES_2021_2023
echo "Done: $(ls NHANES_*/xpt/*.xpt | wc -l | tr -d ' ') files."
