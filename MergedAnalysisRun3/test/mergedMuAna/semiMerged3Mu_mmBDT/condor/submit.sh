#!/bin/bash
# Fresh submission of this channel: clears out/ and logs/, creates out/<dataset>/, condor_submit.
# Usage: ./submit.sh [2022preEE|2024|2025]   merged-muon ID model year (default: $MERGED_YEAR, else 2024)
cd "$(dirname "$0")" || exit 1
year="${1:-${MERGED_YEAR:-2024}}"
model="../../../../data/${year}_MergedMuon.json"
[[ -f "$model" ]] || { echo "no merged-muon ID model for year $year: $model"; exit 1; }
rm -rf out logs && mkdir -p logs
for ds in $(awk '{print $1}' ../../common/condor/jobs.txt | sort -u); do mkdir -p "out/$ds"; done
condor_submit year="$year" submit.sub
