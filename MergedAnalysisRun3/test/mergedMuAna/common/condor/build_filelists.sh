#!/bin/bash
# xrootd file lists for every dataset in ../samples.yaml, split into chunks -> jobs.txt.
# Shared by every channel (each channel's condor/submit.sh queues jobs.txt).
# Usage: ./build_filelists.sh [PROD_DIR] [FILES_PER_JOB]   (defaults ../../../26.11.26_22preEE 100)
# Uses xrdfs only (no /pnfs reads, see knu /pnfs NFS hangs).
set -u
cd "$(dirname "$0")" || exit 1
PROD="${1:-../../../26.11.26_22preEE}"
NPER="${2:-100}"
SRV=cluster142.knu.ac.kr
DATASETS=$(cd .. && python3 -c "import samples; print(' '.join(samples.all_datasets()))")
rm -rf filelists chunks; mkdir -p filelists chunks
: > jobs.txt
for ds in $DATASETS; do
  dataset=$(awk -v n="$ds" '$1 == n {print $2}' "$PROD/inputdata.dat" "$PROD/inputdataMC.dat")
  [ -n "$dataset" ] || { echo "WARN: $ds not in $PROD/inputdata*.dat"; continue; }
  primary=$(echo "$dataset" | cut -d/ -f2)
  ts=$(timeout 60 xrdfs $SRV ls "/store/user/yeo/$primary/mergedLepton_${ds}" 2>/dev/null | sort | tail -1)
  [ -n "$ts" ] || { echo "WARN: no output dir for $ds"; continue; }
  timeout 300 xrdfs $SRV ls -R "$ts" | grep -E '/Events_[0-9]+\.root$' | grep -v '/failed/' | sort -V \
    | sed "s#^#root://$SRV/#" > "filelists/$ds.txt"
  n=$(wc -l < "filelists/$ds.txt")
  [ "$n" -gt 0 ] || { echo "WARN: 0 files for $ds"; continue; }
  split -d -a 4 -l "$NPER" "filelists/$ds.txt" "chunks/${ds}_"
  for c in chunks/${ds}_????; do mv "$c" "$c.txt"; echo "$ds $(basename "$c")" >> jobs.txt; done
  printf "%-28s %6d files %4d jobs (%s)\n" "$ds" "$n" "$(ls chunks/${ds}_????.txt | wc -l)" "$(basename "$ts")"
done
echo "jobs: $(wc -l < jobs.txt)"
