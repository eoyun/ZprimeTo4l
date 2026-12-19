#!/bin/bash
# hadd chunk outputs into <channel>/condor/out/<dataset>.root; refuses if any chunk of jobs.txt is missing.
# Usage: ../../common/condor/merge.sh   (run from a channel's condor/ directory, or pass it as $1)
OUT="$(cd "${1:-.}" && pwd)/out"
JOBS="$(cd "$(dirname "$0")" && pwd)/jobs.txt"
source /cvmfs/sft.cern.ch/lcg/views/LCG_104/x86_64-el9-gcc11-opt/setup.sh
set -u   # after setup.sh, which uses unset variables
status=0
for ds in $(awk '{print $1}' "$JOBS" | sort -u); do
  expected=$(awk -v d="$ds" '$1 == d' "$JOBS" | wc -l)
  found=$(ls "$OUT/$ds"/*.root 2>/dev/null | wc -l)
  if [ "$found" -ne "$expected" ]; then
    echo "MISSING: $ds $found/$expected chunks"; status=1; continue
  fi
  hadd -f -k "$OUT/$ds.root" "$OUT/$ds"/*.root > /dev/null && echo "merged $ds ($found)"
done
exit $status
