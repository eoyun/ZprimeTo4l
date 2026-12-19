#!/bin/bash
# GenXSecAnalyzer on the nominal dataset of every background group (inputdataMC.dat) -> logs/<name>.log, summary.txt
# Needs a grid proxy (voms-proxy-init -voms cms). Usage: ./run_all.sh [maxFiles] [maxEvents]
cd "$(dirname "$0")" || exit 1
NF=${1:-2}; NE=${2:-50000}
DAT=../../../26.11.26_22preEE/inputdataMC.dat
NAMES="${NAMES:-ZZ WZ WW DY_Jets W_Jets TT_LL TT_semiL TW TbarW TW_semi TbarW_semi TBbar-t-channel TbarB-t-channel TBbar-s-channel TbarB-s-channel}"
mkdir -p logs
PROXY=$(voms-proxy-info -path)
for n in $NAMES; do
  ds=$(awk -v n="$n" '$1==n{print $2}' $DAT)
  cmssw-el8 --command-to-run "cd /u/user/eoyun/4l/25.10.20/CMSSW_13_0_13/src && eval \$(scram runtime -sh) && cd $PWD && X509_USER_PROXY=$PROXY cmsRun genxsec_cfg.py dataset=$ds maxFiles=$NF maxEvents=$NE" > logs/$n.log 2>&1 &
  while [ "$(jobs -r | wc -l)" -ge 4 ]; do sleep 10; done
done
wait
for n in $NAMES; do
  printf "%-18s %s\n" "$n" "$(grep 'After filter: final cross section' logs/$n.log | sed 's/.*= //')"
done | tee -a summary.txt
