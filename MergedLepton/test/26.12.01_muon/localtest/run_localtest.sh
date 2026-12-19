#!/bin/bash
# usage: ./run_localtest.sh <sample-label> [maxEvents]
#   sample-label : a name from ../inputdata2.dat (HToAA, read from the KNU SE)
#                  or ../inputdata.dat (DY/W, first file of the dataset via xrootd)
#   e.g. ./run_localtest.sh HToAATo4L_H250A0p4_24 1000
#        ./run_localtest.sh DYto2Mu_24 200
label=$1
nevt=${2:-500}
SE=/pnfs/knu.ac.kr/data/cms/store/user/yeo
cd "$(dirname "$0")"

if [ -z "$label" ]; then
	echo "usage: $0 <sample-label> [maxEvents]"; cut -f1 ../inputdata2.dat ../inputdata.dat; exit 1
fi

if [[ $label == HToAATo4L_* ]]; then
	point=${label#HToAATo4L_}; point=${point%_24}
	# first file whose dCache pool is ONLINE (UNAVAILABLE files hang cmsRun at open)
	f=""
	for c in $(find $SE/HToAATo4L_${point}_TuneCP5_13p6TeV-pythia8_v1/Run3Summer24_MiniAODv6 -name '*.root' | sort -V); do
		if grep -qx "ONLINE.*" "$(dirname $c)/.(get)($(basename $c))(locality)"; then f=$c; break; fi
	done
	[ -z "$f" ] && { echo "no ONLINE MiniAOD on SE for $label"; exit 1; }
	input=file:$f
else
	dataset=$(awk -v n=$label '$1==n {print $2}' ../inputdata.dat)
	[ -z "$dataset" ] && { echo "unknown label $label"; exit 1; }
	input=root://cms-xrd-global.cern.ch/$(dasgoclient -query="file dataset=$dataset" | head -1)
fi

echo "input : $input"
echo "events: $nevt"
cmsRun test_cfg.py inputFiles=$input maxEvents=$nevt outName=hists_Muon_${label}_test.root > cmsRun_${label}.log 2>&1
status=$?
grep -E "TrigReport Events total|Begin Fatal Exception" cmsRun_${label}.log
echo "exit=$status  log=cmsRun_${label}.log  out=hists_Muon_${label}_test.root"
exit $status
