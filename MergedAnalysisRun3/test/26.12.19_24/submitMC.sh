#!/bin/bash
# Usage: ./submitMC.sh [-g v2|v4] [sample ...]   (기본 GT v2, 샘플 인자 없으면 inputdataMC.dat 전체)
#   -g v2 : runMergedLeptonNtuplizer_MC2024_GTv2_cfg.py (150X_mcRun3_2024_realistic_v2, MiniAODv6 production GT)
#   -g v4 : runMergedLeptonNtuplizer_MC2024_GTv4_cfg.py (150X_mcRun3_2024_realistic_v4)
# task 이름/디렉토리는 <sample>_GT<v2|v4> 이라 두 GT 를 동시에 돌려도 안 겹침.
# /USER (phys03) dataset 은 submitSig_crab.py, 나머지는 submitMC_crab.py.

cd "$(dirname "$0")" || exit 1

gt=v2
if [[ "$1" == "-g" ]]; then gt="$2"; shift 2; fi
pset="runMergedLeptonNtuplizer_MC2024_GT${gt}_cfg.py"
[[ -f "$pset" ]] || { echo "no $pset"; exit 1; }

while read -r name data <&3
do
	[[ -z "$name" || "$name" == \#* ]] && continue
	if (( $# > 0 )) && [[ ! " $* " == *" $name "* ]]; then continue; fi

	if [[ "$data" == */USER ]]; then submit_file="submitSig_crab.py"; else submit_file="submitMC_crab.py"; fi
	tag="${name}_GT${gt}"

	echo "$tag ($submit_file, $pset)"
	mkdir -p "crab/$tag"
	sed -e "s/test_1/$tag/g" -e "s?dataset?$data?g" -e "s?PSETNAME?$pset?g" \
	    "$submit_file" > "./crab/$tag/$submit_file"
	cp "$pset" "./crab/$tag"
	(
		cd "./crab/$tag" || exit 1
		crab submit "$submit_file"
	)
done 3< inputdataMC.dat
