#!/bin/bash
# Usage: ./submit.sh [sample ...]   (인자 없으면 inputdata.dat 전체)

cd "$(dirname "$0")" || exit 1

while read -r name data <&3
do
	[[ -z "$name" || "$name" == \#* ]] && continue
	if (( $# > 0 )) && [[ ! " $* " == *" $name "* ]]; then continue; fi

	echo "$name"
	mkdir -p "crab/$name"
	sed -e "s/test_1/$name/g" -e "s?dataset?$data?g" \
	    submit_crab.py > "./crab/$name/submit_crab.py"
	cp runMergedLeptonNtuplizer_data2024_cfg.py "./crab/$name"
	(
		cd "./crab/$name" || exit 1
		crab submit submit_crab.py
	)
done 3< inputdata.dat
