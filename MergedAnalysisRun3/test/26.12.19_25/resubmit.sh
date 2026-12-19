#!/bin/bash
# Usage: ./resubmit.sh [sample ...] [-- extra crab options]   (인자 없으면 inputdata.dat 전체)

cd "$(dirname "$0")" || exit 1

samples=()
while (( $# > 0 )) && [[ "$1" != "--" ]]; do samples+=("$1"); shift; done
[[ "$1" == "--" ]] && shift

while read -r name data <&3
do
	[[ -z "$name" || "$name" == \#* ]] && continue
	if (( ${#samples[@]} > 0 )) && [[ ! " ${samples[*]} " == *" $name "* ]]; then continue; fi

	echo "$name"
	crab resubmit -d "crab/$name/crab_projects/crab_mergedLepton_$name" "$@" --maxmemory 5000
done 3< inputdata.dat
