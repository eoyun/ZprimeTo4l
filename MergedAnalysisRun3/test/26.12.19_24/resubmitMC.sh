#!/bin/bash
# Usage: ./resubmitMC.sh [-g v2|v4] [sample ...] [-- extra crab options]   (기본 GT v2, 인자 없으면 inputdataMC.dat 전체)

cd "$(dirname "$0")" || exit 1

gt=v2
if [[ "$1" == "-g" ]]; then gt="$2"; shift 2; fi
samples=()
while (( $# > 0 )) && [[ "$1" != "--" ]]; do samples+=("$1"); shift; done
[[ "$1" == "--" ]] && shift

while read -r name data <&3
do
	[[ -z "$name" || "$name" == \#* ]] && continue
	if (( ${#samples[@]} > 0 )) && [[ ! " ${samples[*]} " == *" $name "* ]]; then continue; fi

	tag="${name}_GT${gt}"
	echo "$tag"
	crab resubmit -d "crab/$tag/crab_projects/crab_mergedLepton_$tag" "$@" --maxmemory 5000
done 3< inputdataMC.dat
