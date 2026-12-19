#!/bin/bash
# Fresh submission of this channel: clears out/ and logs/, creates out/<dataset>/, condor_submit.
cd "$(dirname "$0")" || exit 1
rm -rf out logs && mkdir -p logs
for ds in $(awk '{print $1}' ../../common/condor/jobs.txt | sort -u); do mkdir -p "out/$ds"; done
condor_submit submit.sub
