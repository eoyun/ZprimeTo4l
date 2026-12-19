#!/bin/bash
# Condor executable shared by all channels: analyze.py (the channel's, transferred) over one chunk.
# Arguments are read into JOB_* names: LCG setup.sh overwrites a shell variable called "dataset".
set -e
JOB_DATASET="$1"; JOB_CHUNK="$2"
source /cvmfs/sft.cern.ch/lcg/views/LCG_104/x86_64-el9-gcc11-opt/setup.sh
python3 analyze.py --dataset "$JOB_DATASET" --input "${JOB_CHUNK}.txt" --out "${JOB_CHUNK}.root"
