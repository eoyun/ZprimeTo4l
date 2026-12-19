#!/usr/bin/env python3
"""Plots for the semi-merged 2e1mu (2 resolved e + merged mu + MET) channel from condor/out/<dataset>.root.

python3 plot.py [--indir condor/out] [--outdir plots]       (LCG_104; unset DISPLAY)
Drawing / normalisation / tables: ../common/plotting.py. Lumi, xsec, signals: ../common/samples.yaml.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))

import analyze  # noqa: E402
import cuts  # noqa: E402
import plotting  # noqa: E402

if __name__ == "__main__":
    plotting.run(analyze, cuts, HERE)
