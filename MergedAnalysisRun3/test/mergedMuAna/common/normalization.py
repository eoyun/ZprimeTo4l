#!/usr/bin/env python3
"""Write <channel>/tables/normalization_<tag>.txt (MC/signal scale factors, per-event weights, raw counts).

python3 common/normalization.py semiMerged3Mu [--tag noDR] [--indir DIR]          (LCG_104, from test/mergedMuAna)
Same table as plot.py writes at the end (plotting.normalization_table), without redrawing the plots.
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import plotting  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("channel")
    ap.add_argument("--tag", default="noDR")
    ap.add_argument("--indir", default=None, help="merged outputs (default <channel>/condor/out)")
    args = ap.parse_args()
    chdir = os.path.join(HERE, "..", args.channel)
    inp = plotting.Inputs(args.indir or os.path.join(chdir, "condor", "out"))
    plotting.normalization_table(inp, os.path.join(chdir, "tables", f"normalization_{args.tag}.txt"))


if __name__ == "__main__":
    main()
