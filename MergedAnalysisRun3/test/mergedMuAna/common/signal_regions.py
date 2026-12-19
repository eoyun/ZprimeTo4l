#!/usr/bin/env python3
"""Signal yields after MET in SR/CR/SB x merged-ID pass/fail, from <channel>/condor/out/<dataset>.root.

python3 common/signal_regions.py semiMerged3Mu [--tag noDR]          (LCG_104, from test/mergedMuAna)
Writes <channel>/tables/signal_regions_<tag>.txt and prints it. Yield: sigma = 1 fb x LUMI_PB (samples.yaml);
[%] = fraction of all signal events after MET. Regions: |dphi(MM, MET)| < SR_DPHI_MAX (SR), < CR_DPHI_MAX (CR),
else SB (cuts.py of the channel); pass = merged-ID BDT > MERGED_ID_WP.
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import plotting  # noqa: E402
import samples  # noqa: E402

VAR = "pairDRWide"   # one entry per event; integral includes under/overflow


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("channel", help="channel directory, e.g. semiMerged3Mu")
    ap.add_argument("--tag", default="noDR")
    ap.add_argument("--indir", default=None, help="merged outputs (default <channel>/condor/out)")
    args = ap.parse_args()
    chdir = os.path.join(HERE, "..", args.channel)
    inp = plotting.Inputs(args.indir or os.path.join(chdir, "condor", "out"))

    def n(ds, sel):
        h = inp.signal(ds, f"{sel}_{VAR}")
        return h.Integral(0, h.GetNbinsX() + 1) if h else 0.

    lines = [f"{args.channel}: signal yield after MET (sigma = 1 fb, {samples.LUMI_PB / 1e3:.2f} fb^-1); "
             "[%] = fraction of all events after MET",
             f"{'signal':10s}{'after MET':>10s} |" + "".join(
                 f"{r + ' ' + p:>15s}" for r in ("SR", "CR", "SB") for p in ("pass", "fail"))]
    for ds in samples.SIGNALS:
        tot = n(ds, "metAll")
        cells = []
        for r in ("SR", "CR", "SB"):
            a, p = n(ds, r), n(ds, f"{r}_ID")
            cells += [f"{v:.4f}({100 * v / tot if tot else 0:4.1f}%)" for v in (p, a - p)]
        name = ds.replace("HToAATo4L_", "").replace("_22", "")
        lines.append(f"{name:10s}{tot:10.4f} |" + "".join(f"{c:>15s}" for c in cells))
    text = "\n".join(lines) + "\n"
    out = os.path.join(chdir, "tables", f"signal_regions_{args.tag}.txt")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        f.write(text)
    print(text + f"written: {os.path.relpath(out, os.path.join(HERE, '..'))}")


if __name__ == "__main__":
    main()
