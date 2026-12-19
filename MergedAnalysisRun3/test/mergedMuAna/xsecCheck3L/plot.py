#!/usr/bin/env python3
"""Normalisation check plots and yield tables from condor/out/<dataset>.root.

python3 plot.py [--indir condor/out] [--outdir plots]       (LCG_104; unset DISPLAY)
plots/<channel>/<var>[_log].png: data vs stacked MC (xsec * lumi / sumGenWeights, no other correction).
plots/<channel>_CR: also M_4l < M4L_MAX (cuts.py). Tables: cutflow per channel with data/MC, final yield per data dataset. Lumi, xsec: ../common/samples.yaml.
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))

import analyze  # noqa: E402
import plotting  # noqa: E402
import samples  # noqa: E402

plotting.REBIN.update({"m3l": 2, "m4l": 2, "pt3l": 2})


def value(h, b):
    return h.GetBinContent(b) if h else 0.


def tables(inp, ch):
    name = f"{ch}_cutflow"
    procs = [(label, inp.summed(parts, name)) for label, _, parts in inp.mc_processes()]
    data = inp.data(name)
    ref = data or next((h for _, h in procs if h), None)
    if ref is None:
        print(f"{ch}: no input")
        return
    nb = ref.GetNbinsX()
    rows = [("data", data)] + procs
    print(f"\n== {ch}: cutflow (SR-like events removed for every sample)")
    print(f"{'stage':26s}" + "".join(f"{n:>11s}" for n, _ in rows) + f"{'total MC':>11s}{'data/MC':>9s}")
    for b in range(1, nb + 1):
        mc = sum(value(h, b) for _, h in procs)
        ratio = value(data, b) / mc if mc else 0.
        print(f"{ref.GetXaxis().GetBinLabel(b):26s}" + "".join(f"{value(h, b):11.4g}" for _, h in rows)
              + f"{mc:11.4g}{ratio:9.3f}")
    for b, what in ((nb - 1, "exact 3l"), (nb, "CR")):
        print(f"{what} yield per data dataset: " +
              ", ".join(f"{d} {value(inp.get(d, name), b):.0f}" for d in samples.DATA))
    srl = [(label, inp.summed(parts, f"{ch}_srLike")) for label, _, parts in inp.mc_processes()]
    print(f"SR-like MC removed by the blinding: {sum(value(h, 1) for _, h in srl):.4g} "
          f"(exact-3l MC {sum(value(h, nb - 1) for _, h in procs):.4g})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default=os.path.join(HERE, "condor", "out"))
    ap.add_argument("--outdir", default=os.path.join(HERE, "plots"))
    args = ap.parse_args()
    inp = plotting.Inputs(args.indir)
    for sel, vars_ in analyze.PLOT_VARS.items():
        for var in vars_:
            for logy in (False, True):
                plotting.draw(inp, sel, var, args.outdir, True, logy)
    print(f"lumi {samples.LUMI_PB / 1e3:.2f} fb^-1; MC = genWeight * xsec * lumi / sumGenWeights")
    for ch in analyze.CHANNELS:
        tables(inp, ch)


if __name__ == "__main__":
    main()
