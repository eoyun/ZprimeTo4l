#!/usr/bin/env python3
"""Merged-ID pass/fail ratio vs merged-muon pT, eta, phi in CR and SB (data; MC without W+jets).

python3 common/ff_vs_mm.py semiMerged3Mu [--tag noDR] [--indir DIR]          (LCG_104, from test/mergedMuAna)
Writes <channel>/tables/ff_vs_mm_<tag>.txt: per bin, pass/fail counts and ratio with Poisson (data) or
sum-of-w^2 (MC) errors, plus a chi2/ndf of each region's ratio against its own flat average
(large chi2 = the ratio depends on that variable). Used to choose the fake-factor binning variable.
"""
import argparse
import array
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import plotting  # noqa: E402

BINS = {"MM_pt": [50, 70, 100, 150, 1000],
        "MM_eta": [-2.5, -1.5, -0.8, 0, 0.8, 1.5, 2.5],
        "MM_phi": [-3.2, -1.6, 0, 1.6, 3.2]}


def counts(h, edges):
    r = h.Rebin(len(edges) - 1, h.GetName() + "_rb", array.array("d", edges))
    n = r.GetNbinsX()
    v = [r.GetBinContent(b) for b in range(1, n + 1)]
    e2 = [r.GetBinError(b) ** 2 for b in range(1, n + 1)]
    v[0] += r.GetBinContent(0)          # fold under/overflow
    e2[0] += r.GetBinError(0) ** 2
    v[-1] += r.GetBinContent(n + 1)
    e2[-1] += r.GetBinError(n + 1) ** 2
    return v, e2


def ratios(get, region, var, edges):
    a, ae2 = counts(get(f"{region}_{var}"), edges)
    p, pe2 = counts(get(f"{region}_ID_{var}"), edges)
    out = []
    for i in range(len(a)):
        f, fe2 = a[i] - p[i], max(ae2[i] - pe2[i], 0.)
        if p[i] > 0 and f > 0:
            r = p[i] / f
            out.append((p[i], f, r, r * math.sqrt(pe2[i] / p[i] ** 2 + fe2 / f ** 2)))
        else:
            out.append((p[i], f, None, None))
    return out


def flat_chi2(rows):
    pts = [(r, e) for _p, _f, r, e in rows if r is not None and e > 0]
    if len(pts) < 2:
        return None
    w = sum(1 / e ** 2 for _r, e in pts)
    mean = sum(r / e ** 2 for r, e in pts) / w
    return sum(((r - mean) / e) ** 2 for r, e in pts), len(pts) - 1, mean


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("channel")
    ap.add_argument("--tag", default="noDR")
    ap.add_argument("--indir", default=None, help="merged outputs (default <channel>/condor/out)")
    args = ap.parse_args()
    chdir = os.path.join(HERE, "..", args.channel)
    inp = plotting.Inputs(args.indir or os.path.join(chdir, "condor", "out"))
    procs = [parts for label, _c, parts in inp.mc_processes() if label != "W+jets"]

    def mc(name):
        tot = None
        for parts in procs:
            h = inp.summed(parts, name)
            if h is None:
                continue
            if tot is None:
                tot = h.Clone(f"mc_{name}")
            else:
                tot.Add(h)
        return tot

    lines = [f"{args.channel} ({args.tag}): merged-ID pass/fail vs merged-muon variable. "
             "chi2/ndf against a flat ratio (per region)."]
    for var, edges in BINS.items():
        lines.append(f"-- {var}")
        for label, get in (("data", inp.data), ("MC", mc)):
            for region in ("CR", "SB"):
                rows = ratios(get, region, var, edges)
                cells = []
                for i, (p, f, r, e) in enumerate(rows):
                    rng = f"[{edges[i]:g},{edges[i + 1]:g})"
                    cells.append(f"{rng} {p:.1f}/{f:.1f}=" + (f"{r:.2f}+-{e:.2f}" if r is not None else "-"))
                chi = flat_chi2(rows)
                tail = f"  | chi2/ndf {chi[0]:.1f}/{chi[1]} (mean {chi[2]:.2f})" if chi else ""
                lines.append(f"  {label:4s} {region}: " + "  ".join(cells) + tail)
    text = "\n".join(lines) + "\n"
    out = os.path.join(chdir, "tables", f"ff_vs_mm_{args.tag}.txt")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        f.write(text)
    print(text + f"written: {os.path.relpath(out, os.path.join(HERE, '..'))}")


if __name__ == "__main__":
    main()
