#!/usr/bin/env python3
"""Merged-ID transfer factor TF = N(CR, ID pass) / N(CR, ID fail), validated in SB:
predicted SB pass = N(SB, ID fail) x TF, compared with observed SB pass. No Rpt cut.

python3 common/tf_closure.py semiMerged3Mu [--tag noDR]          (LCG_104, from test/mergedMuAna)
Writes <channel>/tables/tf_closure_<tag>.txt. Done separately for data, total MC, MC without W+jets and
each MC process (MC scaled by xsec x lumi / sumGenWeights). Errors: statistical only
(data Poisson, MC sum of w^2); pass and fail are disjoint, so err^2(fail) = err^2(all) - err^2(pass).
"""
import argparse
import ctypes
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import plotting  # noqa: E402

VAR = "pairDRWide"   # one entry per event; integral includes under/overflow


def count(h):
    if h is None:
        return 0., 0.
    err = ctypes.c_double(0.)
    v = h.IntegralAndError(0, h.GetNbinsX() + 1, err)
    return v, err.value


def ratio(a, ae, b, be):
    if a <= 0 or b <= 0:
        return float("nan"), float("nan")
    r = a / b
    return r, r * math.hypot(ae / a, be / b)


def regions(get):
    out = {}
    for r in ("CR", "SB"):
        (n, ne), (p, pe) = count(get(f"{r}_{VAR}")), count(get(f"{r}_ID_{VAR}"))
        out[r] = (p, pe, n - p, math.sqrt(max(ne ** 2 - pe ** 2, 0.)))
    return out


def row(label, get):
    reg = regions(get)
    cp, cpe, cf, cfe = reg["CR"]
    sp, spe, sf, sfe = reg["SB"]
    tf, tfe = ratio(cp, cpe, cf, cfe)
    pred = sf * tf
    prede = pred * math.hypot(sfe / sf, tfe / tf) if sf > 0 and tf > 0 else float("nan")
    tfsb, tfsbe = ratio(sp, spe, sf, sfe)
    clos, close = ratio(sp, spe, pred, prede)
    return (f"{label:16s}{cp:8.2f}{cf:8.2f}{tf:7.3f}+-{tfe:5.3f} |{sp:8.2f}{sf:8.2f}{tfsb:7.3f}+-{tfsbe:5.3f} |"
            f"{pred:8.2f}+-{prede:6.2f}{sp:8.2f}+-{spe:5.2f}{clos:7.2f}+-{close:4.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("channel", help="channel directory, e.g. semiMerged3Mu")
    ap.add_argument("--tag", default="noDR")
    ap.add_argument("--indir", default=None, help="merged outputs (default <channel>/condor/out)")
    args = ap.parse_args()
    chdir = os.path.join(HERE, "..", args.channel)
    inp = plotting.Inputs(args.indir or os.path.join(chdir, "condor", "out"))
    procs = inp.mc_processes()

    def mc_get(skip=()):
        def get(name):
            tot = None
            for label, _c, parts in procs:
                if label in skip:
                    continue
                h = inp.summed(parts, name)
                if h is None:
                    continue
                if tot is None:
                    tot = h.Clone(f"tot_{name}_{len(skip)}")
                else:
                    tot.Add(h)
            return tot
        return get

    lines = [f"{args.channel} ({args.tag}): TF = CR pass / CR fail; SB pass predicted = SB fail x TF (no Rpt cut)",
             f"{'sample':16s}{'CRpass':>8s}{'CRfail':>8s}{'TF(CR)':>14s} |{'SBpass':>8s}{'SBfail':>8s}"
             f"{'TF(SB)':>14s} |{'pred SBpass':>16s}{'obs SBpass':>15s}{'obs/pred':>12s}",
             row("data", inp.data),
             row("MC total", mc_get()),
             row("MC no W+jets", mc_get(("W+jets",))),
             "  per MC process:"]
    for label, _c, parts in procs:
        lines.append(row(f"  {label}", lambda name, parts=parts: inp.summed(parts, name)))
    text = "\n".join(lines) + "\n"
    out = os.path.join(chdir, "tables", f"tf_closure_{args.tag}.txt")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        f.write(text)
    print(text + f"written: {os.path.relpath(out, os.path.join(HERE, '..'))}")


if __name__ == "__main__":
    main()
