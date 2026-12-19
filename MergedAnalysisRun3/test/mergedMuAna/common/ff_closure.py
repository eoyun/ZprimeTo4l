#!/usr/bin/env python3
"""Merged-muon ID fake factor binned in |eta(MM)|, measured in data CR, applied event by event; closure in CR and SB.

python3 common/ff_closure.py semiMerged3Mu [--tag noDR] [--indir DIR]          (LCG_104, from test/mergedMuAna)
Needs the {CR,SB}_fail_eta<k>_* histograms (analysis with cuts.FF_ETA_EDGES): ID-fail events split by
|eta(MM)| bin k. Data only.
  FF_k        = N(CR, ID pass, k) / N(CR, ID fail, k)
  pred_R(x)   = sum_k FF_k x N(R, ID fail, k)(x)      R = CR (closure of the method in other variables), SB
Errors: Poisson on the fail counts, plus the FF_k errors (each FF_k independent, fully correlated across x).
Into <channel>/plots_<tag>/ff_closure/: ff_eta.png (FF vs |eta|), cr_<var>.png, sb_<var>.png.
Table: <channel>/tables/ff_closure_<tag>.txt.
"""
import argparse
import array
import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ROOT  # noqa: E402

import plotting  # noqa: E402
from tf_closure_plots import edges_for, header, hist  # noqa: E402


def counts(h, edges):
    """Per-bin counts of h on edges; overflow folded into the last bin, underflow into the first."""
    r = h.Rebin(len(edges) - 1, h.GetName() + "_rb", array.array("d", edges))
    n = r.GetNbinsX()
    v = [r.GetBinContent(b) for b in range(1, n + 1)]
    v[0] += r.GetBinContent(0)
    v[-1] += r.GetBinContent(n + 1)
    return v


def load_cuts(chdir):
    spec = importlib.util.spec_from_file_location("chcuts", os.path.join(chdir, "cuts.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def total(h):
    return h.Integral(0, h.GetNbinsX() + 1)


def draw_ff(channel, eta_edges, ff, outdir):
    h = hist("ff_eta", eta_edges, "|#eta| (merged #mu)")
    for k, (p, f, v, e) in enumerate(ff, 1):
        if v is not None:
            h.SetBinContent(k, v)
            h.SetBinError(k, e)
    c = ROOT.TCanvas("c", "", 700, 550)
    c.SetBottomMargin(0.12)
    h.SetMarkerStyle(20)
    h.SetLineColor(ROOT.kBlack)
    h.SetLineWidth(2)
    h.SetMinimum(0.)
    h.SetMaximum(max(h.GetBinContent(b) + h.GetBinError(b) for b in range(1, h.GetNbinsX() + 1)) * 1.4)
    h.GetYaxis().SetTitle("FF = CR ID pass / CR ID fail")
    h.Draw("e1")
    tex = header(channel, "merged-#mu ID fake factor (data, CR)")
    lab = ROOT.TLatex()
    lab.SetTextSize(0.03)
    for k, (p, f, v, e) in enumerate(ff, 1):
        lab.DrawLatex(h.GetXaxis().GetBinCenter(k) - 0.25, (v or 0.) + (e or 0.) + 0.02 * h.GetMaximum(),
                      f"{p:.0f}/{f:.0f}")
    plotting.save_png(c, os.path.join(outdir, "ff_eta"))
    c.Close()
    del tex


def draw_closure(channel, var, edges, title, obs, pred, prede, region, outdir):
    ho, hp, hr = (hist(f"{k}{region}_{var}", edges, title) for k in ("o", "p", "r"))
    for b in range(len(obs)):
        ho.SetBinContent(b + 1, obs[b])
        ho.SetBinError(b + 1, math.sqrt(obs[b]))
        hp.SetBinContent(b + 1, pred[b])
        hp.SetBinError(b + 1, prede[b])
        if pred[b] > 0:
            r = obs[b] / pred[b]
            hr.SetBinContent(b + 1, r)
            hr.SetBinError(b + 1, r * math.hypot(1. / math.sqrt(obs[b]), prede[b] / pred[b]) if obs[b] > 0
                           else 1. / pred[b])
    c = ROOT.TCanvas("c", "", 700, 700)
    top = ROOT.TPad("top", "", 0, 0.3, 1, 1)
    top.SetBottomMargin(0.02)
    top.Draw()
    top.cd()
    hp.SetFillColor(ROOT.kAzure - 9)
    hp.SetLineColor(ROOT.kAzure + 2)
    hp.SetLineWidth(2)
    band = hp.Clone(f"band{region}_{var}")
    band.SetFillColor(ROOT.kAzure + 2)
    band.SetFillStyle(3354)
    band.SetMarkerSize(0)
    ho.SetMarkerStyle(20)
    ho.SetLineColor(ROOT.kBlack)
    hp.SetMaximum(max(max(o + math.sqrt(o), p + pe) for o, p, pe in zip(obs, pred, prede)) * 1.4)
    hp.SetMinimum(0.)
    hp.GetYaxis().SetTitle(f"{region}, ID pass events")
    hp.GetXaxis().SetLabelSize(0)
    hp.Draw("hist")
    band.Draw("e2 same")
    ho.Draw("e1 same")
    leg = ROOT.TLegend(0.45, 0.72, 0.88, 0.86)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.AddEntry(ho, f"data, {region} ID pass ({sum(obs):.0f})", "lep")
    leg.AddEntry(hp, f"{region} ID fail #times FF(|#eta_{{MM}}|) ({sum(pred):.1f})", "f")
    leg.Draw()
    tex = header(channel, f"{region}: data vs fake-factor prediction")
    c.cd()
    bot = ROOT.TPad("bot", "", 0, 0, 1, 0.3)
    bot.SetTopMargin(0.03)
    bot.SetBottomMargin(0.35)
    bot.Draw()
    bot.cd()
    hr.SetMarkerStyle(20)
    hr.SetLineColor(ROOT.kBlack)
    hr.SetMinimum(0.)
    hr.SetMaximum(3.)
    hr.GetYaxis().SetTitle("data / pred")
    hr.GetYaxis().SetNdivisions(505)
    for ax, s in ((hr.GetXaxis(), 0.12), (hr.GetYaxis(), 0.10)):
        ax.SetLabelSize(s)
        ax.SetTitleSize(s)
    hr.GetYaxis().SetTitleOffset(0.45)
    hr.Draw("e1")
    line = ROOT.TLine(edges[0], 1., edges[-1], 1.)
    line.SetLineStyle(2)
    line.Draw()
    plotting.save_png(c, os.path.join(outdir, f"{region.lower()}_{var}"))
    c.Close()
    del tex


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("channel", help="channel directory, e.g. semiMerged3Mu")
    ap.add_argument("--tag", default="noDR")
    ap.add_argument("--indir", default=None, help="merged outputs (default <channel>/condor/out)")
    args = ap.parse_args()
    chdir = os.path.join(HERE, "..", args.channel)
    sys.path.insert(0, chdir)
    import analyze  # noqa: E402  (the channel's, for PLOT_VARS)
    eta_edges = list(load_cuts(chdir).FF_ETA_EDGES)
    nk = len(eta_edges) - 1
    inp = plotting.Inputs(args.indir or os.path.join(chdir, "condor", "out"))

    # FF_k: CR pass from CR_ID_MM_eta folded to |eta|; CR fail from the split histograms (any variable's integral)
    pass_eta = inp.data("CR_ID_MM_eta")
    ff = []
    for k in range(nk):
        lo, hi = eta_edges[k], eta_edges[k + 1]
        p = sum(pass_eta.GetBinContent(b) for b in range(0, pass_eta.GetNbinsX() + 2)
                if lo <= abs(pass_eta.GetXaxis().GetBinCenter(b)) < (hi if k < nk - 1 else 1e9))
        f = total(inp.data(f"CR_fail_eta{k}_nPV"))
        if p > 0 and f > 0:
            v = p / f
            ff.append((p, f, v, v * math.sqrt(1. / p + 1. / f)))
        elif f > 0:   # no pass event: FF = 0 with a one-event error
            ff.append((p, f, 0., 1. / f))
        else:
            ff.append((p, f, None, None))
    outdir = os.path.join(chdir, f"plots_{args.tag}", "ff_closure")
    os.makedirs(outdir, exist_ok=True)
    draw_ff(args.channel, eta_edges, ff, outdir)

    lines = [f"{args.channel} ({args.tag}), data only. FF(|eta MM|) from CR; pred = sum_k FF_k x fail_k.",
             "FF:  " + "  ".join(f"[{eta_edges[k]:g},{eta_edges[k + 1]:g}) {p:.0f}/{f:.0f} = "
                                 + (f"{v:.3f}+-{e:.3f}" if v is not None else "-")
                                 for k, (p, f, v, e) in enumerate(ff))]
    nplots = 1
    for var in analyze.PLOT_VARS:
        edges = edges_for(var)
        if edges is None:
            continue
        title = inp.data(f"SB_{var}").GetXaxis().GetTitle()
        for region in ("CR", "SB"):
            obs = counts(inp.data(f"{region}_ID_{var}"), edges)
            pred, var2 = [0.] * len(obs), [0.] * len(obs)
            fails = []   # per k: fail counts per x bin (None when FF_k is undefined)
            for k, (_p, _f, v, e) in enumerate(ff):
                if v is None:
                    fails.append(None)
                    continue
                fk = counts(inp.data(f"{region}_fail_eta{k}_{var}"), edges)
                fails.append(fk)
                for b, n in enumerate(fk):
                    pred[b] += v * n
                    var2[b] += (v ** 2) * n + (n * e) ** 2
            prede = [math.sqrt(x) for x in var2]
            draw_closure(args.channel, var, edges, title, obs, pred, prede, region, outdir)
            nplots += 1
            # per bin: obs, pred +- err, and each eta bin's contribution fail_k x FF_k (hand-checkable)
            lines.append(f"-- {region} {var}: obs {sum(obs):.0f}, pred {sum(pred):.2f}")
            for b in range(len(obs)):
                terms = " + ".join(f"{fails[k][b]:.0f}x{ff[k][2]:.3f}" for k in range(nk) if fails[k] is not None)
                lines.append(f"   [{edges[b]:g},{edges[b + 1]:g}) obs {obs[b]:.0f}  pred {pred[b]:.2f}+-{prede[b]:.2f}"
                             f"  = {terms}")
    tab = os.path.join(chdir, "tables", f"ff_closure_{args.tag}.txt")
    os.makedirs(os.path.dirname(tab), exist_ok=True)
    with open(tab, "w") as f:
        f.write("\n".join(lines) + "\n")
    rel = os.path.join(HERE, "..")
    print("\n".join(lines[:2]))
    print(f"{nplots} plots in {os.path.relpath(outdir, rel)}; table {os.path.relpath(tab, rel)}")


if __name__ == "__main__":
    main()
