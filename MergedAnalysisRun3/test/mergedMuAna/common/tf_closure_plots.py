#!/usr/bin/env python3
"""Binned merged-ID transfer-factor closure on data (integrated numbers: tf_closure.py).

python3 common/tf_closure_plots.py semiMerged3Mu [--tag noDR]          (LCG_104, from test/mergedMuAna)
Per bin x of each variable, data only:
  TF(x)   = N(CR, ID pass)(x) / N(CR, ID fail)(x)
  pred(x) = N(SB, ID fail)(x) x TF(x)       compared with the observed N(SB, ID pass)(x)
Into <channel>/plots_<tag>/tf_closure/:  <var>.png (SB data vs prediction, obs/pred)  tf_<var>.png (TF(x))
  cr_<var>.png: CR pass vs CR fail x integrated TF (shape closure inside CR; with TF(x) it is exact by construction)
Per-bin numbers: <channel>/tables/tf_closure_bins_<tag>.txt. Errors: Poisson (sqrt N) on every count, combined
in quadrature. A bin with no CR fail event has no TF and no prediction. No Rpt cut.
"""
import argparse
import array
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ROOT  # noqa: E402

import plotting  # noqa: E402
import samples  # noqa: E402

# variable suffix -> bin edges (aligned with the stored binning of analyze.py / anatools.LEP_VARS)
EDGES = {
    "_pt": [0, 50, 100, 150, 200, 300, 1000],
    "_eta": [-2.5, -1.5, -0.8, 0, 0.8, 1.5, 2.5],
    "met_pt": [50, 80, 120, 160, 250, 1000],
    "mt": [0, 200, 300, 400, 600, 2500],
    "m3mu": [0, 100, 200, 300, 400, 600, 2000],
    "m2e1mu": [0, 100, 200, 300, 400, 600, 2000],
    "m4mu": [0, 200, 300, 400, 600, 3000],
    "m4l": [0, 200, 300, 400, 600, 3000],
    "mPair": [0, 6, 20, 40, 80, 120, 200],
    "pairDRWide": [0, 0.1, 0.4, 0.7, 1, 1.5, 2, 3, 5],
    "ratioPt": [0, 0.5, 1, 1.5, 2, 5],
    "nPV": [0, 20, 30, 40, 80],
}
# dphi defines the regions, mmScore defines pass/fail; phi / mPairLow / pairDR (0-1) are not useful here
SKIP = ("dphi", "mmScore", "_phi", "mPairLow", "pairDR")


def edges_for(var):
    if var.endswith(SKIP):
        return None
    for key, e in EDGES.items():
        if var.endswith(key):
            return e
    return None


def counts(h, edges):
    """Event counts per bin of edges (overflow folded into the last bin)."""
    r = h.Rebin(len(edges) - 1, h.GetName() + "_rb", array.array("d", edges))
    n = r.GetNbinsX()
    return [r.GetBinContent(b) for b in range(1, n)] + [r.GetBinContent(n) + r.GetBinContent(n + 1)]


def binned(inp, var, edges):
    """{name: [count per bin]} for CR/SB pass/fail of data."""
    out = {}
    for r in ("CR", "SB"):
        a, p = counts(inp.data(f"{r}_{var}"), edges), counts(inp.data(f"{r}_ID_{var}"), edges)
        out[f"{r}pass"], out[f"{r}fail"] = p, [x - y for x, y in zip(a, p)]
    return out


def ratio_err(a, b):
    """a/b and its Poisson error; None when b == 0."""
    if b <= 0:
        return None, None
    r = a / b
    return r, (r * math.sqrt(1. / a + 1. / b) if a > 0 else 1. / b)


def compute(n):
    rows = []
    for cp, cf, sp, sf in zip(n["CRpass"], n["CRfail"], n["SBpass"], n["SBfail"]):
        tf, tfe = ratio_err(cp, cf)
        if tf is None:
            pred = prede = None
        else:
            pred = sf * tf
            prede = math.hypot(math.sqrt(sf) * tf, sf * tfe)
        rows.append(dict(cp=cp, cf=cf, sp=sp, sf=sf, tf=tf, tfe=tfe, pred=pred, prede=prede))
    return rows


def hist(name, edges, title):
    h = ROOT.TH1D(name, f";{title};", len(edges) - 1, array.array("d", edges))
    h.SetDirectory(0)
    return h


def header(channel, text):
    tex = ROOT.TLatex()
    tex.SetNDC()
    tex.SetTextSize(0.035)
    tex.DrawLatex(0.12, 0.92, f"{channel}: {text}")
    tex.DrawLatex(0.70, 0.92, f"{samples.LUMI_PB / 1e3:.2f} fb^{{-1}} (13.6 TeV)")
    return tex


def draw_closure(channel, var, edges, title, rows, outdir, region="SB", tf_int=None):
    """region SB: SB pass vs SB fail x TF(x). region CR: CR pass vs CR fail x integrated TF (shape check;
    with TF(x) the CR prediction would equal CR pass by construction)."""
    obs, pred, rat = (hist(f"{k}{region}_{var}", edges, title) for k in ("obs", "pred", "rat"))
    for b, r in enumerate(rows, 1):
        if region == "SB":
            o, p, pe = r["sp"], r["pred"], r["prede"]
        else:
            o, p = r["cp"], r["cf"] * tf_int[0]
            pe = math.hypot(math.sqrt(r["cf"]) * tf_int[0], r["cf"] * tf_int[1])
        obs.SetBinContent(b, o)
        obs.SetBinError(b, math.sqrt(o))
        if p is not None:
            pred.SetBinContent(b, p)
            pred.SetBinError(b, pe)
            if p > 0:
                rv = o / p
                rat.SetBinContent(b, rv)
                rat.SetBinError(b, rv * math.hypot(1. / math.sqrt(o), pe / p) if o > 0 else 1. / p)
    c = ROOT.TCanvas("c", "", 700, 700)
    top = ROOT.TPad("top", "", 0, 0.3, 1, 1)
    top.SetBottomMargin(0.02)
    top.Draw()
    top.cd()
    pred.SetFillColor(ROOT.kAzure - 9)
    pred.SetLineColor(ROOT.kAzure + 2)
    pred.SetLineWidth(2)
    band = pred.Clone(f"band_{var}")
    band.SetFillColor(ROOT.kAzure + 2)
    band.SetFillStyle(3354)
    band.SetMarkerSize(0)
    obs.SetMarkerStyle(20)
    obs.SetLineColor(ROOT.kBlack)
    ymax = max(max(obs.GetBinContent(b) + obs.GetBinError(b), pred.GetBinContent(b) + pred.GetBinError(b))
               for b in range(1, obs.GetNbinsX() + 1))
    pred.SetMaximum(ymax * 1.4)
    pred.SetMinimum(0.)
    pred.GetYaxis().SetTitle(f"{region}, ID pass events")
    pred.GetXaxis().SetLabelSize(0)
    pred.Draw("hist")
    band.Draw("e2 same")
    obs.Draw("e1 same")
    leg = ROOT.TLegend(0.45, 0.70, 0.88, 0.86)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.AddEntry(obs, f"data, {region} ID pass ({obs.Integral():.0f})", "lep")
    tf_label = "TF(x)" if region == "SB" else f"TF ({tf_int[0]:.3f}#pm{tf_int[1]:.3f})"
    leg.AddEntry(pred, f"{region} ID fail #times {tf_label} ({pred.Integral():.1f})", "f")
    leg.Draw()
    tex = header(channel, f"{region} data vs prediction")
    c.cd()
    bot = ROOT.TPad("bot", "", 0, 0, 1, 0.3)
    bot.SetTopMargin(0.03)
    bot.SetBottomMargin(0.35)
    bot.Draw()
    bot.cd()
    rat.SetMarkerStyle(20)
    rat.SetLineColor(ROOT.kBlack)
    rat.SetMinimum(0.)
    rat.SetMaximum(3.)
    rat.GetYaxis().SetTitle("data / pred")
    rat.GetYaxis().SetNdivisions(505)
    for ax, s in ((rat.GetXaxis(), 0.12), (rat.GetYaxis(), 0.10)):
        ax.SetLabelSize(s)
        ax.SetTitleSize(s)
    rat.GetYaxis().SetTitleOffset(0.45)
    rat.Draw("e1")
    line = ROOT.TLine(edges[0], 1., edges[-1], 1.)
    line.SetLineStyle(2)
    line.Draw()
    plotting.save_png(c, os.path.join(outdir, var if region == "SB" else f"cr_{var}"))
    c.Close()
    del tex


def draw_tf(channel, var, edges, title, rows, tf_int, outdir):
    h = hist(f"tf_{var}", edges, title)
    for b, r in enumerate(rows, 1):
        if r["tf"] is not None:
            h.SetBinContent(b, r["tf"])
            h.SetBinError(b, r["tfe"])
    c = ROOT.TCanvas("c", "", 700, 550)
    c.SetBottomMargin(0.12)
    h.SetMarkerStyle(20)
    h.SetLineColor(ROOT.kBlack)
    h.SetLineWidth(2)
    h.SetMinimum(0.)
    h.SetMaximum(max(min(max(h.GetBinContent(b) + h.GetBinError(b) for b in range(1, h.GetNbinsX() + 1)), 4.),
                     tf_int[0] * 2) * 1.3)
    h.GetYaxis().SetTitle("TF = CR ID pass / CR ID fail")
    h.Draw("e1")
    ln = ROOT.TLine(edges[0], tf_int[0], edges[-1], tf_int[0])
    ln.SetLineColor(ROOT.kRed + 1)
    ln.SetLineStyle(2)
    ln.SetLineWidth(2)
    ln.Draw()
    leg = ROOT.TLegend(0.50, 0.74, 0.88, 0.86)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.AddEntry(h, "data TF(x)", "lep")
    leg.AddEntry(ln, f"integrated TF = {tf_int[0]:.3f} #pm {tf_int[1]:.3f}", "l")
    leg.Draw()
    tex = header(channel, "transfer factor (data, CR)")
    plotting.save_png(c, os.path.join(outdir, "tf_" + var))
    c.Close()
    del tex


def fmt(v, e=None, w=6, p=2):
    if v is None:
        return f"{'-':>{w + (w + 2 if e is not None else 0)}s}"
    return f"{v:{w}.{p}f}" + (f"+-{e:<{w}.{p}f}" if e is not None else "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("channel", help="channel directory, e.g. semiMerged3Mu")
    ap.add_argument("--tag", default="noDR")
    ap.add_argument("--indir", default=None, help="merged outputs (default <channel>/condor/out)")
    args = ap.parse_args()
    chdir = os.path.join(HERE, "..", args.channel)
    sys.path.insert(0, chdir)
    import analyze  # noqa: E402  (the channel's, for PLOT_VARS)
    inp = plotting.Inputs(args.indir or os.path.join(chdir, "condor", "out"))
    outdir = os.path.join(chdir, f"plots_{args.tag}", "tf_closure")
    os.makedirs(outdir, exist_ok=True)
    lines = [f"{args.channel} ({args.tag}), data only: TF(x) = CR pass/fail per bin; pred(x) = SB fail(x) x TF(x). "
             "Poisson errors. '-' = no CR fail event in the bin (no TF)."]
    nplots = 0
    for var in analyze.PLOT_VARS:
        edges = edges_for(var)
        if edges is None:
            continue
        title = inp.data(f"SB_{var}").GetXaxis().GetTitle()
        n = binned(inp, var, edges)
        rows = compute(n)
        tf_int = ratio_err(sum(n["CRpass"]), sum(n["CRfail"]))
        draw_closure(args.channel, var, edges, title, rows, outdir)
        draw_closure(args.channel, var, edges, title, rows, outdir, "CR", tf_int)
        draw_tf(args.channel, var, edges, title, rows, tf_int, outdir)
        nplots += 3
        tot_pred = sum(r["pred"] or 0. for r in rows)
        lines += [f"-- {var}  (integrated TF {tf_int[0]:.3f}+-{tf_int[1]:.3f}; SB pass obs "
                  f"{sum(n['SBpass']):.0f}, pred {tot_pred:.1f})",
                  f"{'bin':>16s}{'CR pass':>8s}{'CR fail':>8s}{'TF(x)':>14s} |{'SB fail':>8s}{'pred':>14s}"
                  f"{'SB pass':>8s}{'obs/pred':>9s}"]
        for b, r in enumerate(rows):
            rng = f"[{edges[b]:g},{edges[b + 1]:g})"
            rv = r["sp"] / r["pred"] if r["pred"] else None
            lines.append(f"{rng:>16s}{r['cp']:8.0f}{r['cf']:8.0f}{fmt(r['tf'], r['tfe'])} |{r['sf']:8.0f}"
                         f"{fmt(r['pred'], r['prede'])}{r['sp']:8.0f}{fmt(rv, None, 9)}")
    tab = os.path.join(chdir, "tables", f"tf_closure_bins_{args.tag}.txt")
    os.makedirs(os.path.dirname(tab), exist_ok=True)
    with open(tab, "w") as f:
        f.write("\n".join(lines) + "\n")
    rel = os.path.join(HERE, "..")
    print(f"{nplots} plots in {os.path.relpath(outdir, rel)}; table {os.path.relpath(tab, rel)}")


if __name__ == "__main__":
    main()
