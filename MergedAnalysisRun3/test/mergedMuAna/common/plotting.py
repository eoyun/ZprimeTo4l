"""Shared plotting for the semi-merged channels: data vs stacked MC (+ signals), cutflow and variant tables.

Each channel's plot.py calls run(analyze_module, cuts_module, channel_dir).
MC scale = XSEC * LUMI / sumGenWeights(process); no other correction. SR data never exists
(blinded in analyze.py); SR / pairAll / metAll plots show MC + signal only.
"""
import argparse
import math
import os
import shutil
import subprocess

import ROOT

import samples

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.TH1.AddDirectory(False)
GS = shutil.which("gs")
SIGNALS = {}   # {dataset: colour} of the channel being plotted (set in run)
REBIN = {"pt": 2, "m3mu": 2, "m4mu": 2, "m2e1mu": 2, "m4l": 2, "mt": 2, "met_pt": 2}


def save_png(c, path):
    """ghostscript rasterisation (ROOT's PNG writer miscolours the last curve); also keeps a PDF."""
    c.SaveAs(path + ".pdf")
    if not GS:
        c.SaveAs(path + ".png")
        return
    c.SaveAs(path + ".eps")
    subprocess.run([GS, "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-sDEVICE=png16m", "-dEPSCrop", "-r100",
                    "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4", f"-sOutputFile={path}.png", f"{path}.eps"],
                   check=True)
    os.remove(path + ".eps")


class Inputs:
    def __init__(self, indir):
        self.files = {}
        for ds in samples.all_datasets():
            p = os.path.join(indir, f"{ds}.root")
            if os.path.exists(p):
                self.files[ds] = ROOT.TFile.Open(p)
            else:
                print(f"WARN: missing {p}")

    def sumw(self, datasets):
        return sum(self.files[d].Get("sumGenWeights").GetBinContent(1) for d in datasets if d in self.files)

    def get(self, ds, name):
        f = self.files.get(ds)
        h = f.Get(name) if f else None
        return h.Clone(f"{ds}_{name}") if h else None

    def mc_processes(self):
        """[(label, color, [(dataset, scale)])] with xsec*lumi/sumw per normalisation group."""
        out = []
        for label, p in samples.BACKGROUNDS.items():
            parts = []
            for g in p["groups"]:
                sw = self.sumw(g["datasets"])
                sc = float(g["xsec"]) * samples.LUMI_PB / sw if sw else 0.
                parts += [(d, sc) for d in g["datasets"]]
            out.append((label, int(p["color"]), parts))
        return out

    def summed(self, parts, name):
        tot = None
        for ds, sc in parts:
            h = self.get(ds, name)
            if h is None:
                continue
            h.Scale(sc)
            if tot is None:
                tot = h
            else:
                tot.Add(h)
        return tot

    def data(self, name):
        return self.summed([(d, 1.) for d in samples.DATA], name)

    def signal(self, ds, name):
        sw = self.sumw([ds])
        return self.summed([(ds, samples.SIGNAL_XSEC_PB * samples.LUMI_PB / sw if sw else 0.)], name)


def rebin_for(name):
    for key, n in REBIN.items():
        if name.endswith(key):
            return n
    return 1


def draw(inp, sel, var, outdir, with_data, logy):
    name = f"{sel}_{var}"
    procs = []
    for label, color, parts in inp.mc_processes():
        h = inp.summed(parts, name)
        if h is not None:
            procs.append((label, color, h))
    if not procs:
        return
    nreb = rebin_for(name)
    stack = ROOT.THStack("stack", "")
    total = None
    for label, color, h in sorted(procs, key=lambda x: x[2].Integral()):
        h.Rebin(nreb)
        h.SetFillColor(color)
        h.SetLineColor(color)
        stack.Add(h)
        if total is None:
            total = h.Clone("total")
        else:
            total.Add(h)
    data = inp.data(name) if with_data else None
    if data:
        data.Rebin(nreb)
    sigs = []
    for ds, color in SIGNALS.items():
        h = inp.signal(ds, name)
        if h:
            h.Rebin(nreb)
            h.Scale(samples.SIGNAL_PLOT_SCALE)
            h.SetLineColor(color)
            h.SetLineWidth(2)
            sigs.append((ds.replace("HToAATo4L_", "").replace("_22", ""), h))

    c = ROOT.TCanvas("c", "", 700, 700 if data else 600)
    top = ROOT.TPad("top", "", 0, 0.3 if data else 0, 1, 1)
    top.SetBottomMargin(0.02 if data else 0.12)
    top.SetLogy(logy)
    top.Draw()
    top.cd()
    ymax = max([total.GetMaximum()] + ([data.GetMaximum()] if data else []) + [h.GetMaximum() for _, h in sigs])
    stack.SetMaximum(ymax * (50 if logy else 1.5))
    stack.SetMinimum(0.05 if logy else 0.)
    stack.Draw("hist")
    stack.GetXaxis().SetTitle(total.GetXaxis().GetTitle())
    stack.GetYaxis().SetTitle("events")
    if data:
        stack.GetXaxis().SetLabelSize(0)
    err = total.Clone("err")
    err.SetFillColor(ROOT.kGray + 2)
    err.SetFillStyle(3354)
    err.SetMarkerSize(0)
    err.Draw("e2 same")
    for _, h in sigs:
        h.Draw("hist same")
    if data:
        data.SetMarkerStyle(20)
        data.SetLineColor(ROOT.kBlack)
        data.Draw("e1 same")
    leg = ROOT.TLegend(0.55, 0.55, 0.88, 0.88)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    if data:
        leg.AddEntry(data, f"data ({data.Integral():.0f})", "lep")
    for label, _, h in reversed(sorted(procs, key=lambda x: x[2].Integral())):
        leg.AddEntry(h, f"{label} ({h.Integral():.1f})", "f")
    for label, h in sigs:
        sc = samples.SIGNAL_PLOT_SCALE
        leg.AddEntry(h, f"{label} #sigma={samples.SIGNAL_XSEC_PB * 1e3:g} fb{f' #times{sc:g}' if sc != 1 else ''} ({h.Integral():.2f})", "l")
    leg.Draw()
    tex = ROOT.TLatex()
    tex.SetNDC()
    tex.SetTextSize(0.035)
    tex.DrawLatex(0.12, 0.92, f"{sel}{'  (SR blinded)' if with_data and sel.startswith(('pair', 'met')) else ''}")
    tex.DrawLatex(0.68, 0.92, f"{samples.LUMI_PB / 1e3:.2f} fb^{{-1}} (13.6 TeV)")

    if data:
        c.cd()
        bot = ROOT.TPad("bot", "", 0, 0, 1, 0.3)
        bot.SetTopMargin(0.03)
        bot.SetBottomMargin(0.35)
        bot.Draw()
        bot.cd()
        ratio = data.Clone("ratio")
        ratio.Divide(total)
        ratio.SetMinimum(0.)
        ratio.SetMaximum(2.)
        ratio.GetYaxis().SetTitle("data / MC")
        ratio.GetYaxis().SetNdivisions(505)
        for ax, s in ((ratio.GetXaxis(), 0.12), (ratio.GetYaxis(), 0.10)):
            ax.SetLabelSize(s)
            ax.SetTitleSize(s)
        ratio.GetYaxis().SetTitleOffset(0.45)
        ratio.GetXaxis().SetTitle(total.GetXaxis().GetTitle())
        ratio.Draw("e1")
        line = ROOT.TLine(ratio.GetXaxis().GetXmin(), 1., ratio.GetXaxis().GetXmax(), 1.)
        line.SetLineStyle(2)
        line.Draw()
    os.makedirs(os.path.join(outdir, sel), exist_ok=True)
    save_png(c, os.path.join(outdir, sel, var + ("_log" if logy else "")))
    c.Close()


def cutflow_table(inp):
    rows = [("data", inp.data("cutflow"))]
    for label, _, parts in inp.mc_processes():
        rows.append((label, inp.summed(parts, "cutflow")))
    for ds in SIGNALS:
        rows.append((ds.replace("HToAATo4L_", "").replace("_22", ""), inp.signal(ds, "cutflow_unblind")))
    ref = next((h for _, h in rows if h), None)
    if ref is None:
        print("cutflow table skipped: no input")
        return
    print("cutflow (SR removed for data/background; signals unblinded):")
    print(f"{'stage':24s}" + "".join(f"{n:>12s}" for n, _ in rows))
    for b in range(1, ref.GetNbinsX() + 1):
        print(f"{ref.GetXaxis().GetBinLabel(b):24s}" +
              "".join(f"{(h.GetBinContent(b) if h else 0.):12.4g}" for _, h in rows))


def variant_table(inp, cuts, label):
    """Yields after MET per (merged ID, pT ratio) combination, from the 'variants*' histograms."""
    procs = [(label, inp.summed(parts, "variants"), inp.summed(parts, "variants_SR"))
             for label, _, parts in inp.mc_processes()]
    ref = next((h for _, h, _ in procs if h), None)
    if ref is None:
        print("variant table skipped: no background MC input")
        return
    cols = [ref.GetXaxis().GetBinLabel(b) for b in range(1, ref.GetNbinsX() + 1)]
    fmt = lambda h: "".join(f"{(h.GetBinContent(b + 1) if h else 0.):12.4g}" for b in range(len(cols)))
    head = f"{'':16s}" + "".join(f"{c:>12s}" for c in cols)
    print(f"\nyields after MET, SR removed (ID: BDT > {cuts.MERGED_ID_WP}, "
          f"Rpt: {cuts.RATIO_PT_LO} < pT({label})/MET < {cuts.RATIO_PT_HI}):")
    print(head)
    print(f"{'data':16s}" + fmt(inp.data("variants")))
    for label, h, _ in procs:
        print(f"{label:16s}" + fmt(h))
    bkg = [sum(h.GetBinContent(b + 1) for _, h, _ in procs if h) for b in range(len(cols))]
    print(f"{'total MC':16s}" + "".join(f"{v:12.4g}" for v in bkg))
    print(f"\nSR yields (MC only; signal sigma = {samples.SIGNAL_XSEC_PB * 1e3:g} fb, unscaled):")
    print(head)
    bkgSR = [sum(h.GetBinContent(b + 1) for _, _, h in procs if h) for b in range(len(cols))]
    print(f"{'total bkg':16s}" + "".join(f"{v:12.4g}" for v in bkgSR))
    for ds in SIGNALS:
        h = inp.signal(ds, "variants_SR")
        name = ds.replace("HToAATo4L_", "").replace("_22", "")
        print(f"{name:16s}" + fmt(h))
        if h and h.GetBinContent(1) > 0:
            print(f"{'  eff vs none':16s}" + "".join(f"{h.GetBinContent(b + 1) / h.GetBinContent(1):12.3f}"
                                                     for b in range(len(cols))))


def normalization_table(inp, path):
    """Write how every MC / signal sample is normalised, so the weights can be checked by hand:
    scale = xsec * LUMI_PB / sum(genWeight) of the normalisation group (nominal + ext), and the typical
    per-event weight scale * rms(genWeight) (needs the 'normCounts' histogram: N, sum w, sum w^2 of the inputs).
    Raw (unweighted) event counts per stage come from 'cutflow_raw' when present."""
    def norm_counts(ds):
        h = inp.files[ds].Get("normCounts") if ds in inp.files else None
        return (h.GetBinContent(1), h.GetBinContent(2), h.GetBinContent(3)) if h else None

    def raw(ds):
        h = inp.files[ds].Get("cutflow_raw") if ds in inp.files else None
        if not h:
            return None
        return {h.GetXaxis().GetBinLabel(b): h.GetBinContent(b) for b in range(1, h.GetNbinsX() + 1)}

    lines = [f"MC weight = genWeight x scale,  scale = xsec[pb] x LUMI_PB / sum(genWeight of the group);  "
             f"LUMI_PB = {samples.LUMI_PB:g}",
             "rms|w| = sqrt(sum w^2 / N) of the inputs; event weight = scale x rms|w| "
             "(n/a: output without normCounts, rerun needed). raw = unweighted events reaching the stage.",
             f"{'process':10s}{'dataset':26s}{'xsec[pb]':>11s}{'sumw(ds)':>12s}{'sumw(group)':>13s}{'scale':>12s}"
             f"{'rms|w|':>10s}{'evt weight':>12s}{'raw all':>10s}{'raw MET':>9s}"]
    groups = [(label, g["xsec"], g["datasets"]) for label, p in samples.BACKGROUNDS.items() for g in p["groups"]]
    groups += [("signal", samples.SIGNAL_XSEC_PB, [ds]) for ds in samples.SIGNALS]
    for label, xsec, dsets in groups:
        sw = inp.sumw(dsets)
        sc = float(xsec) * samples.LUMI_PB / sw if sw else 0.
        for ds in dsets:
            nc, rc = norm_counts(ds), raw(ds)
            sw_ds = inp.sumw([ds])
            if nc and nc[0] > 0:
                rms = math.sqrt(nc[2] / nc[0])
                wcol = f"{rms:10.4g}{sc * rms:12.4g}"
            else:
                wcol = f"{'n/a':>10s}{'n/a':>12s}"
            rcol = (f"{list(rc.values())[0]:10.0f}{list(rc.values())[-1]:9.0f}" if rc else f"{'n/a':>10s}{'n/a':>9s}")
            lines.append(f"{label:10s}{ds:26s}{float(xsec):11.4g}{sw_ds:12.4g}{sw:13.4g}{sc:12.4g}{wcol}{rcol}")
    lines.append("data: weight 1;  " + ", ".join(
        f"{ds} raw MET {list(raw(ds).values())[-1]:.0f}" if raw(ds) else f"{ds} (no cutflow_raw)" for ds in samples.DATA))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"normalisation table: {path}")


def run(ana, cuts, here):
    """ana: the channel's analyze module (SELECTIONS, SR_SELECTIONS, PLOT_VARS, LABEL)."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default=os.path.join(here, "condor", "out"))
    ap.add_argument("--outdir", default=os.path.join(here, "plots"))
    args = ap.parse_args()
    SIGNALS.update(samples.signals_to_plot(os.path.basename(os.path.normpath(here))))
    inp = Inputs(args.indir)
    for sel in list(ana.SELECTIONS) + list(ana.SR_SELECTIONS):
        for var in ana.PLOT_VARS:
            for logy in (False, True):
                draw(inp, sel, var, args.outdir, sel in ana.SELECTIONS, logy)
    cutflow_table(inp)
    variant_table(inp, cuts, ana.LABEL.replace("#", ""))
    tag = os.path.basename(os.path.normpath(args.outdir))
    tag = tag[len("plots_"):] if tag.startswith("plots_") else tag
    normalization_table(inp, os.path.join(here, "tables", f"normalization_{tag}.txt"))
