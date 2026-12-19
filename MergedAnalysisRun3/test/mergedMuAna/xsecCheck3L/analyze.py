#!/usr/bin/env python3
"""Normalisation check, exactly 3 leptons (3mu and 2e1mu in one event loop) -> histograms.

python3 analyze.py --dataset Muon_D --input ../common/condor/filelists/Muon_D.txt --maxFiles 2 --out test.root
Histograms are filled with genWeight (MC) or 1 (data); xsec/lumi scaling happens in plot.py.
Cut values: cuts.py. Event logic: Selection3L.h. Input lists / normalisation: ../common.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))   # condor: everything sits next to this file

import ROOT  # noqa: E402

import anatools  # noqa: E402
import cuts  # noqa: E402
import samples  # noqa: E402

MU = f"muon_{cuts.MUON_KIN}"
# channel -> (C++ channel id, label, roles {name: (column prefix, index field of ev, axis label)})
CHANNELS = {
    "3mu":   ("xsec3L::k3Mu", "3#mu", {"M1": (MU, "l1", "#mu_{1}"), "M2": (MU, "l2", "#mu_{2}"),
                                       "M3": (MU, "l3", "#mu_{3}")}),
    "2e1mu": ("xsec3L::k2E1Mu", "ee#mu", {"E1": ("electron", "l1", "e_{1}"), "E2": ("electron", "l2", "e_{2}"),
                                          "MU": (MU, "l3", "#mu")}),
}
# name -> (expression, nbins, lo, hi, x title); "{ev}" is the channel's selection result
EVT_VARS = {
    "m3l":       ("{ev}.m3l",       150, 0., 1500., "m(3l) [GeV]"),
    "m4l":       ("{ev}.m4l",       150, 0., 1500., "M_{4l} (3l + #mu_{miss}) [GeV]"),
    "pt3l":      ("{ev}.pt3l",      100, 0., 1000., "p_{T}(3l) [GeV]"),
    "minPairDR": ("{ev}.minPairDR", 50, 0., 5., "min #DeltaR(same-flavour pair)"),
    "met_pt":    ("metPt",          100, 0., 1000., "MET [GeV]"),
    "met_phi":   ("metPhi",         64, -3.2, 3.2, "MET #phi"),
    "nPV":       ("nPV",            80, 0., 80., "N_{PV}"),
}
SELECT = f"""xsec3L::select3L(gCuts, {{ch}},
    filter_names, filter_status, hlt_names, hlt_status,
    {MU}_pt, {MU}_eta, {MU}_phi,
    muon_{cuts.MUON_ISO_FLAG}, muon_isHighPt, muon_isTrackerHighPt, muon_pt, muon_eta,
    electron_pt, electron_eta, electron_phi, electron_{cuts.ELECTRON_ID_FLAG},
    trigObj_eta, trigObj_phi, trigObj_pathOffsets, trigObj_paths,
    metPt, metPhi)"""
# selection suffix -> minimum stage: "" = exact 3 leptons, "_CR" = and M_4l < cuts.M4L_MAX
SELECTIONS = {"": "xsec3L::kLeadTrigMatch", "_CR": "xsec3L::kM4l"}
_VARS = {ch: [f"{r}_{v}" for r in roles for v in anatools.LEP_VARS] + list(EVT_VARS)
         for ch, (_i, _l, roles) in CHANNELS.items()}
PLOT_VARS = {f"{ch}{sfx}": _VARS[ch] for ch in CHANNELS for sfx in SELECTIONS}


def main():
    args = anatools.arg_parser().parse_args()
    if args.threads > 1:
        ROOT.EnableImplicitMT(args.threads)
    for d in (HERE, anatools.COMMON):
        ROOT.gInterpreter.AddIncludePath(d)
    if not ROOT.gInterpreter.Declare('#include "Selection3L.h"'):
        raise RuntimeError("failed to compile Selection3L.h")
    ROOT.gInterpreter.Declare("xsec3L::Cuts3L gCuts;")
    cuts.to_cpp(ROOT.gCuts)

    files = anatools.input_files(args.input)
    if args.maxFiles > 0:
        files = files[:args.maxFiles]
    if args.dataset not in samples.all_datasets():
        raise SystemExit(f"dataset '{args.dataset}' not in samples.yaml")
    isData = samples.is_data(args.dataset)
    sumw = 0. if isData else anatools.sum_gen_weights(files)

    chain = ROOT.TChain(anatools.TREE)
    for p in files:
        chain.Add(p)
    df = (ROOT.RDataFrame(chain)
          .Define("metPt", f"{cuts.MET_COLUMN}_pt").Define("metPhi", f"{cuts.MET_COLUMN}_phi")
          .Define("w", "1.f" if isData else "genWeight"))
    nst = int(ROOT.xsec3L.kNStages)
    final = f"ev_{{ch}}.stage >= xsec3L::kLeadTrigMatch"
    results = []   # (name, RResultPtr)
    for ch, (cid, _label, roles) in CHANNELS.items():
        ev = f"ev_{ch}"
        d = df.Define(ev, SELECT.format(ch=cid))
        # Blinding: SR-like events removed for every sample (only possible at the final stage).
        dc = d.Filter(f"!{ev}.srLike")
        results.append((f"{ch}_stage", dc.Define(f"st_{ch}", f"{ev}.stage")
                        .Histo1D((f"{ch}_stage", "", nst, 0, nst), f"st_{ch}", "w")))
        if not isData:
            results.append((f"{ch}_srLike", d.Filter(f"{final.format(ch=ch)} && {ev}.srLike").Sum("w")))
        s = dc.Filter(final.format(ch=ch))
        for role, (coll, idx, _label) in roles.items():
            for var in anatools.LEP_VARS:
                s = s.Define(f"v_{ch}_{role}_{var}", f"{coll}_{var}[{ev}.{idx}]")   # names cannot start with a digit
        for var, (expr, *_rest) in EVT_VARS.items():
            s = s.Define(f"v_{ch}_{var}", f"(float)({expr.format(ev=ev)})")
        for sfx, minStage in SELECTIONS.items():
            sel = s.Filter(f"{ev}.stage >= {minStage}")
            for role, (_coll, _idx, label) in roles.items():
                for var, (nb, lo, hi, title) in anatools.LEP_VARS.items():
                    col, name = f"v_{ch}_{role}_{var}", f"{ch}{sfx}_{role}_{var}"
                    results.append((name, sel.Histo1D((name, f";{label} {title};events", nb, lo, hi), col, "w")))
            for var, (_e, nb, lo, hi, title) in EVT_VARS.items():
                col, name = f"v_{ch}_{var}", f"{ch}{sfx}_{var}"
                results.append((name, sel.Histo1D((name, f";{title};events", nb, lo, hi), col, "w")))

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fout = ROOT.TFile(args.out, "RECREATE")
    stageName = ROOT.xsec3L.stageName
    print(f"{args.dataset}: {len(files)} files, sumGenWeights={sumw:.6g}")
    for name, r in results:
        if name.endswith("_stage"):
            stage = r.GetValue()
            ch = name[:-len("_stage")]
            cutflow = ROOT.TH1D(f"{ch}_cutflow", ";;events (stage reached)", nst, 0, nst)
            for k in range(nst):
                cutflow.GetXaxis().SetBinLabel(k + 1, stageName(k))
                cutflow.SetBinContent(k + 1, sum(stage.GetBinContent(b) for b in range(k + 1, nst + 1)))
            cutflow.Write()
            print(f"  {ch}: " + ", ".join(f"{stageName(k)} {cutflow.GetBinContent(k + 1):.6g}" for k in range(nst)))
        elif name.endswith("_srLike"):
            h = ROOT.TH1D(name, ";;SR-like events removed", 1, 0, 1)
            h.SetBinContent(1, r.GetValue())
            h.Write()
        else:
            r.GetValue().Write()
    norm = ROOT.TH1D("sumGenWeights", "", 1, 0, 1)
    norm.SetBinContent(1, sumw)
    norm.Write()
    ROOT.TNamed("cuts", json.dumps(cuts.summary())).Write()
    ROOT.TNamed("dataset", args.dataset).Write()
    fout.Close()


if __name__ == "__main__":
    main()
