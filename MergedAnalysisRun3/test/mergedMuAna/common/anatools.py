"""Shared machinery for the semi-merged channel analyses (each channel has its own analyze.py).

A channel provides: its C++ header + namespace, cuts module (to_cpp, VARIANTS, BLIND_SR,
MERGED_ID_MODEL), the selection call expression, the resolved/merged object roles and the
event variables. run() does the rest: blinding, histograms, cutflows, variant yields, output.
"""
import json
import math
import os

import ROOT

import samples

TREE = "mergedLeptonNtuplizer/Events"
NORM = "mergedLeptonNtuplizer/norm"
COMMON = os.path.dirname(os.path.abspath(__file__))
# Merged-muon ID model year: cuts.MERGED_ID_MODEL holds "{year}", filled from --year or $MERGED_YEAR.
MERGED_ID_YEARS = ("2022preEE", "2024", "2025")
MERGED_ID_YEAR_DEFAULT = "2024"

# Per-object variables: name -> (nbins, lo, hi, x title)
LEP_VARS = {"pt": (100, 0., 1000., "p_{T} [GeV]"), "eta": (50, -2.5, 2.5, "#eta"),
            "phi": (64, -3.2, 3.2, "#phi")}
VARIANT_FLAGS = {"mergedId": "ev.passMergedId", "ratioPt": "ev.passRatioPt"}


def variant_expr(flags):
    """C++ expression on the selection result for a VARIANTS entry."""
    return " && ".join(VARIANT_FLAGS[f] for f in flags) or "true"


def selections(ns, variants):
    """(SELECTIONS, SR_SELECTIONS): name -> expression on "ev". ns = channel C++ namespace.
    SELECTIONS are filled for every sample with SR events removed (when blinded);
    SR_SELECTIONS include the SR and are filled for MC/signal only while blinded."""
    pair, met = f"ev.stage >= {ns}::kPair", f"ev.stage >= {ns}::kMET"
    region = {r: f"ev.region == mergedMuAna::k{r}" for r in ("SR", "CR", "SB")}
    sel, srsel = {"pair": pair}, {"pairAll": pair}
    for suffix, flags in variants.items():
        v = variant_expr(flags)
        sel[f"met{suffix}"] = f"{met} && {v}"
        sel[f"CR{suffix}"] = f"{region['CR']} && {v}"
        sel[f"SB{suffix}"] = f"{region['SB']} && {v}"
        srsel[f"SR{suffix}"] = f"{region['SR']} && {v}"
        srsel[f"metAll{suffix}"] = f"{met} && {v}"
    return sel, srsel


def plot_vars(roles, evt_vars):
    return [f"{r}_{v}" for r in roles for v in LEP_VARS] + list(evt_vars)


def input_files(path):
    if path.endswith(".txt"):
        with open(path) as f:
            return [l.strip() for l in f if l.strip() and not l.startswith("#")]
    return [path]


def scan_inputs(files, isData):
    """Open each file once: (sum of gen weights, 0 for data; total entries of TREE)."""
    sumw, entries = 0., 0
    for p in files:
        f = ROOT.TFile.Open(p)
        if not f or f.IsZombie():
            raise RuntimeError(f"cannot open {p}")
        if not isData:
            sumw += f.Get(NORM).GetBinContent(2)  # bin "sumGenWeights"
        entries += f.Get(TREE).GetEntries()
        f.Close()
    return sumw, entries


def sum_gen_weights(files):
    return scan_inputs(files, False)[0]


def load_merged_id(path, bdt):
    """Copy the xgboost JSON forest into a C++ mergedMuAna::MergedMuBDT (MergedMuBDT.h)."""
    with open(path) as f:
        learner = json.load(f)["learner"]
    if learner["objective"]["name"] != "binary:logistic":
        raise RuntimeError(f"{path}: unexpected objective {learner['objective']['name']}")
    feats = learner["feature_names"]
    expect = ["emS25", "hadS9", "hoS9", "EoP", "emCoreFrac1over25", "hadCoreFrac", "emhadFrac"]
    if feats != expect:
        raise RuntimeError(f"{path}: features {feats} != {expect}")
    base = float(learner["learner_model_param"]["base_score"])
    bdt.baseMargin = math.log(base / (1. - base))
    vec = lambda t, v: ROOT.std.vector[t](v)
    for t in learner["gradient_booster"]["model"]["trees"]:
        bdt.addTree(vec("int", t["left_children"]), vec("int", t["right_children"]),
                    vec("int", t["split_indices"]), vec("float", t["split_conditions"]),
                    vec("int", t["default_left"]))


def merged_id_year(year=None):
    """--year, else $MERGED_YEAR, else MERGED_ID_YEAR_DEFAULT; must be one of MERGED_ID_YEARS."""
    year = year or os.environ.get("MERGED_YEAR") or MERGED_ID_YEAR_DEFAULT
    if year not in MERGED_ID_YEARS:
        raise RuntimeError(f"merged-muon ID year {year!r} not in {MERGED_ID_YEARS}")
    return year


def setup(here, header, ns, cuts_type, cuts, year=None):
    """Compile the channel header, fill gCuts from cuts.py, load the merged-muon BDT into gMergedMuBDT."""
    for d in (here, COMMON):
        ROOT.gInterpreter.AddIncludePath(d)
    if not ROOT.gInterpreter.Declare(f'#include "{header}"'):
        raise RuntimeError(f"failed to compile {header}")
    ROOT.gInterpreter.Declare(f"{ns}::{cuts_type} gCuts; mergedMuAna::MergedMuBDT gMergedMuBDT;")
    cuts.to_cpp(ROOT.gCuts)
    # the chosen year and model go into cuts.summary() -> "cuts" TNamed of the output
    cuts.MERGED_ID_YEAR = merged_id_year(year)
    cuts.MERGED_ID_MODEL = cuts.MERGED_ID_MODEL.format(year=cuts.MERGED_ID_YEAR)
    model = os.path.join(here, cuts.MERGED_ID_MODEL)
    if not os.path.exists(model):  # condor sandbox: transferred next to analyze.py
        model = os.path.join(here, os.path.basename(cuts.MERGED_ID_MODEL))
    if not os.path.exists(model):
        raise RuntimeError(f"merged-muon ID model not found: {cuts.MERGED_ID_MODEL}")
    print(f"merged-muon ID model ({cuts.MERGED_ID_YEAR}): {model}")
    load_merged_id(model, ROOT.gMergedMuBDT)


def run(args, here, cuts, ns, header, cuts_type, select_call, roles, evt_vars):
    """roles: name -> (column prefix, index field of ev, axis label); evt_vars: name -> (expr, nb, lo, hi, title)."""
    if args.threads > 1:
        ROOT.EnableImplicitMT(args.threads)
    setup(here, header, ns, cuts_type, cuts, args.year)
    files = input_files(args.input)
    if args.maxFiles > 0:
        files = files[:args.maxFiles]
    # An unknown name would silently be treated as MC (and data left unblinded).
    if args.dataset not in samples.all_datasets():
        raise SystemExit(f"dataset '{args.dataset}' not in samples.yaml")
    isData = samples.is_data(args.dataset)
    sumw, nExpected = scan_inputs(files, isData)
    blind = cuts.BLIND_SR
    unblinded = not (isData and blind)   # SR-including outputs allowed
    SEL, SR_SEL = selections(ns, cuts.VARIANTS)
    notSR = "ev.region != mergedMuAna::kSR"

    chain = ROOT.TChain(TREE)
    for p in files:
        chain.Add(p)
    df = ROOT.RDataFrame(chain)
    nProcessed = df.Count()   # TChain skips a mid-chain file it fails to open (xrootd timeout) without error
    df = (df.Define("metPt", f"{cuts.MET_COLUMN}_pt").Define("metPhi", f"{cuts.MET_COLUMN}_phi")
            .Define("ev", select_call).Define("stage", "ev.stage")
            .Define("w", "1.f" if isData else "genWeight"))
    if isData and blind:
        df = df.Filter(notSR, "blind SR")
    for role, (coll, idx, _label) in roles.items():
        for var in LEP_VARS:
            df = df.Define(f"{role}_{var}", f"ev.{idx} >= 0 ? {coll}_{var}[ev.{idx}] : -999.f")
    for var, (expr, *_rest) in evt_vars.items():
        df = df.Define(f"v_{var}", f"(float)({expr})")
    dfComp = df.Filter(notSR) if blind else df   # sample-independent blinding

    stageName = getattr(ROOT, ns).stageName
    nst = getattr(ROOT, ns).kNStages
    stageModel = ("stage", ";stage;events", nst, 0, nst)
    stages = {"cutflow": dfComp.Histo1D(stageModel, "stage", "w")}
    sels = [(dfComp, n, e) for n, e in SEL.items()]
    # Fake-factor inputs (not plotted by plot.py): CR / SB ID-fail events split by |eta(MM)| bin,
    # {CR,SB}_fail_eta<k>_<var>. The last bin is open-ended. Read by ff_closure.py.
    ff_edges = getattr(cuts, "FF_ETA_EDGES", None)
    if ff_edges:
        for region in ("CR", "SB"):
            for k in range(len(ff_edges) - 1):
                eta_sel = f"std::abs(MM_eta) >= {ff_edges[k]}"
                if k < len(ff_edges) - 2:
                    eta_sel += f" && std::abs(MM_eta) < {ff_edges[k + 1]}"
                sels.append((dfComp, f"{region}_fail_eta{k}",
                             f"ev.region == mergedMuAna::k{region} && !ev.passMergedId && {eta_sel}"))
    if unblinded:
        stages["cutflow_unblind"] = df.Histo1D(stageModel, "stage", "w")
        sels += [(df, n, e) for n, e in SR_SEL.items()]
    # Yields after MET per variant: "variants" (SR removed), MC also "variants_SR" (SR only).
    met = f"ev.stage >= {ns}::kMET"
    yields = {"variants": [dfComp.Filter(f"{met} && {variant_expr(f)}").Sum("w") for f in cuts.VARIANTS.values()]}
    if unblinded:
        yields["variants_SR"] = [df.Filter(f"ev.region == mergedMuAna::kSR && {variant_expr(f)}").Sum("w")
                                 for f in cuts.VARIANTS.values()]
    hists = []
    for base, sel, expr in sels:
        d = base.Filter(expr)
        for role, (_c, _i, label) in roles.items():
            for var, (nb, lo, hi, title) in LEP_VARS.items():
                name = f"{sel}_{role}_{var}"
                hists.append(d.Histo1D((name, f";{label} {title};events", nb, lo, hi), f"{role}_{var}", "w"))
        for var, (_e, nb, lo, hi, title) in evt_vars.items():
            hists.append(d.Histo1D((f"{sel}_{var}", f";{title};events", nb, lo, hi), f"v_{var}", "w"))

    if nProcessed.GetValue() != nExpected:   # runs the event loop
        raise RuntimeError(f"processed {nProcessed.GetValue()} of {nExpected} entries: an input file was skipped")
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fout = ROOT.TFile(args.out, "RECREATE")
    for h in hists:
        h.GetValue().Write()
    cutflows = {}
    for cname, h in stages.items():
        stage = h.GetValue()
        cutflow = ROOT.TH1D(cname, ";;events (stage reached)", nst, 0, nst)
        for s in range(nst):
            cutflow.GetXaxis().SetBinLabel(s + 1, stageName(s))
            cutflow.SetBinContent(s + 1, sum(stage.GetBinContent(b) for b in range(s + 1, nst + 1)))
        cutflow.Write()
        cutflows[cname] = cutflow
    names = list(cuts.VARIANTS)
    for yname, vals in yields.items():
        h = ROOT.TH1D(yname, ";;events after MET", len(names), 0, len(names))
        for i, (n, v) in enumerate(zip(names, vals)):
            h.GetXaxis().SetBinLabel(i + 1, n.strip("_") or "none")
            h.SetBinContent(i + 1, v.GetValue())
        h.Write()
    norm = ROOT.TH1D("sumGenWeights", "", 1, 0, 1)
    norm.SetBinContent(1, sumw)
    norm.Write()
    ROOT.TNamed("cuts", json.dumps(cuts.summary())).Write()
    ROOT.TNamed("dataset", args.dataset).Write()
    print(f"{args.dataset}: {len(files)} files, sumGenWeights={sumw:.6g}")
    cn = list(cutflows)
    print(f"  {'stage':24s} " + " ".join(f"{n:>16s}" for n in cn))
    for s in range(nst):
        print(f"  {stageName(s):24s} " + " ".join(f"{cutflows[n].GetBinContent(s + 1):16.6g}" for n in cn))
    fout.Close()


def arg_parser():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--input", required=True, help="ROOT file or .txt list")
    ap.add_argument("--out", required=True)
    ap.add_argument("--maxFiles", type=int, default=-1)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--year", choices=MERGED_ID_YEARS, default=None,
                    help=f"merged-muon ID model year (default: $MERGED_YEAR, else {MERGED_ID_YEAR_DEFAULT})")
    return ap
