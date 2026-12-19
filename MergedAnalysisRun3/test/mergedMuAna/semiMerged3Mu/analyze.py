#!/usr/bin/env python3
"""Semi-merged 3mu channel (2 resolved mu + merged mu + MET) -> histograms (LCG_104 PyROOT, no CMSSW).

python3 analyze.py --dataset Muon_C --input ../common/condor/filelists/Muon_C.txt --out test.root
Histograms are filled with genWeight (MC) or 1 (data); xsec/lumi scaling happens in plot.py.
Cut values: cuts.py. Event logic: Selection3Mu.h. Shared machinery: ../common/anatools.py.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))   # condor: everything sits next to this file

import anatools  # noqa: E402
import cuts  # noqa: E402

NS = "semi3Mu"
MU = f"muon_{cuts.MUON_KIN}"
# name -> (column prefix, index field of ev, axis label)
ROLES = {"M1": (MU, "m1", "resolved #mu_{1}"), "M2": (MU, "m2", "resolved #mu_{2}"), "MM": (MU, "mm", "merged #mu")}
# name -> (expression, nbins, lo, hi, x title)
EVT_VARS = {
    "m3mu":    ("ev.m3mu",    100, 0., 2000., "m(3#mu) [GeV]"),
    "mt":      ("ev.mt",      100, 0., 2500., "m_{T}(3#mu+MET) [GeV]"),
    "m4mu":    ("ev.m4mu",    150, 0., 3000., "m(3#mu+#mu_{miss}) [GeV]"),
    "mPair":   ("ev.mPair",   100, 0., 200., "m(#mu_{1}#mu_{2}) [GeV]"),
    "mPairLow": ("ev.mPair",  100, 0., 20., "m(#mu_{1}#mu_{2}) [GeV]"),
    "met_pt":  ("metPt",      100, 0., 1000., "MET [GeV]"),
    "met_phi": ("metPhi",     64, -3.2, 3.2, "MET #phi"),
    "dphi":    ("ev.dphi",    64, -3.2, 3.2, "#Delta#phi(merged #mu, MET)"),
    "pairDR":  ("ev.pairDR",  200, 0., 1., "#DeltaR(#mu_{1}, #mu_{2})"),
    "pairDRWide": ("ev.pairDR", 100, 0., 5., "#DeltaR(#mu_{1}, #mu_{2})"),
    "mmScore": ("ev.mmScore", 50, 0., 1., "merged #mu BDT score"),
    "ratioPt": ("ev.ratioPt", 50, 0., 5., "p_{T}(3#mu) / MET"),
    "nPV":     ("nPV",        80, 0., 80., "N_{PV}"),
}
SELECTIONS, SR_SELECTIONS = anatools.selections(NS, cuts.VARIANTS)
PLOT_VARS = anatools.plot_vars(ROLES, EVT_VARS)
LABEL = "3#mu"
SELECT = f"""semi3Mu::select3Mu(gCuts,
    filter_names, filter_status, hlt_names, hlt_status,
    {MU}_pt, {MU}_eta, {MU}_phi,
    muon_{cuts.MUON_ISO_FLAG}, muon_isHighPt, muon_isTrackerHighPt,
    muon_pt, muon_eta, electron_{cuts.ELECTRON_VETO_FLAG},
    trigObj_eta, trigObj_phi, trigObj_pathOffsets, trigObj_paths,
    metPt, metPhi, gMergedMuBDT,
    muon_emS25, muon_hadS9, muon_hoS9, muon_em, muon_had)"""


if __name__ == "__main__":
    anatools.run(anatools.arg_parser().parse_args(), HERE, cuts, NS, "Selection3Mu.h", "Cuts3Mu",
                 SELECT, ROLES, EVT_VARS)
