"""ALL selection cuts of the semi-merged 3mu channel (2 resolved mu + merged mu + MET) live here.

Edit this file only; Selection3Mu.h reads every value from it.
Reference: Analysis/plugins/MergedMuCRanalyzer.cc (Run 2, nHighPtMuons==3 branch).
Stages (cutflow order): MET filters -> HLT -> N iso mu -> extra HighPt veto ->
lead pT + trig match -> ele veto -> m(3mu) -> collimated pair -> MET -> dphi region.
Merged-muon ID and the Run-2 pT ratio are flags; VARIANTS picks the combinations to plot.
"""

# ---------------- muon object ----------------
# Ntuple flag used as "isolated HighPt muon". passMergedIso = HighPt|TrkHighPt, reco pT >= 20,
# |eta| <= 2.4, modified iso (merged pool) / TuneP pT < 0.1, as in MergedMuCRanalyzer.
# Alternative: "passResolved" (TuneP pT acceptance, ResolvedMuCRanalyzer pool).
MUON_ISO_FLAG = "passMergedIso"
# Kinematics used for every p4 / dR / trigger match (Run 2: TuneP).
MUON_KIN = "tuneP"   # columns muon_<MUON_KIN>_pt/eta/phi

# ---------------- event ----------------
# Run-3 recommended MET filters (exact names in filter_names). [] disables.
MET_FILTERS = [
    "Flag_goodVertices",
    "Flag_globalSuperTightHalo2016Filter",
    "Flag_EcalDeadCellTriggerPrimitiveFilter",
    "Flag_BadPFMuonFilter",
    "Flag_BadPFMuonDzFilter",
    "Flag_hfNoisyHitsFilter",
    "Flag_eeBadScFilter",
    "Flag_ecalBadCalibFilter",
]
# OR of single high-pT muon paths (Run 2: Mu50 | TkMu50). Unversioned names.
TRIGGER_PATHS = ["HLT_Mu50", "HLT_CascadeMu100", "HLT_HighPtTkMu100"]
REQUIRE_TRIGGER = True
REQUIRE_TRIG_MATCH = True     # leading muon matched to an object of TRIGGER_PATHS
TRIG_MATCH_DR = 0.1

N_ISO_MUONS = 3               # exactly this many isolated HighPt|TrkHighPt muons
MIN_GLOBAL_HIGHPT = 2         # of which at least this many pass global HighPt

# Veto: any OTHER stored HighPt|TrkHighPt muon (iso or not) in this acceptance.
# (Replaces the Run-2 non-HighPt tracker-muon veto, not possible with this ntuple.)
VETO_EXTRA_HIGHPT = True
EXTRA_MU_PT_MIN = 20.         # reco pT
EXTRA_MU_ETA_MAX = 2.4

LEAD_PT_MIN = 52.             # leading TuneP pT

# Veto any electron passing this ntuple flag (Run 2: modifiedHeepElectronID).
VETO_ELECTRON = True
ELECTRON_VETO_FLAG = "passModHeep"   # or "passModifiedHEEPRun3ID", "passHeepV70"

M3MU_MIN = 50.                # m(3mu) >= this
# MM choice. True: the global HighPt muon with the highest merged-ID BDT score is the MM, the other two
# form the resolved pair. False: the resolved pair is the min-dR pair, the MM is the remaining muon.
MM_BY_BDT = False
PAIR_DR_MAX = 99.            # resolved pair dR(TuneP) < this (99 = no cut, as Run-2 merged-electron)
MET_MIN = 50.                 # MET pT > this (no corrections -> tpMET == MET)
MET_COLUMN = "met"            # met_pt/met_phi (PAT default, Type-1). e.g. "met_type1XY", "puppiMet"

# ---------------- merged muon flags (compared through VARIANTS) ----------------
# Merged-muon ID (XGBoost) on the MM candidate: score > MERGED_ID_WP.
# Model path relative to this directory (condor: the file is transferred next to analyze.py).
# {year} = analyze.py --year, else $MERGED_YEAR, else 2024 (anatools.MERGED_ID_YEARS: 2022preEE/2024/2025).
MERGED_ID_MODEL = "../../../data/{year}_MergedMuon.json"
MERGED_ID_WP = 0.633
# Run-2 cut: RATIO_PT_LO < pT(3mu)/MET < RATIO_PT_HI (MergedMuCRanalyzer ratioThresLo/Hi).
RATIO_PT_LO = 0.5
RATIO_PT_HI = 1.5

# ---------------- regions (after MET cut) ----------------
# |dphi(MM, MET)| < SR_DPHI_MAX -> SR ; < CR_DPHI_MAX -> CR ; else SB.
SR_DPHI_MAX = 0.3
CR_DPHI_MAX = 0.6
# Fake-factor binning: CR/SB ID-fail histograms are also filled per |eta(MM)| bin (last bin open-ended).
FF_ETA_EDGES = [0., 0.8, 1.5, 2.4]

# Requirement combinations applied on top of MET (and each region). Histogram names get the
# suffix, e.g. met_ID_m4mu, SR_ID_Rpt_mt. Flags: "mergedId", "ratioPt".
VARIANTS = {
    "":        [],
    "_ID":     ["mergedId"],
    "_Rpt":    ["ratioPt"],
    "_ID_Rpt": ["mergedId", "ratioPt"],
}

# Data events in the SR are removed before ANY histogram/cutflow is filled.
BLIND_SR = True


def to_cpp(c):
    """Copy the values above into a C++ semi3Mu::Cuts3Mu instance."""
    for f in MET_FILTERS:
        c.metFilters.push_back(f)
    for p in TRIGGER_PATHS:
        c.triggerPaths.push_back(p)
    c.requireTrigger = REQUIRE_TRIGGER
    c.requireTrigMatch = REQUIRE_TRIG_MATCH
    c.trigMatchDR = TRIG_MATCH_DR
    c.nIsoMuons = N_ISO_MUONS
    c.minGlobalHighPt = MIN_GLOBAL_HIGHPT
    c.vetoExtraHighPt = VETO_EXTRA_HIGHPT
    c.extraMuPtMin = EXTRA_MU_PT_MIN
    c.extraMuEtaMax = EXTRA_MU_ETA_MAX
    c.leadPtMin = LEAD_PT_MIN
    c.vetoElectron = VETO_ELECTRON
    c.m3muMin = M3MU_MIN
    c.pairDRMax = PAIR_DR_MAX
    c.mmByBdt = MM_BY_BDT
    c.metMin = MET_MIN
    c.mergedIdWP = MERGED_ID_WP
    c.ratioPtLo = RATIO_PT_LO
    c.ratioPtHi = RATIO_PT_HI
    c.srDPhiMax = SR_DPHI_MAX
    c.crDPhiMax = CR_DPHI_MAX
    return c


def summary():
    return {k: v for k, v in globals().items() if k.isupper()}
