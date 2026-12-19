"""ALL selection cuts of the semi-merged 2e1mu channel (2 resolved e + merged mu + MET) live here.

Edit this file only; Selection2E1Mu.h reads every value from it.
No Run-2 analyzer for this final state: same structure as the 3mu channel, pair made of electrons.
Stages (cutflow order): MET filters -> HLT -> exactly 1 iso global HighPt mu (= MM) ->
extra HighPt veto -> MM pT + trig match -> exactly 2 ID electrons -> conversion veto -> m(ee mu) -> collimated ee ->
MET -> dphi region.
Merged-muon ID and the pT ratio are flags; VARIANTS picks the combinations to plot.
"""

# ---------------- muon object (the MM) ----------------
# Exactly 1 muon passing MUON_ISO_FLAG (HighPt|TrkHighPt + merged-pool modiso), and it must be
# global HighPt.
MUON_ISO_FLAG = "passMergedIso"
MUON_KIN = "tuneP"   # columns muon_<MUON_KIN>_pt/eta/phi

# ---------------- electron object ----------------
# Kinematics electron_pt/eta/phi (no correction). Stored electrons are already |etaSC| < 2.5
# outside 1.4442-1.566.
ELECTRON_ID_FLAG = "passModifiedHEEPRun3ID"   # or "passModHeep", "passHeepV70"
ELECTRON_PT_MIN = 20.         # electron pT > this
N_ELECTRONS = 2               # exactly this many ID electrons (no additional ID electron)
# Conversion veto on the two resolved electrons: missing inner hits <= this (HEEP allows 1; 99 = off).
ELE_MAX_MISSING_HITS = 0

# ---------------- event ----------------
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
# Muon triggers only; the MM is matched to a trigger object.
TRIGGER_PATHS = ["HLT_Mu50", "HLT_CascadeMu100", "HLT_HighPtTkMu100"]
REQUIRE_TRIGGER = True
REQUIRE_TRIG_MATCH = True
TRIG_MATCH_DR = 0.1
MU_PT_MIN = 52.               # MM TuneP pT

# Veto: any OTHER stored HighPt|TrkHighPt muon (iso or not) in this acceptance.
VETO_EXTRA_HIGHPT = True
EXTRA_MU_PT_MIN = 20.         # reco pT
EXTRA_MU_ETA_MAX = 2.4

M2E1MU_MIN = 50.              # m(ee mu) >= this
EE_PAIR_DR_MAX = 99.         # dR(e1, e2) < this (99 = no cut, as Run-2 merged-electron)
MET_MIN = 50.                 # MET pT > this
MET_COLUMN = "met"            # met_pt/met_phi (PAT default, Type-1)

# ---------------- merged muon flags (compared through VARIANTS) ----------------
# {year} = analyze.py --year, else $MERGED_YEAR, else 2024 (anatools.MERGED_ID_YEARS: 2022preEE/2024/2025).
MERGED_ID_MODEL = "../../../data/{year}_MergedMuon.json"
MERGED_ID_WP = 0.633
# RATIO_PT_LO < pT(ee mu)/MET < RATIO_PT_HI (Run-2 3mu values).
RATIO_PT_LO = 0.5
RATIO_PT_HI = 1.5

# ---------------- regions (after MET cut) ----------------
# |dphi(MM, MET)| < SR_DPHI_MAX -> SR ; < CR_DPHI_MAX -> CR ; else SB.
SR_DPHI_MAX = 0.3
CR_DPHI_MAX = 0.6
# Fake-factor binning: CR/SB ID-fail histograms are also filled per |eta(MM)| bin (last bin open-ended).
FF_ETA_EDGES = [0., 0.8, 1.5, 2.4]

# Requirement combinations on top of MET (and each region); histogram-name suffix -> flags.
VARIANTS = {
    "":        [],
    "_ID":     ["mergedId"],
    "_Rpt":    ["ratioPt"],
    "_ID_Rpt": ["mergedId", "ratioPt"],
}

# Data events in the SR are removed before ANY histogram/cutflow is filled.
BLIND_SR = True


def to_cpp(c):
    """Copy the values above into a C++ semi2E1Mu::Cuts2E1Mu instance."""
    for f in MET_FILTERS:
        c.metFilters.push_back(f)
    for p in TRIGGER_PATHS:
        c.triggerPaths.push_back(p)
    c.requireTrigger = REQUIRE_TRIGGER
    c.requireTrigMatch = REQUIRE_TRIG_MATCH
    c.trigMatchDR = TRIG_MATCH_DR
    c.muPtMin = MU_PT_MIN
    c.vetoExtraHighPt = VETO_EXTRA_HIGHPT
    c.extraMuPtMin = EXTRA_MU_PT_MIN
    c.extraMuEtaMax = EXTRA_MU_ETA_MAX
    c.nElectrons = N_ELECTRONS
    c.elePtMin = ELECTRON_PT_MIN
    c.eleMaxMissingHits = ELE_MAX_MISSING_HITS
    c.m2e1muMin = M2E1MU_MIN
    c.eePairDRMax = EE_PAIR_DR_MAX
    c.metMin = MET_MIN
    c.mergedIdWP = MERGED_ID_WP
    c.ratioPtLo = RATIO_PT_LO
    c.ratioPtHi = RATIO_PT_HI
    c.srDPhiMax = SR_DPHI_MAX
    c.crDPhiMax = CR_DPHI_MAX
    return c


def summary():
    return {k: v for k, v in globals().items() if k.isupper()}
