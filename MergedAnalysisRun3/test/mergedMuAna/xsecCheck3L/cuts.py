"""Cuts of the normalisation (cross-section) check: exactly 3 leptons, nothing else.

  3mu   : exactly 3 isolated HighPt|TrkHighPt muons (>= 2 global HighPt), no ID electron
  2e1mu : exactly 1 isolated global HighPt muon + exactly 2 ID electrons
No MET, m(3l), dR, merged-muon ID or pT-ratio cut. Kept: MET filters, the muon trigger and the
leading-muon pT / trigger match (data come from the triggered Muon PDs; plateau).
Object definitions are the same as in ../semiMerged3Mu and ../semiMerged2E1Mu.
Stages (cutflow order): MET filters -> HLT -> N iso mu -> extra HighPt veto -> N ID ele ->
lead mu pT + trig match -> M_4l < M4L_MAX (control region). Edit this file only; Selection3L.h reads every value from it.
"""
# ---------------- objects ----------------
MUON_ISO_FLAG = "passMergedIso"   # HighPt|TrkHighPt, reco pT >= 20, |eta| <= 2.4, merged-pool modiso < 0.1
MUON_KIN = "tuneP"                # columns muon_<MUON_KIN>_pt/eta/phi
MIN_GLOBAL_HIGHPT_3MU = 2         # 3mu: at least this many of the 3 muons global HighPt
ELECTRON_ID_FLAG = "passModifiedHEEPRun3ID"
ELECTRON_PT_MIN = 20.             # electrons counted (2e1mu: exactly 2; 3mu: none) above this pT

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
TRIGGER_PATHS = ["HLT_Mu50", "HLT_CascadeMu100", "HLT_HighPtTkMu100"]
REQUIRE_TRIGGER = True
REQUIRE_TRIG_MATCH = True         # leading muon matched to an object of TRIGGER_PATHS
TRIG_MATCH_DR = 0.1
LEAD_MU_PT_MIN = 52.              # leading muon TuneP pT
# Exactness: veto any OTHER stored HighPt|TrkHighPt muon (iso or not) in this acceptance.
VETO_EXTRA_HIGHPT = True
EXTRA_MU_PT_MIN = 20.             # reco pT
EXTRA_MU_ETA_MAX = 2.4
MET_COLUMN = "met"                # no MET cut; used in M_4l and the blinding

# ---------------- control region ----------------
# M_4l = 3 leptons + missing muon (pT = MET, eta/phi of the MM: 2e1mu the muon, 3mu the muon outside
# the min-dR mumu pair). Plots: <ch> = exact 3l, <ch>_CR = exact 3l and M_4l < M4L_MAX.
M4L_MAX = 200.

# ---------------- blinding ----------------
# Events that could be in either channel's SR are removed for EVERY sample (data never filled):
# a same-flavour lepton pair with dR < BLIND_PAIR_DR, MET > BLIND_MET_MIN and
# |dphi(third lepton, MET)| < BLIND_DPHI_MAX (looser than the real SR).
BLIND_PAIR_DR = 0.3
BLIND_MET_MIN = 50.
BLIND_DPHI_MAX = 0.3


def to_cpp(c):
    """Copy the values above into a C++ xsec3L::Cuts3L instance."""
    for f in MET_FILTERS:
        c.metFilters.push_back(f)
    for p in TRIGGER_PATHS:
        c.triggerPaths.push_back(p)
    c.requireTrigger = REQUIRE_TRIGGER
    c.requireTrigMatch = REQUIRE_TRIG_MATCH
    c.trigMatchDR = TRIG_MATCH_DR
    c.leadMuPtMin = LEAD_MU_PT_MIN
    c.minGlobalHighPt3Mu = MIN_GLOBAL_HIGHPT_3MU
    c.vetoExtraHighPt = VETO_EXTRA_HIGHPT
    c.extraMuPtMin = EXTRA_MU_PT_MIN
    c.extraMuEtaMax = EXTRA_MU_ETA_MAX
    c.elePtMin = ELECTRON_PT_MIN
    c.m4lMax = M4L_MAX
    c.blindPairDR = BLIND_PAIR_DR
    c.blindMetMin = BLIND_MET_MIN
    c.blindDPhiMax = BLIND_DPHI_MAX


def summary():
    return {k: v for k, v in globals().items() if k.isupper()}
