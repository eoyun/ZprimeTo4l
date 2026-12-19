import FWCore.ParameterSet.Config as cms

from RecoEgamma.ElectronIdentification.Identification.heepElectronID_tools import HEEP_WorkingPoint_V1
from ZprimeTo4l.ModifiedHEEPRun3.Identification.modifiedHeepElectronID_tools import configureModifiedHEEPElectronID
from RecoEgamma.ElectronIdentification.Identification.heepElectronID_HEEPV70_cff import WP_HEEP70_EB,WP_HEEP70_EE
import copy

idName = "ModifiedHEEPRun3ID"
WP_modHEEP_EB = copy.deepcopy(WP_HEEP70_EB)
WP_modHEEP_EB.idName = str(idName)
WP_modHEEP_EE = copy.deepcopy(WP_HEEP70_EE)
WP_modHEEP_EE.idName = str(idName)
WP_modHEEP_EE.dEtaInSeedCut = 0.01  # Common EE threshold for dEtaInSeed OR dPerpIn.
WP_modHEEP_EE.full5x5SigmaIEtaIEtaCut = 0.1

# --- modHEEP Run3 cut change log ------------------------------------------
# 2026-11-27: trkIso (cutflow #7) loosened from 5 GeV (HEEP V70) -> 10 GeV,
#             flat (slope=0) for both EB and EE. Files produced from this
#             date carry the tag below so they are distinguishable from the
#             earlier 5 GeV production.
# 2026-12-03: additional (2nd) track pT threshold addTrkMinPt lowered 10 -> 5 GeV
#             (ModifiedHEEPRun3/python/ModifiedElectronTrackIsolations_cfi.py, EB & EE).
#             Changes which electrons get a 2nd track, hence cuts #2 dEtaInSeed,
#             #5 E2x5/E5x5 bypass, #7 trkIso and #8 ECAL iso. trkIso stays 10 GeV.
modHeepRun3CutTag = "2026-12-03_trkIso10_addTrkPt5"
WP_modHEEP_EB.trkIsoConstTerm = 10.  # was 5.0 (HEEP V70); loosened 2026-11-27
WP_modHEEP_EE.trkIsoConstTerm = 10.  # was 5.0 (HEEP V70); loosened 2026-11-27
# --------------------------------------------------------------------------

ModifiedHEEPRun3ID = configureModifiedHEEPElectronID(idName, WP_modHEEP_EB, WP_modHEEP_EE)
ModifiedHEEPRun3ID.isPOGApproved = cms.untracked.bool(False)
