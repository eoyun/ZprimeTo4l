#ifndef ZprimeTo4l_MergedAnalysisRun3_NtupleSchema_h
#define ZprimeTo4l_MergedAnalysisRun3_NtupleSchema_h

namespace mergedRun3::schema {
inline constexpr int version = 4;  // Electron HEEP V70/modHEEP/modHEEP Run-3 + three muon modiso pools.
inline constexpr float missing = -999.f;
// All arrays in a block have identical length; index is the MiniAOD source index.
// pt/eta/phi/mass are the unmodified pat object p4. TuneP is stored separately.
inline constexpr const char* muonFloats[] = {
    "pt", "eta", "phi", "mass", "energy", "vz",
    "tuneP_pt", "tuneP_eta", "tuneP_phi", "tuneP_relPtError",
    "inner_pt", "inner_eta", "inner_phi", "inner_vz", "inner_dxyBS", "dxy", "dz",
    "outer_pt", "outer_eta", "outer_phi", "global_pt", "global_eta", "global_phi",
    "best_pt", "best_eta", "best_phi", "normChi2_global", "normChi2_inner", "validFraction",
    "trackiso", "modifiedtrackiso", "relIsoStudy", "modifiedIsoRun2", "relIsoRun2",
    "modifiedIsoMerged", "relIsoMerged", "pfrelIso04",
    "em", "emS9", "emS25", "emMax", "had", "hadS9", "hadMax", "ho", "hoS9",
    "segCompatibility", "caloCompatibility", "chi2LocalPosition", "trkKink", "glbKink"};
inline constexpr const char* muonInts[] = {
    "index", "charge", "isHighPt", "isTrackerHighPt", "passMergedBaseline", "passResolved",
    "passResolvedAcceptance", "passMergedAcceptance", "passMergedIso", "passStudyIso",
    "isGlobal", "isTracker", "isPF", "isLoose", "isMedium", "isTight",
    "trackIsoValid", "modifiedIsoValid", "pfIsoValid", "energyValid", "qualityValid", "matchesValid",
    "tuneP_valid", "inner_valid", "outer_valid", "global_valid", "best_valid",
    "isoNeighborStudy", "isoNeighborRun2", "isoNeighborMerged",
    "numOfMatchedStations", "numOfChambers", "nMatches",
    "nValidMuonHits", "nValidPixelHits", "trkLayers", "pixelLayers",
    // Remaining isHighPtMuon inputs, so both HighPt IDs can be recomputed offline.
    "tuneP_nValidMuonHits", "expectedMatchedStations", "stationMask", "nMatchedRPCLayers"};
// Modified-HEEP (Run-2 ModifiedHEEP package) ValueMap variables: {branch, producer label}.
struct ValueMapName { const char* branch; const char* label; };
inline constexpr ValueMapName electronModHeepMaps[] = {
    {"modTrkIso", "eleTrkPtIso"},
    {"union5x5covIeIe", "union5x5covIeIe"}, {"union5x5covIeIp", "union5x5covIeIp"},
    {"union5x5covIpIp", "union5x5covIpIp"}, {"union5x5dEtaIn", "union5x5dEtaIn"},
    {"union5x5dPhiIn", "union5x5dPhiIn"}, {"union5x5Energy", "union5x5Energy"},
    {"dEtaInSeed2nd", "dEtaInSeed2nd"}, {"dPhiInSC2nd", "dPhiInSC2nd"}, {"dPerpIn", "dPerpIn"},
    {"alphaTrack", "alphaTrack"}, {"alphaCalo", "alphaCalo"}, {"normDParaIn", "normalizedDParaIn"}};
inline constexpr const char* electronFloats[] = {
    "pt", "eta", "phi", "mass", "energy", "et", "etaSC", "r9", "hOverE", "sigmaIetaIeta",
    "dEtaInSeed", "dPhiIn", "e2x5", "e5x5", "trackIso", "ecalIso", "hcalIso", "dxy", "dz",
    "modEcalHcalIso", "modEcalHcalIsoRun3",
    "modTrkIso", "union5x5covIeIe", "union5x5covIeIp", "union5x5covIpIp", "union5x5dEtaIn",
    "union5x5dPhiIn", "union5x5Energy", "dEtaInSeed2nd", "dPhiInSC2nd", "dPerpIn",
    "alphaTrack", "alphaCalo", "normDParaIn"};
inline constexpr const char* electronInts[] = {
    "index", "charge", "gsfTrackValid", "ecalDriven", "missingHits", "passRun2Pt", "seedGain",
    "passHeepV70", "heepV70Bitmap", "passModHeep", "modHeepBitmap",
    "passModifiedHEEPRun3ID", "bitmapModifiedHEEPRun3ID", "addGsfIdx"};
}  // namespace mergedRun3::schema
#endif
