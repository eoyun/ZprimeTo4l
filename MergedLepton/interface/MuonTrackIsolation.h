#ifndef ZprimeTo4l_MergedLepton_MuonTrackIsolation_h
#define ZprimeTo4l_MergedLepton_MuonTrackIsolation_h

#include <cmath>
#include <vector>
#include "DataFormats/BeamSpot/interface/BeamSpot.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/MuonReco/interface/Muon.h"
#include "DataFormats/MuonReco/interface/MuonSelectors.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/VertexReco/interface/Vertex.h"

namespace mergedMuonIso {
// Shared with Analysis/MuonCorrectionHelper::checkIso. Mirrors the reco
// TrackExtractor (MIsoTrackExtractorBlock) used for isolationR03().sumPt:
// 0.01 <= dR <= 0.3, |dz| <= 0.2, |dxy(BS)| <= 0.1 (all boundaries inclusive).
inline bool checkIso(const reco::Muon& mu, const reco::Track& trk,
                     const reco::BeamSpot& bs) {
  const double dr2 = reco::deltaR2(mu.eta(), mu.phi(), trk.eta(), trk.phi());
  if (dr2 > 0.09 || dr2 < 0.0001) return false;
  if (std::abs(mu.vz() - trk.vz()) > 0.2) return false;
  if (std::abs(trk.dxy(bs.position())) > 0.1) return false;
  return true;
}

// Absolute modified R03 isolation (GeV), computed once per input muon.
// As in the Analysis boosted-isolation loops, subtract only ONE candidate:
// highest TuneP pT among tracks passing checkIso, using its inner-track pT.
// Companions must pass highPt OR trackerHighPt ID at the supplied PV and the
// ResolvedMuCRanalyzer acceptance (TuneP pT >= ptMin, reco |eta| <= etaMax),
// i.e. the same pool as MergedAnalysisRun3 modifiedIsoRun2.
// No acceptance cut or ID requirement on the target muon.
// Invalid isolation or missing beam spot/PV -> -999; no companion -> raw iso.
// Negative corrected values are retained, matching the Analysis convention.
template <typename MuonCollection>
std::vector<float> modifiedTrackIsoValues(const MuonCollection& muons,
                                          const reco::BeamSpot* bs,
                                          const reco::Vertex* pv,
                                          double ptMin = 20., double etaMax = 2.4) {
  std::vector<float> values(muons.size(), -999.f);
  if (!bs || !pv) return values;
  for (unsigned i = 0; i < muons.size(); ++i) {
    const auto& mu = muons[i];
    if (!mu.isIsolationValid()) continue;
    values[i] = mu.isolationR03().sumPt;
    double highestPt = -1.;
    double subtractPt = 0.;
    for (unsigned j = 0; j < muons.size(); ++j) {
      if (i == j) continue;
      const auto& other = muons[j];
      const auto inner = other.innerTrack();
      const auto tuneP = other.tunePMuonBestTrack();
      if (inner.isNull() || !inner.isAvailable() ||
          tuneP.isNull() || !tuneP.isAvailable()) continue;
      if (tuneP->pt() < ptMin || std::abs(other.eta()) > etaMax) continue;
      if (!muon::isHighPtMuon(other, *pv) && !muon::isTrackerHighPtMuon(other, *pv)) continue;
      if (!checkIso(mu, *inner, *bs)) continue;
      if (tuneP->pt() > highestPt) {
        highestPt = tuneP->pt();
        subtractPt = inner->pt();
      }
    }
    values[i] -= subtractPt;
  }
  return values;
}
}  // namespace mergedMuonIso
#endif
