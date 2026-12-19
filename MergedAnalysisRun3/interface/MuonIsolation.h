#ifndef ZprimeTo4l_MergedAnalysisRun3_MuonIsolation_h
#define ZprimeTo4l_MergedAnalysisRun3_MuonIsolation_h

#include <cmath>
#include <cstddef>
#include <vector>

namespace mergedRun3 {
// Inputs retain the ORIGINAL collection ordering, including unstored companions.
struct IsolationMuon {
  double eta = 0., phi = 0., vz = 0., rawIso = 0.;
  double innerEta = 0., innerPhi = 0., innerVz = 0., innerDxyBS = 0.;
  double innerPt = 0., tunePt = 0.;
  bool isoValid = false, tracksValid = false;
  bool highPtId = false;         // HighPt OR TrackerHighPt at the PV; no acceptance.
  bool inResolvedPool = false;   // highPtId + TuneP pT / |eta| acceptance.
  bool inMergedPool = false;     // highPtId + reco pT / |eta| acceptance.
};
struct IsolationResult {
  double sumPt = -999.;
  int neighborIndex = -1;
  bool valid = false;
};

// Companion pools of the eligible neighbor whose inner-track pT is subtracted.
// Study:    HighPt/TrkHighPt ID only (MergedLepton MuonTrackIsolation.h before its
//           acceptance cut was added; it now matches Resolved).
// Resolved: Analysis ResolvedMuCRanalyzer (TuneP pT >= min, |eta| <= max).
// Merged:   Analysis MergedMuCRanalyzer (reco pT >= min, |eta| <= max).
enum class IsoPool { Study, Resolved, Merged };

inline bool inPool(const IsolationMuon& mu, IsoPool pool) {
  switch (pool) {
    case IsoPool::Study: return mu.highPtId;
    case IsoPool::Resolved: return mu.inResolvedPool;
    case IsoPool::Merged: return mu.inMergedPool;
  }
  return false;
}

// Same cone, inclusive boundaries and |dxy(BS)| as reco isolationR03 (TrackExtractor).
inline IsolationResult modifiedIsolation(const std::vector<IsolationMuon>& muons,
                                         std::size_t self, bool beamSpotValid, IsoPool pool) {
  const auto& mu = muons.at(self);
  if (!beamSpotValid || !mu.isoValid) return {};
  IsolationResult result{mu.rawIso, -1, true};
  double highestPt = -1.;
  for (std::size_t j = 0; j < muons.size(); ++j) {
    const auto& other = muons[j];
    if (j == self || !other.tracksValid || !inPool(other, pool)) continue;
    const double dphi = std::remainder(mu.phi - other.innerPhi, 2. * std::acos(-1.));
    const double deta = mu.eta - other.innerEta;
    const double dr2 = deta * deta + dphi * dphi;
    if (dr2 > 0.09 || dr2 < 0.0001 || std::abs(mu.vz - other.innerVz) > 0.2 ||
        std::abs(other.innerDxyBS) > 0.1) continue;
    if (other.tunePt > highestPt) {
      highestPt = other.tunePt;
      result.neighborIndex = static_cast<int>(j);
    }
  }
  if (result.neighborIndex >= 0) result.sumPt -= muons[result.neighborIndex].innerPt;
  return result;  // Negative isolation is intentionally retained.
}
}  // namespace mergedRun3
#endif
