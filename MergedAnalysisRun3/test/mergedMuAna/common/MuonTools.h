#ifndef ZprimeTo4l_MergedAnalysisRun3_MuonTools_h
#define ZprimeTo4l_MergedAnalysisRun3_MuonTools_h
// Helpers shared by the semi-merged channel selections (no cut values, no event logic).
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include "ROOT/RVec.hxx"

namespace mergedMuAna {
using ROOT::VecOps::RVec;

// Region after the MET cut: 0 = none, 1 = SR, 2 = CR (dphi window), 3 = sideband (beyond CR).
enum Region : int { kNoRegion = 0, kSR = 1, kCR = 2, kSB = 3 };

inline bool matchesVersion(const std::string& name, const std::string& base) {
  const auto prefix = base + "_v";
  return name.size() > prefix.size() && name.compare(0, prefix.size(), prefix) == 0 &&
         std::all_of(name.begin() + prefix.size(), name.end(), [](char c) { return c >= '0' && c <= '9'; });
}
// Any accepted version of any listed path.
inline bool anyAccepted(const RVec<std::string>& names, const RVec<int>& status,
                        const std::vector<std::string>& bases) {
  for (std::size_t i = 0; i < names.size(); ++i)
    if (status[i] == 1)
      for (const auto& b : bases) if (matchesVersion(names[i], b)) return true;
  return false;
}
// Every listed filter must exist and be accepted (exact names, e.g. Flag_goodVertices).
inline bool allFiltersPass(const RVec<std::string>& names, const RVec<int>& status,
                           const std::vector<std::string>& filters) {
  for (const auto& f : filters) {
    bool ok = false;
    for (std::size_t i = 0; i < names.size(); ++i) if (names[i] == f) { ok = status[i] == 1; break; }
    if (!ok) return false;
  }
  return true;
}
inline float deltaPhi(float a, float b) { return std::remainder(a - b, 6.283185307f); }
inline float deltaR2(float e1, float p1, float e2, float p2) {
  const float de = e1 - e2, dp = deltaPhi(p1, p2);
  return de * de + dp * dp;
}

// Trigger object within dR < maxDR of (eta, phi) that fired any of the listed paths.
inline bool trigMatched(const RVec<float>& toEta, const RVec<float>& toPhi, const RVec<int>& toPathOffsets,
                        const RVec<std::string>& toPaths, const std::vector<std::string>& paths,
                        double maxDR, float eta, float phi) {
  const float dr2max = maxDR * maxDR;
  for (std::size_t o = 0; o < toEta.size(); ++o) {
    if (deltaR2(toEta[o], toPhi[o], eta, phi) >= dr2max) continue;
    for (int p = toPathOffsets[o]; p < toPathOffsets[o + 1]; ++p)
      for (const auto& b : paths) if (matchesVersion(toPaths[p], b)) return true;
  }
  return false;
}

// Any HighPt|TrkHighPt muon not in `used` with reco pT >= ptMin and |reco eta| <= etaMax.
inline bool hasExtraHighPt(const RVec<int>& isHighPt, const RVec<int>& isTrkHighPt, const RVec<float>& recoPt,
                           const RVec<float>& recoEta, const std::vector<int>& used, double ptMin, double etaMax) {
  for (std::size_t i = 0; i < recoPt.size(); ++i) {
    if (std::find(used.begin(), used.end(), (int)i) != used.end()) continue;
    if ((isHighPt[i] == 1 || isTrkHighPt[i] == 1) && recoPt[i] >= ptMin && std::abs(recoEta[i]) <= etaMax)
      return true;
  }
  return false;
}

struct P4 { double px = 0., py = 0., pz = 0., e = 0.; };
constexpr double kMuMass = 0.1056583745, kEleMass = 0.00051099895;
inline P4 lepP4(float pt, float eta, float phi, double m) {
  P4 v{pt * std::cos(phi), pt * std::sin(phi), pt * std::sinh(eta), 0.};
  v.e = std::sqrt(v.px * v.px + v.py * v.py + v.pz * v.pz + m * m);
  return v;
}
inline P4 muP4(float pt, float eta, float phi) { return lepP4(pt, eta, phi, kMuMass); }
inline P4 eleP4(float pt, float eta, float phi) { return lepP4(pt, eta, phi, kEleMass); }
inline P4 metP4(float pt, float phi) { return {pt * std::cos(phi), pt * std::sin(phi), 0., pt}; }
inline P4 operator+(P4 a, const P4& b) { a.px += b.px; a.py += b.py; a.pz += b.pz; a.e += b.e; return a; }
inline double ptOf(const P4& v) { return std::sqrt(v.px * v.px + v.py * v.py); }
inline double mass(const P4& v) { return std::sqrt(std::max(0., v.e * v.e - v.px * v.px - v.py * v.py - v.pz * v.pz)); }
// ROOT LorentzVector::Mt(): sqrt(E^2 - pz^2), as used for mT(3mu + MET) in Run 2.
inline double mtLorentz(const P4& v) { return std::sqrt(std::max(0., v.e * v.e - v.pz * v.pz)); }
}  // namespace mergedMuAna
#endif
