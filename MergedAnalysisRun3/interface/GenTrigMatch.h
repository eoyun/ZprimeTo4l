#ifndef ZprimeTo4l_MergedAnalysisRun3_GenTrigMatch_h
#define ZprimeTo4l_MergedAnalysisRun3_GenTrigMatch_h

#include "ZprimeTo4l/MergedAnalysisRun3/interface/HighPtMuonTrigger.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

// Gen lepton <-> HLT trigger object matching on the flat ntuple. Templated on the container
// type so the same code runs on std::vector (unit test) and ROOT::RVec (RDataFrame).
namespace mergedRun3 {
// paths[i] ends in filters[i]. Paths are unversioned (HLT_Mu50).
// objTypes follow trigger::TriggerObjectType: 81 photon, 82 electron, 83 muon.
struct TrigGroup {
  std::vector<std::string> paths, filters;
  std::vector<int> objTypes;
};

// One entry per gen lepton, in input order. -1 = no matched object / no ΔR.
struct GenTrigMatchResult {
  std::vector<int> matchedFilter, matchedPath, objFilter, objPath, sharedFilter;
  std::vector<float> dRFilter, dRPath;
  bool eventPass = false;
};

inline float genTrigDeltaR(float eta1, float phi1, float eta2, float phi2) {
  const float dPhi = std::remainder(phi1 - phi2, 6.283185307f);  // wrapped into [-pi, pi]
  const float dEta = eta1 - eta2;
  return std::sqrt(dEta * dEta + dPhi * dPhi);
}

// Same rule as HighPtMuonTrigger: any accepted _v<digits> version of any group path wins.
template <class StrV, class IntV>
bool trigGroupEventPass(const TrigGroup& group, const StrV& names, const IntV& status) {
  if (names.size() != status.size()) throw std::invalid_argument("HLT names/status size mismatch");
  for (std::size_t i = 0; i < names.size(); ++i) {
    if (status[i] != 1) continue;
    for (const auto& base : group.paths)
      if (matchesTriggerVersion(names[i], base)) return true;
  }
  return false;
}

namespace genTrigDetail {
template <class IntV>
void checkOffsets(const IntV& off, std::size_t nObj, std::size_t nContent, const char* what) {
  if (off.size() != nObj + 1 || off[0] != 0 || std::size_t(off[nObj]) != nContent)
    throw std::invalid_argument(std::string("inconsistent trigger-object offsets: ") + what);
  for (std::size_t i = 0; i < nObj; ++i)
    if (off[i] > off[i + 1]) throw std::invalid_argument(std::string("decreasing offsets: ") + what);
}

template <class V, class IntV, class Pred>
bool anyInObject(const V& content, const IntV& off, std::size_t obj, Pred pred) {
  for (int k = off[obj]; k < off[obj + 1]; ++k)
    if (pred(content[k])) return true;
  return false;
}
}  // namespace genTrigDetail

// Closest trigger object within dRMax (strict) that has an accepted type and
// (a) one of group.filters as a filter label, or (b) a versioned group path.
// One object may serve several gen leptons (merged topology); sharedFilter marks it.
template <class GenF, class TrigF, class IntV, class StrV>
GenTrigMatchResult matchGenToTrig(const TrigGroup& group, float dRMax,
                                  const GenF& genEta, const GenF& genPhi,
                                  const TrigF& trigEta, const TrigF& trigPhi,
                                  const IntV& types, const IntV& typeOffsets,
                                  const StrV& labels, const IntV& labelOffsets,
                                  const StrV& paths, const IntV& pathOffsets,
                                  const StrV& hltNames, const IntV& hltStatus) {
  if (group.paths.size() != group.filters.size())
    throw std::invalid_argument("TrigGroup paths/filters size mismatch");
  if (genEta.size() != genPhi.size()) throw std::invalid_argument("gen eta/phi size mismatch");
  if (trigEta.size() != trigPhi.size()) throw std::invalid_argument("trigObj eta/phi size mismatch");
  const std::size_t nObj = trigEta.size();
  genTrigDetail::checkOffsets(typeOffsets, nObj, types.size(), "types");
  genTrigDetail::checkOffsets(labelOffsets, nObj, labels.size(), "labels");
  genTrigDetail::checkOffsets(pathOffsets, nObj, paths.size(), "paths");

  std::vector<char> hasFilter(nObj, 0), hasPath(nObj, 0);
  for (std::size_t i = 0; i < nObj; ++i) {
    const bool typeOk = genTrigDetail::anyInObject(types, typeOffsets, i, [&](int t) {
      return std::find(group.objTypes.begin(), group.objTypes.end(), t) != group.objTypes.end();
    });
    if (!typeOk) continue;
    hasFilter[i] = genTrigDetail::anyInObject(labels, labelOffsets, i, [&](const std::string& l) {
      return std::find(group.filters.begin(), group.filters.end(), l) != group.filters.end();
    });
    hasPath[i] = genTrigDetail::anyInObject(paths, pathOffsets, i, [&](const std::string& p) {
      for (const auto& base : group.paths)
        if (matchesTriggerVersion(p, base)) return true;
      return false;
    });
  }

  const std::size_t nGen = genEta.size();
  GenTrigMatchResult r;
  r.objFilter.assign(nGen, -1); r.objPath.assign(nGen, -1);
  r.dRFilter.assign(nGen, -1.f); r.dRPath.assign(nGen, -1.f);
  for (std::size_t j = 0; j < nGen; ++j) {
    for (std::size_t i = 0; i < nObj; ++i) {
      if (!hasFilter[i] && !hasPath[i]) continue;
      const float dR = genTrigDeltaR(genEta[j], genPhi[j], trigEta[i], trigPhi[i]);
      if (!(dR < dRMax)) continue;
      if (hasFilter[i] && (r.objFilter[j] < 0 || dR < r.dRFilter[j])) { r.objFilter[j] = int(i); r.dRFilter[j] = dR; }
      if (hasPath[i] && (r.objPath[j] < 0 || dR < r.dRPath[j])) { r.objPath[j] = int(i); r.dRPath[j] = dR; }
    }
  }
  r.matchedFilter.resize(nGen); r.matchedPath.resize(nGen); r.sharedFilter.assign(nGen, 0);
  for (std::size_t j = 0; j < nGen; ++j) {
    r.matchedFilter[j] = r.objFilter[j] >= 0;
    r.matchedPath[j] = r.objPath[j] >= 0;
    for (std::size_t k = 0; k < nGen; ++k)
      if (k != j && r.objFilter[j] >= 0 && r.objFilter[k] == r.objFilter[j]) r.sharedFilter[j] = 1;
  }
  r.eventPass = trigGroupEventPass(group, hltNames, hltStatus);
  return r;
}

// Pair-level view (e.g. the two leptons of one A). Pairing is greedy: take the closest-ΔR
// opposite-charge pair with the same |pdgId|, remove both, repeat; leftovers stay unpaired.
// lep1 is the higher-pT member; indices refer to the inputs (same order as the match result).
// filterAny/pathAny: either lepton matched. nObjFilter: distinct filter-matched objects
// (0, 1 or 2) - 1 with both leptons matched means two gen leptons share one HLT object.
struct GenPairTrigResult {
  std::vector<int> lep1, lep2, filterAny, pathAny, nObjFilter;
  std::vector<float> dR;
};

template <class IntV, class GenF>
GenPairTrigResult pairGenTrig(const IntV& pdgId, const GenF& pt, const GenF& eta, const GenF& phi,
                              const GenTrigMatchResult& m) {
  const std::size_t n = pdgId.size();
  if (pt.size() != n || eta.size() != n || phi.size() != n || m.objFilter.size() != n || m.objPath.size() != n)
    throw std::invalid_argument("gen pair inputs / match result size mismatch");
  struct Candidate { float dR; int a, b; };
  std::vector<Candidate> candidates;
  for (std::size_t a = 0; a < n; ++a)
    for (std::size_t b = a + 1; b < n; ++b)
      if (pdgId[a] == -pdgId[b])
        candidates.push_back({genTrigDeltaR(eta[a], phi[a], eta[b], phi[b]), int(a), int(b)});
  std::stable_sort(candidates.begin(), candidates.end(),
                   [](const Candidate& x, const Candidate& y) { return x.dR < y.dR; });
  std::vector<char> used(n, 0);
  GenPairTrigResult r;
  for (const auto& c : candidates) {
    if (used[c.a] || used[c.b]) continue;
    used[c.a] = used[c.b] = 1;
    const bool aFirst = pt[c.a] >= pt[c.b];
    r.lep1.push_back(aFirst ? c.a : c.b);
    r.lep2.push_back(aFirst ? c.b : c.a);
    r.dR.push_back(c.dR);
    const int fa = m.objFilter[c.a], fb = m.objFilter[c.b];
    r.filterAny.push_back(fa >= 0 || fb >= 0);
    r.pathAny.push_back(m.objPath[c.a] >= 0 || m.objPath[c.b] >= 0);
    r.nObjFilter.push_back(fa >= 0 && fb >= 0 ? (fa == fb ? 1 : 2) : int(fa >= 0) + int(fb >= 0));
  }
  return r;
}

// ΔR from each gen lepton to the closest other gen lepton with the same |pdgId|; -1 if none.
template <class IntV, class GenF>
std::vector<float> nearestSameFlavorDR(const IntV& pdgId, const GenF& eta, const GenF& phi) {
  if (pdgId.size() != eta.size() || eta.size() != phi.size())
    throw std::invalid_argument("gen pdgId/eta/phi size mismatch");
  std::vector<float> out(pdgId.size(), -1.f);
  for (std::size_t j = 0; j < pdgId.size(); ++j)
    for (std::size_t k = 0; k < pdgId.size(); ++k) {
      if (k == j || std::abs(pdgId[k]) != std::abs(pdgId[j])) continue;
      const float dR = genTrigDeltaR(eta[j], phi[j], eta[k], phi[k]);
      if (out[j] < 0 || dR < out[j]) out[j] = dR;
    }
  return out;
}
}  // namespace mergedRun3
#endif
