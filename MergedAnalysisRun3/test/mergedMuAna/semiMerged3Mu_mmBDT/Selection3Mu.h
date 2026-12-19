#ifndef ZprimeTo4l_MergedAnalysisRun3_Selection3Mu_h
#define ZprimeTo4l_MergedAnalysisRun3_Selection3Mu_h
// Semi-merged 3mu channel: 2 resolved mu (collimated pair) + 1 merged mu (MM) + MET.
// Event logic follows Analysis/plugins/MergedMuCRanalyzer.cc (nHighPtMuons==3 branch).
// NO cut value lives here: every threshold comes from Cuts3Mu, filled by cuts.py.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include "MuonTools.h"
#include "MergedMuBDT.h"

namespace semi3Mu {
using namespace mergedMuAna;

struct Cuts3Mu {
  std::vector<std::string> metFilters, triggerPaths;
  bool requireTrigger = true, requireTrigMatch = true;
  int nIsoMuons = 3, minGlobalHighPt = 2;
  bool vetoExtraHighPt = true;
  double extraMuPtMin = 20., extraMuEtaMax = 2.4;
  double leadPtMin = 52., trigMatchDR = 0.1;
  bool vetoElectron = true;
  double m3muMin = 50., pairDRMax = 0.3, metMin = 50.;
  bool mmByBdt = false;   // true: MM = highest-BDT global HighPt muon; false: muon outside the min-dR pair
  // Extra requirements, stored as flags (not in the cutflow) so their combinations can be compared.
  double mergedIdWP = 0.633;                 // passMergedId: MM BDT score > this
  double ratioPtLo = 0.5, ratioPtHi = 1.5;   // passRatioPt: lo < pT(3mu)/MET < hi (Run 2)
  double srDPhiMax = 0.3, crDPhiMax = 0.6;
};

// Stage reached by the event: an event at stage k passed cuts 1..k (cutflow bins).
enum Stage : int {
  kAll = 0, kMetFilter, kTrigger, kNIso, kExtraMuVeto, kLeadTrigMatch, kEleVeto, kM3mu, kPair, kMET, kNStages
};
inline const char* stageName(int s) {
  static const char* names[] = {"all", "MET filters", "HLT", "N iso mu", "extra HighPt veto",
                                "lead pT + trig match", "ele veto", "m(3mu)", "collimated pair", "MET"};
  return names[s];
}

struct Event3Mu {
  int stage = kAll, region = kNoRegion;
  int m1 = -1, m2 = -1, mm = -1;  // indices into muon_* arrays; m1/m2 = resolved pair (m1 higher pT)
  float m3mu = -1.f, mt = -1.f, dphi = -9.f, pairDR = -1.f;
  float mPair = -1.f;    // m(resolved mu1 mu2)
  float m4mu = -1.f;     // 3mu + missing partner of MM (pT = MET, eta/phi = MM's)
  float mmScore = -1.f;  // merged-muon BDT score of MM
  float ratioPt = -1.f;  // pT(3mu) / MET
  bool passMergedId = false, passRatioPt = false;
};

// All p4 use TuneP kinematics; no momentum correction (tpMET == MET).
inline Event3Mu select3Mu(const Cuts3Mu& c,
                          const RVec<std::string>& filterNames, const RVec<int>& filterStatus,
                          const RVec<std::string>& hltNames, const RVec<int>& hltStatus,
                          const RVec<float>& pt, const RVec<float>& eta, const RVec<float>& phi,
                          const RVec<int>& isoPass, const RVec<int>& isHighPt, const RVec<int>& isTrkHighPt,
                          const RVec<float>& recoPt, const RVec<float>& recoEta,
                          const RVec<int>& eleVeto,
                          const RVec<float>& toEta, const RVec<float>& toPhi,
                          const RVec<int>& toPathOffsets, const RVec<std::string>& toPaths,
                          float metPt, float metPhi,
                          const MergedMuBDT& bdt, const RVec<float>& emS25, const RVec<float>& hadS9,
                          const RVec<float>& hoS9, const RVec<float>& em, const RVec<float>& had) {
  Event3Mu ev;
  if (!allFiltersPass(filterNames, filterStatus, c.metFilters)) return ev;
  ev.stage = kMetFilter;
  if (c.requireTrigger && !anyAccepted(hltNames, hltStatus, c.triggerPaths)) return ev;
  ev.stage = kTrigger;

  // Isolated muons: global HighPt first, then TrackerHighPt-only (Run-2 concatenation order).
  std::vector<int> iso, isoGlobal;
  for (std::size_t i = 0; i < pt.size(); ++i)
    if (isoPass[i] == 1 && isHighPt[i] == 1) { iso.push_back(i); isoGlobal.push_back(i); }
  for (std::size_t i = 0; i < pt.size(); ++i)
    if (isoPass[i] == 1 && isHighPt[i] != 1 && isTrkHighPt[i] == 1) iso.push_back(i);
  if ((int)iso.size() != c.nIsoMuons || (int)isoGlobal.size() < c.minGlobalHighPt) return ev;
  ev.stage = kNIso;

  if (c.vetoExtraHighPt &&
      hasExtraHighPt(isHighPt, isTrkHighPt, recoPt, recoEta, iso, c.extraMuPtMin, c.extraMuEtaMax)) return ev;
  ev.stage = kExtraMuVeto;

  const int lead = *std::max_element(iso.begin(), iso.end(), [&](int a, int b) { return pt[a] < pt[b]; });
  if (pt[lead] < c.leadPtMin) return ev;
  if (c.requireTrigMatch &&
      !trigMatched(toEta, toPhi, toPathOffsets, toPaths, c.triggerPaths, c.trigMatchDR, eta[lead], phi[lead]))
    return ev;
  ev.stage = kLeadTrigMatch;

  if (c.vetoElectron)
    for (auto v : eleVeto) if (v == 1) return ev;
  ev.stage = kEleVeto;

  const P4 p3 = muP4(pt[iso[0]], eta[iso[0]], phi[iso[0]]) + muP4(pt[iso[1]], eta[iso[1]], phi[iso[1]]) +
                muP4(pt[iso[2]], eta[iso[2]], phi[iso[2]]);
  ev.m3mu = mass(p3);
  if (ev.m3mu < c.m3muMin) return ev;
  ev.stage = kM3mu;

  int a = -1, b = -1, mm = -1;
  float best = c.pairDRMax * c.pairDRMax;
  auto mmScoreOf = [&](int i) {
    return bdt.score(mergedIdFeatures(emS25[i], hadS9[i], hoS9[i], em[i], had[i], recoPt[i]));
  };
  if (c.mmByBdt) {
    // MM = global HighPt muon with the highest merged-ID score; pair = the other two, dR below pairDRMax.
    float bestScore = -1.f;
    for (int i : isoGlobal) {
      const float s = mmScoreOf(i);
      if (mm < 0 || s > bestScore) { bestScore = s; mm = i; }
    }
    for (int i : iso) if (i != mm) (a < 0 ? a : b) = i;
    best = deltaR2(eta[a], phi[a], eta[b], phi[b]);
    if (best >= c.pairDRMax * c.pairDRMax) return ev;
  } else {
    // Collimated pair: first member global HighPt, min dR below pairDRMax.
    // Merged muon = the remaining muon, which must be global HighPt.
    for (std::size_t i = 0; i < isoGlobal.size(); ++i)
      for (std::size_t j = i + 1; j < iso.size(); ++j) {
        const float dr2 = deltaR2(eta[iso[i]], phi[iso[i]], eta[iso[j]], phi[iso[j]]);
        if (dr2 < best) { best = dr2; a = iso[i]; b = iso[j]; }
      }
    if (a < 0) return ev;
    for (int i : isoGlobal) if (i != a && i != b) { mm = i; break; }
    if (mm < 0) return ev;
  }
  ev.m1 = pt[a] >= pt[b] ? a : b;
  ev.m2 = pt[a] >= pt[b] ? b : a;
  ev.mm = mm;
  ev.pairDR = std::sqrt(best);
  ev.mPair = mass(muP4(pt[a], eta[a], phi[a]) + muP4(pt[b], eta[b], phi[b]));
  ev.stage = kPair;

  ev.dphi = deltaPhi(phi[mm], metPhi);
  ev.mt = std::min(mtLorentz(p3 + metP4(metPt, metPhi)), 2499.9);
  ev.m4mu = mass(p3 + muP4(metPt, eta[mm], phi[mm]));
  // BDT score of the MM (events reaching the pair stage).
  ev.mmScore = mmScoreOf(mm);
  ev.passMergedId = ev.mmScore > c.mergedIdWP;
  if (metPt > 0.f) ev.ratioPt = ptOf(p3) / metPt;
  ev.passRatioPt = c.ratioPtLo < ev.ratioPt && ev.ratioPt < c.ratioPtHi;
  if (metPt <= c.metMin) return ev;
  ev.stage = kMET;
  const float adphi = std::abs(ev.dphi);
  ev.region = adphi < c.srDPhiMax ? kSR : (adphi < c.crDPhiMax ? kCR : kSB);
  return ev;
}
}  // namespace semi3Mu
#endif
