#ifndef ZprimeTo4l_MergedAnalysisRun3_Selection2E1Mu_h
#define ZprimeTo4l_MergedAnalysisRun3_Selection2E1Mu_h
// Semi-merged 2e1mu channel: 2 resolved electrons (collimated pair) + 1 merged mu (MM) + MET.
// No Run-2 analyzer for this final state; built like the 3mu channel with the pair made of electrons.
// NO cut value lives here: every threshold comes from Cuts2E1Mu, filled by cuts.py.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include "MuonTools.h"
#include "MergedMuBDT.h"

namespace semi2E1Mu {
using namespace mergedMuAna;

struct Cuts2E1Mu {
  std::vector<std::string> metFilters, triggerPaths;
  bool requireTrigger = true, requireTrigMatch = true;
  bool vetoExtraHighPt = true;
  double extraMuPtMin = 20., extraMuEtaMax = 2.4;
  double muPtMin = 52., trigMatchDR = 0.1;    // on the MM (the only muon)
  int nElectrons = 2;
  double elePtMin = 20.;
  int eleMaxMissingHits = 99;                 // conversion veto: both electrons missing inner hits <= this
  double m2e1muMin = 50., eePairDRMax = 0.3, metMin = 50.;
  // Extra requirements, stored as flags (not in the cutflow) so their combinations can be compared.
  double mergedIdWP = 0.633;                 // passMergedId: MM BDT score > this
  double ratioPtLo = 0.5, ratioPtHi = 1.5;   // passRatioPt: lo < pT(ee mu)/MET < hi
  double srDPhiMax = 0.3, crDPhiMax = 0.6;
};

// Stage reached by the event: an event at stage k passed cuts 1..k (cutflow bins).
enum Stage : int {
  kAll = 0, kMetFilter, kTrigger, kOneMu, kExtraMuVeto, kMuTrigMatch, kTwoEle, kConvVeto, kM2e1mu, kPair, kMET,
  kNStages
};
inline const char* stageName(int s) {
  static const char* names[] = {"all", "MET filters", "HLT", "1 iso global mu", "extra HighPt veto",
                                "MM pT + trig match", "2 ID electrons", "conv veto (miss hits)", "m(ee mu)",
                                "collimated ee", "MET"};
  return names[s];
}

struct Event2E1Mu {
  int stage = kAll, region = kNoRegion;
  int e1 = -1, e2 = -1;  // indices into electron_* arrays (e1 higher pT)
  int mm = -1;           // index into muon_* arrays
  float m2e1mu = -1.f, mt = -1.f, dphi = -9.f, pairDR = -1.f;
  float mPair = -1.f;    // m(resolved e1 e2)
  float m4l = -1.f;      // ee mu + missing partner of MM (pT = MET, eta/phi = MM's)
  float mmScore = -1.f;  // merged-muon BDT score of MM
  float ratioPt = -1.f;  // pT(ee mu) / MET
  bool passMergedId = false, passRatioPt = false;
};

// Muon: TuneP kinematics (reco pT/eta for acceptance and BDT). Electron: pt/eta/phi, no correction.
inline Event2E1Mu select2E1Mu(const Cuts2E1Mu& c,
                              const RVec<std::string>& filterNames, const RVec<int>& filterStatus,
                              const RVec<std::string>& hltNames, const RVec<int>& hltStatus,
                              const RVec<float>& pt, const RVec<float>& eta, const RVec<float>& phi,
                              const RVec<int>& isoPass, const RVec<int>& isHighPt, const RVec<int>& isTrkHighPt,
                              const RVec<float>& recoPt, const RVec<float>& recoEta,
                              const RVec<float>& ePt, const RVec<float>& eEta, const RVec<float>& ePhi,
                              const RVec<int>& eId, const RVec<int>& eMissingHits,
                              const RVec<float>& toEta, const RVec<float>& toPhi,
                              const RVec<int>& toPathOffsets, const RVec<std::string>& toPaths,
                              float metPt, float metPhi,
                              const MergedMuBDT& bdt, const RVec<float>& emS25, const RVec<float>& hadS9,
                              const RVec<float>& hoS9, const RVec<float>& em, const RVec<float>& had) {
  Event2E1Mu ev;
  if (!allFiltersPass(filterNames, filterStatus, c.metFilters)) return ev;
  ev.stage = kMetFilter;
  if (c.requireTrigger && !anyAccepted(hltNames, hltStatus, c.triggerPaths)) return ev;
  ev.stage = kTrigger;

  // Exactly one isolated HighPt|TrkHighPt muon, and it must be global HighPt: the MM.
  std::vector<int> iso;
  for (std::size_t i = 0; i < pt.size(); ++i)
    if (isoPass[i] == 1 && (isHighPt[i] == 1 || isTrkHighPt[i] == 1)) iso.push_back(i);
  if (iso.size() != 1 || isHighPt[iso[0]] != 1) return ev;
  const int mm = iso[0];
  ev.stage = kOneMu;

  if (c.vetoExtraHighPt &&
      hasExtraHighPt(isHighPt, isTrkHighPt, recoPt, recoEta, iso, c.extraMuPtMin, c.extraMuEtaMax)) return ev;
  ev.stage = kExtraMuVeto;

  // Muon triggers only: the MM carries the pT threshold and the trigger match.
  if (pt[mm] < c.muPtMin) return ev;
  if (c.requireTrigMatch &&
      !trigMatched(toEta, toPhi, toPathOffsets, toPaths, c.triggerPaths, c.trigMatchDR, eta[mm], phi[mm]))
    return ev;
  ev.stage = kMuTrigMatch;

  // Exactly nElectrons ID electrons (so no additional ID electron).
  std::vector<int> ele;
  for (std::size_t i = 0; i < ePt.size(); ++i)
    if (eId[i] == 1 && ePt[i] > c.elePtMin) ele.push_back(i);
  if ((int)ele.size() != c.nElectrons) return ev;
  ev.stage = kTwoEle;

  const int a = ele[0], b = ele[1];
  if (eMissingHits[a] > c.eleMaxMissingHits || eMissingHits[b] > c.eleMaxMissingHits) return ev;
  ev.stage = kConvVeto;

  const P4 p3 = eleP4(ePt[a], eEta[a], ePhi[a]) + eleP4(ePt[b], eEta[b], ePhi[b]) + muP4(pt[mm], eta[mm], phi[mm]);
  ev.m2e1mu = mass(p3);
  if (ev.m2e1mu < c.m2e1muMin) return ev;
  ev.stage = kM2e1mu;

  const float dr2 = deltaR2(eEta[a], ePhi[a], eEta[b], ePhi[b]);
  if (dr2 >= c.eePairDRMax * c.eePairDRMax) return ev;
  ev.e1 = ePt[a] >= ePt[b] ? a : b;
  ev.e2 = ePt[a] >= ePt[b] ? b : a;
  ev.mm = mm;
  ev.pairDR = std::sqrt(dr2);
  ev.mPair = mass(eleP4(ePt[a], eEta[a], ePhi[a]) + eleP4(ePt[b], eEta[b], ePhi[b]));
  ev.stage = kPair;

  ev.dphi = deltaPhi(phi[mm], metPhi);
  ev.mt = std::min(mtLorentz(p3 + metP4(metPt, metPhi)), 2499.9);
  ev.m4l = mass(p3 + muP4(metPt, eta[mm], phi[mm]));
  ev.mmScore = bdt.score(mergedIdFeatures(emS25[mm], hadS9[mm], hoS9[mm], em[mm], had[mm], recoPt[mm]));
  ev.passMergedId = ev.mmScore > c.mergedIdWP;
  if (metPt > 0.f) ev.ratioPt = ptOf(p3) / metPt;
  ev.passRatioPt = c.ratioPtLo < ev.ratioPt && ev.ratioPt < c.ratioPtHi;
  if (metPt <= c.metMin) return ev;
  ev.stage = kMET;
  const float adphi = std::abs(ev.dphi);
  ev.region = adphi < c.srDPhiMax ? kSR : (adphi < c.crDPhiMax ? kCR : kSB);
  return ev;
}
}  // namespace semi2E1Mu
#endif
