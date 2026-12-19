#ifndef ZprimeTo4l_MergedAnalysisRun3_Selection3L_h
#define ZprimeTo4l_MergedAnalysisRun3_Selection3L_h
// Normalisation (cross-section) check: exactly 3 leptons, no MET / mass / dR cut; then a control region
// M_4l < m4lMax (M_4l = 3 leptons + missing muon with pT = MET and the MM's eta/phi).
//   k3Mu   : exactly 3 isolated HighPt|TrkHighPt muons (2 mu + MM), no ID electron
//   k2E1Mu : exactly 1 isolated global HighPt muon (MM) + exactly 2 ID electrons
// NO cut value lives here: every threshold comes from Cuts3L, filled by cuts.py.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include "MuonTools.h"

namespace xsec3L {
using namespace mergedMuAna;

struct Cuts3L {
  std::vector<std::string> metFilters, triggerPaths;
  bool requireTrigger = true, requireTrigMatch = true;
  double trigMatchDR = 0.1, leadMuPtMin = 52.;   // leading muon TuneP pT (trigger plateau)
  int minGlobalHighPt3Mu = 2;                    // 3mu: of the 3 muons, at least this many global HighPt
  bool vetoExtraHighPt = true;
  double extraMuPtMin = 20., extraMuEtaMax = 2.4;
  double elePtMin = 20.;
  double m4lMax = 200.;                          // control region: M_4l < this
  // Blinding: superset of both channels' SR. A lepton pair with dR < blindPairDR, MET > blindMetMin and
  // |dphi(third lepton, MET)| < blindDPhiMax.
  double blindPairDR = 0.3, blindMetMin = 50., blindDPhiMax = 0.3;
};

enum Channel : int { k3Mu = 0, k2E1Mu = 1 };

// Stage reached by the event: an event at stage k passed cuts 1..k (cutflow bins).
enum Stage : int { kAll = 0, kMetFilter, kTrigger, kNMu, kExtraMuVeto, kNEle, kLeadTrigMatch, kM4l, kNStages };
inline const char* stageName(int s) {
  static const char* names[] = {"all", "MET filters", "HLT", "N iso mu", "extra HighPt veto", "N ID ele",
                                "lead mu pT + trig match", "M_4l < max (CR)"};
  return names[s];
}

struct Event3L {
  int stage = kAll;
  // 3mu: l1/l2/l3 = muon indices by TuneP pT. 2e1mu: l1/l2 = electron indices by pT, l3 = the muon.
  int l1 = -1, l2 = -1, l3 = -1;
  // MM: 2e1mu = the muon; 3mu = the muon outside the min-dR mumu pair (index into muon_* arrays).
  int mm = -1;
  float m4l = -1.f;
  float m3l = -1.f, pt3l = -1.f, minPairDR = -1.f;   // minPairDR over same-flavour pairs
  bool srLike = false;                               // inside the blinding superset of the SR
};

// Muons: TuneP kinematics (reco pT/eta for the extra-muon acceptance). Electrons: pt/eta/phi.
inline Event3L select3L(const Cuts3L& c, int channel,
                        const RVec<std::string>& filterNames, const RVec<int>& filterStatus,
                        const RVec<std::string>& hltNames, const RVec<int>& hltStatus,
                        const RVec<float>& pt, const RVec<float>& eta, const RVec<float>& phi,
                        const RVec<int>& isoPass, const RVec<int>& isHighPt, const RVec<int>& isTrkHighPt,
                        const RVec<float>& recoPt, const RVec<float>& recoEta,
                        const RVec<float>& ePt, const RVec<float>& eEta, const RVec<float>& ePhi,
                        const RVec<int>& eId,
                        const RVec<float>& toEta, const RVec<float>& toPhi,
                        const RVec<int>& toPathOffsets, const RVec<std::string>& toPaths,
                        float metPt, float metPhi) {
  Event3L ev;
  if (!allFiltersPass(filterNames, filterStatus, c.metFilters)) return ev;
  ev.stage = kMetFilter;
  if (c.requireTrigger && !anyAccepted(hltNames, hltStatus, c.triggerPaths)) return ev;
  ev.stage = kTrigger;

  const bool is3Mu = channel == k3Mu;
  const int nMu = is3Mu ? 3 : 1, nEle = is3Mu ? 0 : 2, minGlobal = is3Mu ? c.minGlobalHighPt3Mu : 1;
  std::vector<int> mu;
  int nGlobal = 0;
  for (std::size_t i = 0; i < pt.size(); ++i)
    if (isoPass[i] == 1 && (isHighPt[i] == 1 || isTrkHighPt[i] == 1)) {
      mu.push_back(i);
      nGlobal += isHighPt[i] == 1;
    }
  if ((int)mu.size() != nMu || nGlobal < minGlobal) return ev;
  ev.stage = kNMu;

  if (c.vetoExtraHighPt &&
      hasExtraHighPt(isHighPt, isTrkHighPt, recoPt, recoEta, mu, c.extraMuPtMin, c.extraMuEtaMax)) return ev;
  ev.stage = kExtraMuVeto;

  std::vector<int> ele;
  for (std::size_t i = 0; i < ePt.size(); ++i)
    if (eId[i] == 1 && ePt[i] > c.elePtMin) ele.push_back(i);
  if ((int)ele.size() != nEle) return ev;
  ev.stage = kNEle;

  auto byPt = [](const RVec<float>& p) { return [&p](int a, int b) { return p[a] > p[b]; }; };
  std::sort(mu.begin(), mu.end(), byPt(pt));
  std::sort(ele.begin(), ele.end(), byPt(ePt));
  if (pt[mu[0]] < c.leadMuPtMin) return ev;
  if (c.requireTrigMatch &&
      !trigMatched(toEta, toPhi, toPathOffsets, toPaths, c.triggerPaths, c.trigMatchDR, eta[mu[0]], phi[mu[0]]))
    return ev;
  ev.stage = kLeadTrigMatch;

  // The three leptons as (pT, eta, phi, isMuon); pairs and the "third" lepton for the blinding.
  struct L { float pt, eta, phi; bool isMu; };
  std::vector<L> l;
  if (is3Mu) {
    ev.l1 = mu[0]; ev.l2 = mu[1]; ev.l3 = mu[2];
    for (int i : mu) l.push_back({pt[i], eta[i], phi[i], true});
  } else {
    ev.l1 = ele[0]; ev.l2 = ele[1]; ev.l3 = mu[0];
    for (int i : ele) l.push_back({ePt[i], eEta[i], ePhi[i], false});
    l.push_back({pt[mu[0]], eta[mu[0]], phi[mu[0]], true});
  }
  P4 p3;
  for (const auto& x : l) p3 = p3 + (x.isMu ? muP4(x.pt, x.eta, x.phi) : eleP4(x.pt, x.eta, x.phi));
  ev.m3l = mass(p3);
  ev.pt3l = ptOf(p3);

  float minDR2 = 1e9f;
  int third = 2;   // position in l of the lepton outside the min-dR same-flavour pair (2e1mu: the muon)
  for (int a = 0; a < 3; ++a)
    for (int b = a + 1; b < 3; ++b) {
      if (l[a].isMu != l[b].isMu) continue;   // same-flavour pairs only (2e1mu: the ee pair)
      const float dr2 = deltaR2(l[a].eta, l[a].phi, l[b].eta, l[b].phi);
      if (dr2 < minDR2) { minDR2 = dr2; third = 3 - a - b; }
      const auto& x = l[3 - a - b];
      if (dr2 < c.blindPairDR * c.blindPairDR && metPt > c.blindMetMin &&
          std::abs(deltaPhi(x.phi, metPhi)) < c.blindDPhiMax)
        ev.srLike = true;
    }
  ev.minPairDR = std::sqrt(minDR2);
  ev.mm = is3Mu ? mu[third] : mu[0];
  ev.m4l = mass(p3 + muP4(metPt, eta[ev.mm], phi[ev.mm]));
  if (ev.m4l >= c.m4lMax) return ev;
  ev.stage = kM4l;
  return ev;
}
}  // namespace xsec3L
#endif
