#include "ZprimeTo4l/MergedAnalysisRun3/interface/GenTrigMatch.h"
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <cassert>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using mergedRun3::TrigGroup;
using VS = std::vector<std::string>;
using VI = std::vector<int>;
using VF = std::vector<float>;

template <class F>
bool throwsInvalid(F f) {
  try { f(); } catch (const std::invalid_argument&) { return true; }
  return false;
}

void testHelpers() {
  // ΔR with φ wrap-around: 3.1 and -3.1 are 0.0832 apart, not 6.2.
  assert(std::abs(mergedRun3::genTrigDeltaR(0.f, 3.1f, 0.f, -3.1f) - 0.0832f) < 1e-3f);
  assert(std::abs(mergedRun3::genTrigDeltaR(0.3f, 0.f, 0.f, 0.4f) - 0.5f) < 1e-6f);

  const TrigGroup mu{{"HLT_Mu50", "HLT_CascadeMu100"}, {"fMu50", "fMu100"}, {83}};
  // Any accepted version of any group path passes; similar names do not.
  assert(mergedRun3::trigGroupEventPass(mu, VS{"HLT_Mu50_v17", "HLT_CascadeMu100_v7"}, VI{0, 1}));
  assert(!mergedRun3::trigGroupEventPass(mu, VS{"HLT_Mu50_v17", "HLT_Mu500_v1", "HLT_Mu50_v"}, VI{0, 1, 1}));
  assert(!mergedRun3::trigGroupEventPass(mu, VS{"HLT_Mu50_v17"}, VI{2}));
  assert(throwsInvalid([&] { mergedRun3::trigGroupEventPass(mu, VS{"HLT_Mu50_v1"}, VI{}); }));
}

// Minimal event builder: objects with eta/phi, types, labels and paths in CSR form.
struct TrigEvent {
  VF eta, phi;
  VI types, typeOff{0}, labelOff{0}, pathOff{0};
  VS labels, paths;
  VS hltNames;
  VI hltStatus;
  void add(float e, float p, VI t, VS l, VS ps) {
    eta.push_back(e); phi.push_back(p);
    types.insert(types.end(), t.begin(), t.end()); typeOff.push_back(types.size());
    labels.insert(labels.end(), l.begin(), l.end()); labelOff.push_back(labels.size());
    paths.insert(paths.end(), ps.begin(), ps.end()); pathOff.push_back(paths.size());
  }
  mergedRun3::GenTrigMatchResult match(const TrigGroup& g, const VF& genEta, const VF& genPhi,
                                       float dRMax = 0.1f) const {
    return mergedRun3::matchGenToTrig(g, dRMax, genEta, genPhi, eta, phi, types, typeOff,
                                      labels, labelOff, paths, pathOff, hltNames, hltStatus);
  }
};

const TrigGroup kMu{{"HLT_Mu50"}, {"fMu50"}, {83}};

void testDeltaRBoundary() {
  TrigEvent ev;
  ev.add(0.f, 0.f, {83}, {"fMu50"}, {"HLT_Mu50_v17"});
  auto in = ev.match(kMu, VF{0.0999f}, VF{0.f});
  assert(in.matchedFilter[0] == 1 && in.matchedPath[0] == 1 && in.objFilter[0] == 0);
  assert(std::abs(in.dRFilter[0] - 0.0999f) < 1e-6f);
  auto out = ev.match(kMu, VF{0.1001f}, VF{0.f});
  assert(out.matchedFilter[0] == 0 && out.matchedPath[0] == 0);
  assert(out.objFilter[0] == -1 && out.dRFilter[0] == -1.f && out.dRPath[0] == -1.f);
}

void testPhiWrap() {
  TrigEvent ev;
  ev.add(0.f, 3.13f, {83}, {"fMu50"}, {});
  assert(ev.match(kMu, VF{0.f}, VF{-3.13f}).matchedFilter[0] == 1);
}

void testCsrEdgesAndEmptyObjects() {
  TrigEvent ev;
  ev.add(2.0f, 0.f, {83}, {"fMu50"}, {"HLT_Mu50_v1"});  // first object
  ev.add(0.0f, 0.f, {83}, {}, {});                      // no labels, no paths
  ev.add(-2.0f, 0.f, {83}, {"other", "fMu50"}, {});     // last object, label not first
  auto r = ev.match(kMu, VF{2.0f, 0.0f, -2.0f}, VF{0.f, 0.f, 0.f});
  assert((r.matchedFilter == VI{1, 0, 1}) && (r.objFilter == VI{0, -1, 2}));
  assert((r.matchedPath == VI{1, 0, 0}));
}

void testFilterPathDisagreement() {
  TrigEvent ev;
  ev.add(0.f, 0.f, {83}, {"fMu50"}, {});                    // filter only
  ev.add(1.f, 0.f, {83}, {"hltL1sMu22"}, {"HLT_Mu50_v3"});  // path only
  auto r = ev.match(kMu, VF{0.f, 1.f}, VF{0.f, 0.f});
  assert((r.matchedFilter == VI{1, 0}) && (r.matchedPath == VI{0, 1}));
  assert((r.objPath == VI{-1, 1}));
}

void testSharedObjectAndClosest() {
  TrigEvent ev;
  ev.add(0.00f, 0.f, {83}, {"fMu50"}, {});
  ev.add(0.05f, 0.f, {83}, {"fMu50"}, {});
  ev.add(3.00f, 0.f, {83}, {"fMu50"}, {});
  // Gen 0 and 1 are both closest to object 0 -> shared. Gen 2 owns object 2 alone.
  auto r = ev.match(kMu, VF{-0.01f, 0.01f, 3.0f}, VF{0.f, 0.f, 0.f});
  assert((r.objFilter == VI{0, 0, 2}) && (r.sharedFilter == VI{1, 1, 0}));
  // A gen lepton between two objects takes the closer one.
  assert(ev.match(kMu, VF{0.04f}, VF{0.f}).objFilter[0] == 1);
}

void testTypeAndVersionFilters() {
  TrigEvent ev;
  ev.add(0.f, 0.f, {82}, {"fMu50"}, {"HLT_Mu50_v1"});              // wrong type
  ev.add(1.f, 0.f, {81, 83}, {}, {"HLT_Mu500_v1", "HLT_Mu50_v"});  // right type, bad versions
  auto r = ev.match(kMu, VF{0.f, 1.f}, VF{0.f, 0.f});
  assert((r.matchedFilter == VI{0, 0}) && (r.matchedPath == VI{0, 0}));
}

void testEventPassAndEmptyInputs() {
  TrigEvent ev;
  ev.hltNames = {"HLT_Mu50_v17"};
  ev.hltStatus = {1};
  auto r = ev.match(kMu, VF{}, VF{});
  assert(r.eventPass && r.matchedFilter.empty());
}

void testMalformedInputsThrow() {
  TrigEvent ev;
  ev.add(0.f, 0.f, {83}, {"fMu50"}, {});
  TrigEvent bad = ev;
  bad.labelOff = {0, 2};  // last offset beyond content
  assert(throwsInvalid([&] { bad.match(kMu, VF{0.f}, VF{0.f}); }));
  bad = ev;
  bad.typeOff = {0};  // wrong length
  assert(throwsInvalid([&] { bad.match(kMu, VF{0.f}, VF{0.f}); }));
  assert(throwsInvalid([&] { ev.match(kMu, VF{0.f}, VF{}); }));
  const TrigGroup broken{{"HLT_Mu50", "HLT_CascadeMu100"}, {"fMu50"}, {83}};
  assert(throwsInvalid([&] { ev.match(broken, VF{0.f}, VF{0.f}); }));
}

void testNearestSameFlavor() {
  // mu, mu, e, mu: nearest same-|pdgId| partner, -1 if alone.
  auto d = mergedRun3::nearestSameFlavorDR(VI{13, -13, 11, 13}, VF{0.f, 0.1f, 0.f, 1.f}, VF{0.f, 0.f, 0.f, 0.f});
  assert(std::abs(d[0] - 0.1f) < 1e-6f && std::abs(d[1] - 0.1f) < 1e-6f);
  assert(d[2] == -1.f && std::abs(d[3] - 0.9f) < 1e-6f);
  assert(throwsInvalid([] { mergedRun3::nearestSameFlavorDR(VI{13}, VF{0.f}, VF{}); }));
}

void testPairing() {
  // e-(0) e+(1) close; e-(2) e+(3) close; same-sign e-(0)/e-(2) must not pair.
  TrigEvent ev;
  ev.add(0.00f, 0.f, {82}, {"fEle"}, {});  // obj 0: shared by leptons 0 and 1
  ev.add(1.00f, 0.f, {82}, {"fEle"}, {});  // obj 1: lepton 2 only
  const TrigGroup kEle{{"HLT_Ele"}, {"fEle"}, {82}};
  const VI pdg{11, -11, 11, -11};
  const VF pt{50.f, 80.f, 30.f, 20.f}, eta{0.00f, 0.01f, 1.00f, 1.50f}, phi{0.f, 0.f, 0.f, 0.f};
  auto m = ev.match(kEle, eta, phi);
  auto r = mergedRun3::pairGenTrig(pdg, pt, eta, phi, m);
  assert((r.lep1 == VI{1, 2}) && (r.lep2 == VI{0, 3}));  // closest first; lep1 = higher pT
  assert(std::abs(r.dR[0] - 0.01f) < 1e-6f && std::abs(r.dR[1] - 0.5f) < 1e-6f);
  // Pair 0: two gen leptons, one HLT object. Pair 1: only one lepton matched.
  assert((r.filterAny == VI{1, 1}) && (r.nObjFilter == VI{1, 1}));
  assert((r.pathAny == VI{0, 0}));

  TrigEvent two;
  two.add(0.00f, 0.f, {82}, {"fEle"}, {"HLT_Ele_v1"});
  two.add(0.05f, 0.f, {82}, {"fEle"}, {"HLT_Ele_v1"});
  auto m2 = two.match(kEle, VF{0.f, 0.05f}, VF{0.f, 0.f});
  auto r2 = mergedRun3::pairGenTrig(VI{13, -13}, VF{10.f, 20.f}, VF{0.f, 0.05f}, VF{0.f, 0.f}, m2);
  assert((r2.nObjFilter == VI{2}) && (r2.filterAny == VI{1}) && (r2.pathAny == VI{1}));
  auto none = mergedRun3::pairGenTrig(VI{13, -13}, VF{10.f, 20.f}, VF{3.f, 3.05f}, VF{0.f, 0.f},
                                      two.match(kEle, VF{3.f, 3.05f}, VF{0.f, 0.f}));
  assert((none.nObjFilter == VI{0}) && (none.filterAny == VI{0}));
  // Same-sign or different-flavor leptons stay unpaired.
  assert(mergedRun3::pairGenTrig(VI{11, 11, -13}, VF{1.f, 1.f, 1.f}, VF{0.f, 0.f, 0.f}, VF{0.f, 0.f, 0.f},
                                 two.match(kEle, VF{0.f, 0.f, 0.f}, VF{0.f, 0.f, 0.f})).lep1.empty());
  assert(throwsInvalid([&] { mergedRun3::pairGenTrig(VI{11, -11}, VF{1.f}, VF{0.f, 0.f}, VF{0.f, 0.f}, m2); }));
}

int main() {
  testHelpers();
  testDeltaRBoundary();
  testPhiWrap();
  testCsrEdgesAndEmptyObjects();
  testFilterPathDisagreement();
  testSharedObjectAndClosest();
  testTypeAndVersionFilters();
  testEventPassAndEmptyInputs();
  testMalformedInputsThrow();
  testNearestSameFlavor();
  testPairing();
  std::cout << "GenTrigMatch checks passed\n";
}
