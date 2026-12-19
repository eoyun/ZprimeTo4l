#include "ZprimeTo4l/MergedAnalysisRun3/interface/MuonIsolation.h"
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <cassert>
#include <cmath>
#include <iostream>

int main() {
  using namespace mergedRun3;
  std::vector<IsolationMuon> mu(4);
  mu[0].isoValid = true; mu[0].rawIso = 12.;
  // Highest TuneP neighbor has no HighPt-type ID: no pool may use it.
  mu[1].tracksValid = true; mu[1].innerEta = 0.05;
  mu[1].tunePt = 90.; mu[1].innerPt = 30.;
  // HighPt ID, outside both acceptances: study pool only.
  mu[2].tracksValid = true; mu[2].innerEta = 0.1; mu[2].highPtId = true;
  mu[2].tunePt = 80.; mu[2].innerPt = 18.;
  // Merged pool only (reco pT passes, TuneP pT fails).
  mu[3].tracksValid = true; mu[3].innerEta = 0.15; mu[3].highPtId = true; mu[3].inMergedPool = true;
  mu[3].tunePt = 60.; mu[3].innerPt = 9.;
  const auto study = modifiedIsolation(mu, 0, true, IsoPool::Study);
  const auto merged = modifiedIsolation(mu, 0, true, IsoPool::Merged);
  const auto resolved = modifiedIsolation(mu, 0, true, IsoPool::Resolved);
  assert(study.valid && study.neighborIndex == 2 && study.sumPt == -6.);
  assert(merged.valid && merged.neighborIndex == 3 && merged.sumPt == 3.);
  assert(resolved.valid && resolved.neighborIndex == -1 && resolved.sumPt == 12.);
  mu[3].inResolvedPool = true;
  assert(modifiedIsolation(mu, 0, true, IsoPool::Resolved).neighborIndex == 3);
  assert(!modifiedIsolation(mu, 0, false, IsoPool::Study).valid);
  mu[0].isoValid = false;
  assert(!modifiedIsolation(mu, 0, true, IsoPool::Merged).valid);
  mu[0].isoValid = true;
  // |dxy| and inclusive boundaries follow reco TrackExtractor.
  mu.resize(2);
  mu[1].highPtId = true;
  mu[1].innerDxyBS = -2.; mu[1].innerEta = 0.3; mu[1].innerVz = 0.2;
  assert(modifiedIsolation(mu, 0, true, IsoPool::Study).neighborIndex == -1);
  mu[1].innerDxyBS = -0.1;
  assert(modifiedIsolation(mu, 0, true, IsoPool::Study).neighborIndex == 1);
  mu[1].innerDxyBS = 0.10001;
  assert(modifiedIsolation(mu, 0, true, IsoPool::Study).sumPt == 12.);
  mu[1].innerDxyBS = 0.1; mu[1].innerEta = 0.01;
  assert(modifiedIsolation(mu, 0, true, IsoPool::Study).neighborIndex == 1);
  mu[1].innerEta = 0.009;
  assert(modifiedIsolation(mu, 0, true, IsoPool::Study).neighborIndex == -1);
  // Angular wrapping across +/-pi and explicit self exclusion.
  mu[0].phi = std::acos(-1.) - 0.02; mu[1].innerPhi = -std::acos(-1.) + 0.02;
  mu[1].innerEta = 0.;
  assert(modifiedIsolation(mu, 0, true, IsoPool::Study).neighborIndex == 1);
  mu.resize(1); mu[0].tracksValid = true; mu[0].highPtId = true;
  mu[0].innerEta = 0.1; mu[0].innerPhi = mu[0].phi;
  mu[0].tunePt = 100.; mu[0].innerPt = 90.;
  assert(modifiedIsolation(mu, 0, true, IsoPool::Study).sumPt == 12.);
  std::cout << "Muon isolation regression checks passed\n";
}
