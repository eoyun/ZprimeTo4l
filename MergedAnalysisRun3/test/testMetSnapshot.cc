#include "ZprimeTo4l/MergedAnalysisRun3/interface/MetSnapshot.h"
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>

struct DamagedMet : pat::MET {
  void truncate() { corrections_.resize(1); }
  void badUncertainty() { uncertainties_.resize(1); }
};

int main() {
  using namespace mergedRun3;
  pat::MET met(reco::MET(200., reco::Candidate::LorentzVector(30., 40., 0., 50.),
                        reco::Candidate::Point(0., 0., 0.)));
  MetSnapshot out;
  out.read(&met);  // Empty correction payload must not index an empty vector.
  assert(out.nominal.valid && out.nominal.pt == 50.f);
  for (const auto& x : out.corrected) assert(!x.valid && x.pt == schema::missing);
  met.setCorShift(12., 16., 100., pat::MET::None);
  met.setCorShift(33., 44., 220., pat::MET::T1);
  met.setCorShift(28., 41., 201., pat::MET::TXYForRaw);
  met.setCorShift(31., 38., 203., pat::MET::TXY);
  out.read(&met);
  assert(out.corrected[0].valid && out.corrected[0].pt == 20.f && out.corrected[0].sumEt == 100.f);
  assert(out.corrected[1].pt == 55.f && out.corrected[1].sumEt == 220.f);
  assert(out.corrected[3].px == 28.f && out.corrected[3].py == 41.f);
  assert(out.corrected[4].px == 34.f && out.corrected[4].py == 42.f && out.corrected[4].sumEt == 223.f);
  assert(std::abs(out.corrected[4].phi - std::atan2(42., 34.)) < 1.e-6);
  // No smearing was set: PAT zero-fills its slots. Readable != applied.
  assert(out.corrected[6].valid && out.corrected[6].pt == out.corrected[1].pt);
  out.read(nullptr);  // No stale values when a later event has no MET.
  assert(!out.nominal.valid && out.nominal.px == schema::missing && out.correctionSlots == 0);
  for (const auto& x : out.corrected) assert(!x.valid && x.sumEt == schema::missing);
  DamagedMet damaged;
  damaged.truncate();
  out.read(&damaged);
  assert(!out.corrected[1].valid);
  damaged.badUncertainty();
  out.read(&damaged);
  for (const auto& x : out.corrected) assert(!x.valid);
  MetValues invalid;
  invalid.assign(std::numeric_limits<double>::quiet_NaN(), 1., 1.);
  assert(!invalid.valid && invalid.pt == schema::missing);
  std::cout << "MET raw/corrected extraction and missing-payload checks passed\n";
}
