#include "ZprimeTo4l/MergedAnalysisRun3/interface/HighPtMuonTrigger.h"
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <cassert>
#include <iostream>

int main() {
  const std::vector<std::string> paths = {"HLT_Mu50", "HLT_CascadeMu100", "HLT_HighPtTkMu100"};
  mergedRun3::HighPtMuonTrigger result;
  result.read(paths, {"HLT_Mu50_v17", "HLT_CascadeMu100_v7", "HLT_HighPtTkMu100_v6"}, {0, 1, 2});
  assert(result.pass && result.status == std::vector<int>({0, 1, 2}));
  result.read(paths, {"HLT_Mu50_v24", "HLT_HighPtTkMu100_v11"}, {-1, 2});
  assert(!result.pass && result.status == std::vector<int>({-1, -2, 2}));
  // Similar paths, missing versions and nonnumeric suffixes must not cause acceptance.
  result.read(paths, {"HLT_Mu50_IsoVVVL_PFHT450_v1", "HLT_Mu500_v1", "HLT_Mu50_v",
                      "HLT_Mu50_v17_extra", "HLT_Mu50", "HLT_DoubleMu50_v1"}, {1, 1, 1, 1, 1, 1});
  assert(!result.pass && result.status == std::vector<int>({-2, -2, -2}));
  result.read(paths, {"HLT_Mu50_v1", "HLT_Mu50_v2"}, {1, 2});
  assert(result.pass && result.status[0] == 1);
  result.read(paths, {}, {});
  assert(!result.pass && result.status == std::vector<int>({-2, -2, -2}));
  std::cout << "High-pT muon trigger checks passed\n";
}
