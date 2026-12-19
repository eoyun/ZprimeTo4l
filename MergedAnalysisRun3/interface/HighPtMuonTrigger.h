#ifndef ZprimeTo4l_MergedAnalysisRun3_HighPtMuonTrigger_h
#define ZprimeTo4l_MergedAnalysisRun3_HighPtMuonTrigger_h

#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace mergedRun3 {
// Configuration uses unversioned names, e.g. HLT_Mu50. Match ONLY _v<digits>.
inline bool matchesTriggerVersion(const std::string& name, const std::string& base) {
  const auto prefix = base + "_v";
  return name.size() > prefix.size() && name.compare(0, prefix.size(), prefix) == 0 &&
         std::all_of(name.begin() + prefix.size(), name.end(), [](char c) { return c >= '0' && c <= '9'; });
}

struct HighPtMuonTrigger {
  bool pass = false;
  // Configuration order: -2 absent, -1 not run, 0 rejected, 1 accepted, 2 error.
  std::vector<int> status;
  void read(const std::vector<std::string>& bases, const std::vector<std::string>& names,
            const std::vector<int>& states) {
    if (names.size() != states.size()) throw std::invalid_argument("HLT names/status size mismatch");
    pass = false;
    status.assign(bases.size(), -2);
    for (unsigned p = 0; p < bases.size(); ++p) {
      for (unsigned i = 0; i < names.size(); ++i) {
        if (!matchesTriggerVersion(names[i], bases[p])) continue;
        // If multiple versions exist, any accepted version wins; otherwise error wins.
        if (states[i] == 1) status[p] = 1;
        else if (status[p] != 1) status[p] = std::max(status[p], states[i]);
      }
      pass = pass || status[p] == 1;
    }
  }
};
}  // namespace mergedRun3
#endif
