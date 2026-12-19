#ifndef ZprimeTo4l_MergedAnalysisRun3_MetSnapshot_h
#define ZprimeTo4l_MergedAnalysisRun3_MetSnapshot_h

#include <array>
#include <cmath>
#include <initializer_list>
#include "DataFormats/PatCandidates/interface/MET.h"
#include "ZprimeTo4l/MergedAnalysisRun3/interface/NtupleSchema.h"

namespace mergedRun3 {
struct MetValues {
  bool valid = false;
  float pt = schema::missing, phi = schema::missing, px = schema::missing,
        py = schema::missing, sumEt = schema::missing;

  void assign(double x, double y, double sum) {
    *this = {};
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(sum)) return;
    px = x; py = y; pt = std::hypot(x, y); phi = std::atan2(y, x); sumEt = sum;
    valid = std::isfinite(px) && std::isfinite(py) && std::isfinite(pt) && std::isfinite(sumEt);
    if (!valid) *this = {};
  }
};

struct MetLevel {
  const char* name;
  pat::MET::METCorrectionLevel level;
  std::initializer_list<pat::MET::METCorrectionType> components;
};
// These are nominal correction levels, not uncertainty shifts. Keep pt and phi
// from the SAME level; e.g. Type1 pt combined with TypeXY phi is not a p4.
inline const std::array<MetLevel, 10> metLevels{{
    {"raw", pat::MET::Raw, {pat::MET::None}},
    {"type1", pat::MET::Type1, {pat::MET::T1}},
    {"type01", pat::MET::Type01, {pat::MET::T1, pat::MET::T0}},
    {"xy", pat::MET::TypeXY, {pat::MET::TXYForRaw}},
    {"type1XY", pat::MET::Type1XY, {pat::MET::T1, pat::MET::TXY}},
    {"type01XY", pat::MET::Type01XY, {pat::MET::T1, pat::MET::T0, pat::MET::TXYForT01}},
    {"type1Smear", pat::MET::Type1Smear, {pat::MET::T1, pat::MET::Smear}},
    {"type01Smear", pat::MET::Type01Smear, {pat::MET::T1, pat::MET::T0, pat::MET::Smear}},
    {"type1SmearXY", pat::MET::Type1SmearXY, {pat::MET::T1, pat::MET::Smear, pat::MET::TXYForT1Smear}},
    {"type01SmearXY", pat::MET::Type01SmearXY,
      {pat::MET::T1, pat::MET::T0, pat::MET::Smear, pat::MET::TXYForT01Smear}}}};

// CMSSW_13_0_13 MET::corP2/corSumEt index protected payload vectors without
// bounds checks. Inspect a COPY before calling the public API, avoiding UB on
// empty/truncated products. No cast of a base object to a derived object.
// Slot existence does NOT establish that a producer filled that correction:
// setCorShift resizes the whole vector with zeros, with no per-slot validity bit.
class CheckedMetPayload : public pat::MET {
public:
  explicit CheckedMetPayload(const pat::MET& met) : pat::MET(met) {}
  unsigned correctionSlots() const { return corrections_.size(); }
  bool legacy() const { return !uncertaintiesRaw_.empty() || !uncertaintiesType1_.empty(); }
  bool readable(const MetLevel& level) const {
    if (legacy()) {
      if (level.level != Raw && level.level != Type1) return false;
      const auto& values = level.level == Raw ? uncertaintiesRaw_ : uncertaintiesType1_;
      return values.size() == 1 || values.size() > static_cast<unsigned>(NoShift);
    }
    for (const auto component : level.components)
      if (corrections_.size() <= static_cast<unsigned>(component)) return false;
    return uncertainties_.empty() || uncertainties_.size() > static_cast<unsigned>(NoShift);
  }
};

struct MetSnapshot {
  MetValues nominal;
  std::array<MetValues, metLevels.size()> corrected;
  unsigned correctionSlots = 0;
  bool legacyPayload = false;

  void read(const pat::MET* met) {
    *this = {};
    if (!met) return;
    nominal.assign(met->px(), met->py(), met->sumEt());
    const CheckedMetPayload checked(*met);
    correctionSlots = checked.correctionSlots();
    legacyPayload = checked.legacy();
    for (unsigned i = 0; i < metLevels.size(); ++i) {
      if (!checked.readable(metLevels[i])) continue;
      const auto value = checked.corP2(metLevels[i].level);
      corrected[i].assign(value.px, value.py, checked.corSumEt(metLevels[i].level));
    }
  }
};
}  // namespace mergedRun3
#endif
