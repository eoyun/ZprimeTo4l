#ifndef ZprimeTo4l_MergedAnalysisRun3_MergedMuBDT_h
#define ZprimeTo4l_MergedAnalysisRun3_MergedMuBDT_h
// Merged-muon ID: XGBoost (binary:logistic) forest evaluated in C++.
// The trees are read from the xgboost JSON in python (analyze.py: load_merged_id) and copied here.
// Features (training order): emS25, hadS9, hoS9, EoP, emCoreFrac1over25, hadCoreFrac, emhadFrac,
// with EoP = (em+had)/pT (reco muon pT), emCoreFrac1over25 = em/emS25, hadCoreFrac = had/hadS9,
// emhadFrac = em/had (0 when the denominator is 0).
#include <array>
#include <cmath>
#include <vector>

namespace mergedMuAna {

struct MergedMuBDT {
  static constexpr int kNFeatures = 7;
  std::vector<int> treeRoot;                 // first node of each tree in the flat arrays
  std::vector<int> left, right, feature;     // left < 0: leaf
  std::vector<float> threshold;              // split value, or leaf value for a leaf
  std::vector<char> defaultLeft;
  double baseMargin = 0.;                    // logit(base_score)

  void addTree(const std::vector<int>& l, const std::vector<int>& r, const std::vector<int>& f,
               const std::vector<float>& thr, const std::vector<int>& dl) {
    const int off = left.size();
    treeRoot.push_back(off);
    for (std::size_t i = 0; i < l.size(); ++i) {
      left.push_back(l[i] < 0 ? -1 : l[i] + off);
      right.push_back(r[i] < 0 ? -1 : r[i] + off);
      feature.push_back(f[i]);
      threshold.push_back(thr[i]);
      defaultLeft.push_back(dl[i]);
    }
  }

  // xgboost convention: go left if x < threshold (missing -> default direction).
  float score(const std::array<float, kNFeatures>& x) const {
    double margin = baseMargin;
    for (int n : treeRoot) {
      while (left[n] >= 0) {
        const float v = x[feature[n]];
        n = std::isnan(v) ? (defaultLeft[n] ? left[n] : right[n]) : (v < threshold[n] ? left[n] : right[n]);
      }
      margin += threshold[n];
    }
    return 1. / (1. + std::exp(-margin));
  }
};

inline std::array<float, MergedMuBDT::kNFeatures> mergedIdFeatures(float emS25, float hadS9, float hoS9,
                                                                    float em, float had, float recoPt) {
  return {emS25, hadS9, hoS9,
          recoPt != 0.f ? (em + had) / recoPt : 0.f,
          emS25 != 0.f ? em / emS25 : 0.f,
          hadS9 != 0.f ? had / hadS9 : 0.f,
          had != 0.f ? em / had : 0.f};
}

}  // namespace mergedMuAna
#endif
