# semiMerged3Mu_mmBDT

Copy of ../semiMerged3Mu with one difference in cuts.py: `MM_BY_BDT = True`
(MM = global HighPt muon with the highest merged-ID BDT score; the other two muons form the resolved pair).
../semiMerged3Mu uses `MM_BY_BDT = False` (MM = muon outside the min-dR pair). Both use PAIR_DR_MAX = 99 (no dR cut).
Created 2026-12-18 to compare the two MM choices; keep Selection3Mu.h / analyze.py in sync with ../semiMerged3Mu.
