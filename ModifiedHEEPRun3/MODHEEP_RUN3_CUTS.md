# Modified HEEP Run3 ID — cut record

`idName = "ModifiedHEEPRun3ID"`. Reference for *which cuts* go into the modified
HEEP Run-3 electron ID, and *when* any cut value changed. Keep this file in sync
whenever a cut in `ModifiedHEEPRun3` is modified.

Defined in:
- `ModifiedHEEPRun3/python/Identification/modifiedHeepElectronID_cff.py` — working points + overrides
- `ModifiedHEEPRun3/python/Identification/modifiedHeepElectronID_tools.py` — `configureModifiedHEEPElectronID()` cutflow + cut PSets

Base working points: `WP_HEEP70_EB` / `WP_HEEP70_EE` (standard HEEP V70), deep-copied then overridden.

---

## Change log

| Date | Cut | Change | Tag |
|------|-----|--------|-----|
| 2026-11-27 | #7 trkIso (trkIsoConstTerm, EB & EE) | **5 → 10 GeV** (flat, slope=0) | `2026-11-27_trkIso10` |
| 2026-12-03 | 2nd-track selection (`addTrkMinPt`, EB & EE) | **10 → 5 GeV** — affects #2, #5, #7, #8 via the 2nd track | `2026-12-03_trkIso10_addTrkPt5` |

> Tag string lives in the config as `modHeepRun3CutTag` (`modifiedHeepElectronID_cff.py`).
> Files produced on/after 2026-11-27 use the loosened trkIso = 10 GeV cut; earlier
> productions use trkIso = 5 GeV.
> Files produced on/after 2026-12-03 also use the lowered 2nd-track pT threshold (5 GeV);
> earlier productions use 10 GeV.

---

## Current cutflow (12 cuts)

Order follows `configureModifiedHEEPElectronID()` in `modifiedHeepElectronID_tools.py`.
"Modified" = custom ZprimeTo4l cut (secondary-GSF-track aware); otherwise standard HEEP V70.
Bitmap bit = position in `electron_bitmapModifiedHEEPRun3ID` (bit 0 = cut #0).

| # / bit | cut | type | value / note |
|---------|-----|------|--------------|
| 0 | MinPt | std | pT > 20 GeV (`psetMinPtCut(cutValue=20.)`) — note: V70 uses ET > 35 |
| 1 | SCEta multi-range | std | fiducial, EB/EE gap excluded |
| 2 | dEtaInSeed | **mod** | std `dEtaInSeedCut`; modified → 0.004 (EB) when 2nd GSF track; EE common 0.01 (OR with `dPerpIn`); `barrelCutOff=1.479` |
| 3 | dPhiIn | std | `wp.dPhiInCut` |
| 4 | full5x5 σ_iηiη (+sat) | std | EE override 0.1 |
| 5 | E2x5/E5x5 (& E1x5/E5x5) (+sat) | **mod** | `maxNrSatCrysIn5x5 = 0`; thresholds from wp |
| 6 | H/E linear | std | `wp` E/rho terms |
| **7** | **trkPtIso** | **mod** | `GsfEleValueMapIsoRhoCut`, value = `ModifiedHEEPIDVarValueMapsRun3:eleTrkPtIso`; **flat 10 GeV** (constTerm=10, slope=0) — *changed 2026-11-27, was 5 GeV* |
| 8 | EmHadD1 iso rho | **mod** | value = `ModifiedEcalRecHitIsolationSconeRun3:EcalRecHitIso`; EB/EE slope+const from wp |
| 9 | dxy | std | `wp.dxyCut` |
| 10 | missing hits | std | `wp.missingHitsCut` |
| 11 | ecalDriven | std | ecalDrivenSeed required |

### EE / EB working-point overrides (in `modifiedHeepElectronID_cff.py`)

| field | EB | EE | source |
|-------|----|----|--------|
| dEtaInSeedCut | V70 | **0.01** | cff override |
| full5x5SigmaIEtaIEtaCut | V70 | **0.1** | cff override |
| trkIsoConstTerm | **10.0** | **10.0** | cff override (2026-11-27; V70 = 5.0) |
| trkIsoSlopeTerm / trkIsoSlopeStart | 0.0 / 0.0 | 0.0 / 0.0 | V70 (unchanged) |

### 2nd (additional) track selection (in `ModifiedHEEPRun3/python/ModifiedElectronTrackIsolations_cfi.py`)

Used by `ModifiedHEEPIDVarValueMapsRun3` to pick the 2nd track that the modified cuts
(#2, #5, #7, #8) use. Same values for EB and EE except `maxDZ`.

| field | value | note |
|-------|-------|------|
| addTrkMinPt | **5.0 GeV** | changed 2026-12-03, was 10.0 |
| addTrkDR2 | 0.4 | squared in code → ΔR(ele GSF, add trk) ≤ 0.4 |
| maxDZ | 0.1 cm (EB) / 0.5 cm (EE) | |
| minHits / minPixelHits | 8 / 1 | |
| addTrkREguard | 0.001 | packed cands within ΔR<0.001 of the closest CTF track are skipped |
| addTrkHoE | 0.1 | packed cands: hcalFraction < H/E/(1+H/E) |

---

## Notes
- trkIso is flat (slope = 0), so the cut is simply `eleTrkPtIso < 10 GeV` regardless of ET.
- Changing `trkIsoConstTerm` only affects the **cut applied at ntuple production** (the
  `passModifiedHEEPRun3ID` / `bitmapModifiedHEEPRun3ID` stored in the ntuple). Re-run the
  ntuplizer to pick up the change; the condor efficiency filler (`fillHeepEffi`) only reads
  the stored bitmap.
- Efficiency study consuming this ID: `ResolveAnalysisRun3/test/condor/HeepEffiCore.h`
  (bit order there — `kCutKeys` — matches the table above).
