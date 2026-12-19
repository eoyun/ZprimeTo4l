# MergedAnalysisRun3 lepton ntuplizer

MiniAOD -> `mergedLeptonNtuplizer/Events`, one row per retained event and flat
`muon_*` / `electron_*` arrays. This package only produces inputs for downstream
merged ID and 2l+MM analysis. BDT inference, candidate building, missing-muon p4,
m3l/m4l, CR/SR selection, SF and momentum corrections are not implemented here.

## Selection contract (schema v4)

- PV: first `offlineSlimmedPrimaryVertices` entry, as in Run-2 `Analysis`.
  Events with no PV are dropped; no extra good-PV cut is introduced.
- Muon storage is the UNION of the resolved and merged acceptance pools below. Original MiniAOD index is
  retained; global HighPt and TrackerHighPt flags are stored separately.
  - `passMergedBaseline`: global HighPt, reco pT >= 20 GeV, |reco eta| <= 2.4,
    following `Analysis/plugins/MergedMuCRanalyzer.cc`. No isolation cut.
  - `passResolvedAcceptance`: HighPt OR TrackerHighPt, TuneP pT >= 20 GeV,
    |reco eta| <= 2.4, following `Analysis/plugins/ResolvedMuCRanalyzer.cc`.
  - `passMergedAcceptance`: HighPt OR TrackerHighPt, reco pT >= 20 GeV,
    |reco eta| <= 2.4 (the MergedMuCRanalyzer isolation pool).
  - `passResolved`: resolved acceptance plus valid Run-2 modified track
    isolation / TuneP pT < 0.1. This is an object flag, not an event/pair selection.
  - `passMergedIso`: merged acceptance plus merged-pool isolation / TuneP pT < 0.1.
  - Objects failing both HighPt IDs are not stored. This production does NOT
    support a later loose-muon baseline or Run-2 nonHighPt fake denominator.
- Electron storage: valid supercluster, |etaSC| <= 2.5, excluding the OPEN
  interval 1.4442 < |etaSC| < 1.566 (Run-2 pre-ID acceptance). All pT are retained;
  `passRun2Pt` records pT > 20 GeV (the modified-HEEP MinPtCut). Electron IDs are
  EVALUATED AND STORED, never applied: `passHeepV70`/`heepV70Bitmap` (standard
  baseline), `passModHeep`/`modHeepBitmap` (ModifiedHEEP), and
  `passModifiedHEEPRun3ID`/`bitmapModifiedHEEPRun3ID` (ModifiedHEEPRun3), from VID
  in `egammaPostRecoSeq`. The ModifiedHEEP ValueMap inputs (`modTrkIso`, union5x5
  shapes, `dEtaInSeed2nd`, `dPhiInSC2nd`, `dPerpIn`, `alpha*`, `normDParaIn`), both
  modified ECAL isolations, `seedGain` and `addGsfIdx` (MiniAOD index of the electron
  owning the additional GSF track, -1 if none) are stored as in ResolveAnalysisRun3.
  The producer chain is `python/mergedLeptonProducers_cff.py`; all its products
  are required, so a missing producer stops the job instead of filling -999.
- No HLT, event-filter, MET, mass, charge, isolation, channel or multiplicity
  hard cut (except optional `minLeptons`, default 0). Electron-only events remain.
  The ntuple therefore preserves the proposed low-mass CR without importing
  the old m3mu >= 50 GeV / MET > 50 GeV event cuts.

## Muon quantities

`muon_pt/eta/phi/mass/energy` are the unmodified PAT/reco p4; `muon_tuneP_*`
are separate. Do not treat one as the other. Inner/outer/global/best track
kinematics and validity, track-quality/ID inputs, calorimeter energy,
segment/calo compatibility and kink variables follow `MergedLepton/plugins/MergedMuon.cc`.
`muon_isHighPt` / `muon_isTrackerHighPt` are the CMSSW `muon::isHighPtMuon` /
`muon::isTrackerHighPtMuon` decisions at the first PV, evaluated independently (a
muon can pass both). All their inputs are stored, including `tuneP_nValidMuonHits`,
`expectedMatchedStations`, `stationMask` and `nMatchedRPCLayers` used by the
one-matched-station recovery in the global HighPt ID.
No trained feature list or model is required to produce this ntuple.

Three modified isolations are stored in GeV, with `relIso*` = value / TuneP pT,
neighbor source index and a < 0.1 flag:

| Branch | Companion pool | Flag |
| --- | --- | --- |
| `muon_modifiedtrackiso` | HighPt OR TrackerHighPt, no acceptance (`MergedLepton/interface/MuonTrackIsolation.h`) | `passStudyIso` |
| `muon_modifiedIsoRun2` | Resolved acceptance (TuneP pT) + HighPt/TrackerHighPt, ResolvedMuCRanalyzer | `passResolved` |
| `muon_modifiedIsoMerged` | Merged acceptance (reco pT) + HighPt/TrackerHighPt, MergedMuCRanalyzer | `passMergedIso` |

All subtract only the inner-track pT of the eligible companion with highest
TuneP pT. The matching uses reco muon vs companion inner-track directions,
inclusive 0.01 <= dR <= 0.3, |delta vz| <= 0.2, and SIGNED dxyBS <= 0.1.
Negative isolation is retained. Companion source indices are stored; a study
companion can be absent from the stored muon array. Compute before filtering.
Missing beam spot or invalid raw isolation gives -999 and `modifiedIsoValid=0`;
invalid isolation can never pass the resolved flag. Equal-pT ties use input order.

Optional track quantities use -999 (float) / -1 (int). Calorimeter and combined
quality values are kept as returned by MiniAOD, matching the study; their
validity flags are stored separately. No invalid BDT score is fabricated.

## Event information

- `genWeight` is a double, with full signed generator weight (data=1).
  `norm` stores Nevents, sumGenWeights, sumGenWeights2 BEFORE PV/skim rejection.
- `met_*` / `puppiMet_*` read PF `slimmedMETs` / `slimmedMETsPuppi` respectively.
  Each stores pt, phi, px, py, sumEt and valid for the embedded nominal p4
  (existing names such as `met_pt`) and the following nominal correction levels:
  `raw`, `type1`, `type01`, `xy`, `type1XY`, `type01XY`, `type1Smear`,
  `type01Smear`, `type1SmearXY`, `type01SmearXY`. For example,
  `met_raw_pt`, `met_type1XY_phi`, `puppiMet_raw_pt`, `puppiMet_type1_pt`.
  `xy` means PAT TypeXY (XY for raw); `type1XY` means PAT Type1XY. Each pT/phi
  pair comes from the SAME correction level. The ntuplizer reads embedded
  correction payloads; it does not run a new era-dependent JEC/XY calibration
  or construct the missing-muon p4. Up/down systematic shifts are not stored.
  Missing/empty MET, unavailable correction slots and nonfinite values produce
  valid=false and -999 values. Correction-vector bounds are checked BEFORE the
  CMSSW API call, which otherwise can index missing payloads without checking.
  `correctionSlots` and `legacyPayload` record the payload layout for each MET.
  IMPORTANT: valid means the payload is safely readable and the result finite,
  not that the correction was physically applied. PAT initializes unused slots
  to zero and supplies no per-slot producer-filled flag, so an unfilled XY or
  smear level may equal nominal/Type1. Verify the input production's calibration
  provenance before choosing the analysis MET; a nonzero-shift test cannot
  establish validity either. The API levels are preserved without guessing.
- Full HLT and event-filter names/status arrays: -1=not run, 0=reject, 1=accept,
  2=error. Do not interpret nonzero as accepted.
- `hlt_passSingleHighPtMuon` records the Run-3 OR of `HLT_Mu50_v*`,
  `HLT_CascadeMu100_v*`, and `HLT_HighPtTkMu100_v*`. This is an event decision,
  not an offline muon/trigger-object match or an event hard cut.
  `hlt_singleHighPtMuon_status` follows the configuration's `singleHighPtMuonPaths`
  order; -2 means absent from the input menu, with other codes as above.
  Configuration stores unversioned base names; only `_v<digits>` is matched.
  The default matches `Analysis/python/ResolvedMuCRanalyzerRun3_cfi.py`.
  All three paths were verified in the official GRun dataset-menu snapshots for
  [CMSSW_12_4_X](https://github.com/cms-sw/cmssw/blob/CMSSW_12_4_X/HLTrigger/Configuration/python/HLTrigger_Datasets_GRun_cff.py),
  [CMSSW_13_0_X](https://github.com/cms-sw/cmssw/blob/CMSSW_13_0_X/HLTrigger/Configuration/python/HLTrigger_Datasets_GRun_cff.py), and
  [CMSSW_14_0_X](https://github.com/cms-sw/cmssw/blob/CMSSW_14_0_X/HLTrigger/Configuration/python/HLTrigger_Datasets_GRun_cff.py)
  on 2026-11-20. These snapshots establish menu presence, not availability,
  prescales or efficiency for every Run-3 data-taking run. `HLT_Mu55` also exists
  in these menus but is not part of the existing analysis's three-path OR.
- Trigger objects retain p4 direction, PDG id, trigger types, filter labels and paths satisfying
  `hasPathName(path,true,true)`. `typeOffsets`, `pathOffsets` and `labelOffsets` have Nobjects+1
  entries; object i uses flat entries [offset[i], offset[i+1]). Match only to
  paths accepted in `hlt_status`. Required trigger products fail loudly if absent.
- MC hard-process final-state gen electrons/muons are stored independently of
  reco selection for downstream matching. No truth label selects reco objects.
  Data does not read generator, pileup or gen particle products.
- `meta` records schema v4, isMC, and unapplied lepton correction/ID flags.
  `configuration` is a TNamed containing the complete analyzer ParameterSet.

## Build and run

From a CMSSW_13_0_13 runtime in this working area:

```bash
scram b -j 4 ZprimeTo4l/MergedAnalysisRun3 testMergedRun3MuonIsolation testMergedRun3MetSnapshot testMergedRun3HighPtMuonTrigger
edmPluginRefresh "$CMSSW_BASE/lib/$SCRAM_ARCH/pluginZprimeTo4lMergedAnalysisRun3Plugins.so"
cmsRun ZprimeTo4l/MergedAnalysisRun3/test/runLeptonNtuplizer_cfg.py maxEvents=0 outputFile=/tmp/leptons_empty.root
python3 ZprimeTo4l/MergedAnalysisRun3/test/checkEmptyNtuple.py /tmp/leptons_empty.root
"$CMSSW_BASE/test/$SCRAM_ARCH/testMergedRun3MuonIsolation"
"$CMSSW_BASE/test/$SCRAM_ARCH/testMergedRun3MetSnapshot"
"$CMSSW_BASE/test/$SCRAM_ARCH/testMergedRun3HighPtMuonTrigger"
```

Paths above assume execution from `$CMSSW_BASE/src`. For real input:

```bash
cmsRun ZprimeTo4l/MergedAnalysisRun3/test/runLeptonNtuplizer_cfg.py inputFiles=file:/path/to/MiniAOD.root isMC=True maxEvents=100 outputFile=Leptons.root
```

For data use `isMC=False`. Event-filter process defaults to PAT for MC and RECO
for data; override `filterProcess=PAT` if the actual production requires it.
The electron-ID producer chain needs a GlobalTag (option `globalTag`; default
130X_mcRun3_2022_realistic_v5 for MC, 130X_dataRun3_v2 for data). No BDT model
or correction payload is needed.

The zero-event smoke check validates loading, configuration and ROOT booking;
it does not validate MiniAOD event reading or physics yields. A representative
data and MC event sample will still be needed before production.
