# Semi-merged muon analyses (merged mu + MET + collimated resolved pair)

Flat-ntuple (`mergedLeptonNtuplizer/Events`, production `../26.11.26_22preEE`) analyses,
LCG_104 PyROOT/RDataFrame, no CMSSW. One directory per channel; shared pieces in `common/`.

| Directory | Channel / role |
| --- | --- |
| `semiMerged3Mu/` | MM + 2 resolved mu (Run-2 reference `Analysis/plugins/MergedMuCRanalyzer.cc`) |
| `semiMerged2E1Mu/` | MM + 2 resolved e (modHEEP Run3 electrons, muon triggers) |
| `common/` | `samples.yaml` (lumi, datasets, xsec, signals), BDT, C++/python helpers, plotting, file lists, condor job/merge |

Each channel directory:

| File | Role |
| --- | --- |
| `cuts.py` | **every cut value / flag / region / variant of this channel** |
| `Selection*.h` | event logic of this channel (cutflow stages, MM, flags, regions); no cut values |
| `analyze.py` | channel objects, variables, selection call -> `common/anatools.run` |
| `plot.py` | -> `common/plotting.run` |
| `condor/submit.sh`, `condor/submit.sub` | one job per (dataset, chunk) of `common/condor/jobs.txt` |

Workflow (LCG_104: `source /cvmfs/sft.cern.ch/lcg/views/LCG_104/x86_64-el9-gcc11-opt/setup.sh; unset DISPLAY`)
```
common/condor/build_filelists.sh           # only when the ntuple production changes
cd semiMerged3Mu/condor && ./submit.sh     # same for semiMerged2E1Mu
../../common/condor/merge.sh               # after the jobs finish (from the channel condor/ dir)
cd .. && python3 plot.py                   # plots/<selection>/, cutflow + variant tables
```
Local test: `python3 semiMerged3Mu/analyze.py --dataset Muon_D --input common/condor/filelists/Muon_D.txt --maxFiles 2 --out test.root`

Merged-muon ID model year (`../../data/<year>_MergedMuon.json`, `cuts.MERGED_ID_MODEL` = `{year}` template):
`analyze.py --year 2024|2025|2022preEE`, else `$MERGED_YEAR`, else **2024**. Condor: `./submit.sh 2025`
(passes `condor_submit year=2025`; job gets `MERGED_YEAR` and the matching json). The chosen year/model
is stored in the output `cuts` TNamed (`MERGED_ID_YEAR`, `MERGED_ID_MODEL`).

Do not edit transferred sources while jobs are idle: condor copies them when each job starts.

Common to both channels: MM = global HighPt muon with merged-pool modiso; flags merged-mu BDT
score > 0.633 (`ID`) and 0.5 < pT(3 leptons)/MET < 1.5 (`Rpt`) are not in the cutflow; `VARIANTS`
in `cuts.py` (none, ID, Rpt, ID+Rpt) suffix the met/CR/SB/SR/metAll selections. Regions by
|dphi(MM, MET)|: SR < 0.3 <= CR < 0.6 <= SB. M_4l adds a missing muon with pT = MET and the MM's
eta/phi. No corrections; MC scaled by xsec * lumi / sum(genWeight). SR data blinded in analyze.py
(no SR histogram is ever written for data); SR-including selections are MC/signal only.
