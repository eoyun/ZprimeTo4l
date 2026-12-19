# =============================================================================
# MergedLeptonNtuplizer cfg (Run 3) — DATA 2024 (MINIv6NANOv15 재처리), CRAB 제출용
#
# 26.11.26_22preEE (CMSSW_13_0_13) 의 cfg 를 24/25/26 용으로 옮김.
# CRAB 이 source.fileNames 를 덮어쓰므로 아래 파일은 로컬 테스트용 예시.
#
# 2025 data (26.12.19_25) 와의 차이는 GlobalTag, eventFilters 의 process 이름, 예시 입력뿐.
# GT 150X_dataRun3_v2 = MINIv6 재처리(PAT, CMSSW_15_0_2) 에 쓰인 GT (edmProvDump 26.12.19 확인).
# 이 데이터에는 PAT process 가 있으므로 METfilter 는 PAT.
# egammaEra: EgammaPostRecoTools 의 Run3 valid era 는 '2022-Prompt' 하나뿐이고
# runEnergyCorrections=False (VID 만) 이므로 모든 연도에 '2022-Prompt' 사용.
#
# 실행:  cmsRun runMergedLeptonNtuplizer_data2024_cfg.py
# 출력:  Events.root  (mergedLeptonNtuplizer/Events + norm/cutflow/meta)
# =============================================================================
import FWCore.ParameterSet.Config as cms

from Configuration.Eras.Era_Run3_cff import Run3
process = cms.Process('MERGEDLEPTONS', Run3)

process.load('FWCore.MessageService.MessageLogger_cfi')
process.MessageLogger.cerr.FwkReport.reportEvery = 1000

process.maxEvents = cms.untracked.PSet(
    input = cms.untracked.int32(-1)   # 테스트 땐 예: 2000
)

# ---- 입력 MiniAOD (crab 가 덮어씀; 로컬 테스트용 예시) ----
process.source = cms.Source('PoolSource',
    fileNames = cms.untracked.vstring(
        '/store/data/Run2024C/Muon0/MINIAOD/MINIv6NANOv15-v1/2530000/3e69b539-d3c8-4ab5-9f61-841d2d49b2af.root'
    )
)

process.options = cms.untracked.PSet(wantSummary = cms.untracked.bool(True))

# ---- 출력 ntuple ----
process.TFileService = cms.Service('TFileService',
    fileName = cms.string('Events.root')
)

# ---- electron ID producer 체인 + Global Tag ----
from ZprimeTo4l.MergedAnalysisRun3.mergedLeptonProducers_cff import setupMergedLeptonProducers
process.mergedLeptonProducers = setupMergedLeptonProducers(process, egammaEra='2022-Prompt')
process.GlobalTag.globaltag = cms.string('150X_dataRun3_v2')

# ---- ntuplizer ----
process.load('ZprimeTo4l.MergedAnalysisRun3.mergedLeptonNtuplizer_cfi')
process.mergedLeptonNtuplizer.isMC = cms.bool(False)
process.mergedLeptonNtuplizer.eventFilters = cms.InputTag('TriggerResults', '', 'PAT')
process.mergedLeptonNtuplizer.minLeptons = cms.uint32(0)   # 0 = skim 없음

process.p = cms.Path(process.mergedLeptonProducers + process.mergedLeptonNtuplizer)
