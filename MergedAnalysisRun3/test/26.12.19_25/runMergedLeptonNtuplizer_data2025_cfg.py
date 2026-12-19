# =============================================================================
# MergedLeptonNtuplizer cfg (Run 3) — DATA 2025 (PromptReco), CRAB 제출용
#
# 26.11.26_22preEE (CMSSW_13_0_13) 의 cfg 를 24/25/26 용으로 옮김.
# CRAB 이 source.fileNames 를 덮어쓰므로 아래 파일은 로컬 테스트용 예시.
#
# 2024 data (26.12.19_24) 와의 차이는 GlobalTag, eventFilters 의 process 이름, 예시 입력뿐.
# GT 150X_dataRun3_Prompt_v1 = 2025 PromptReco GT (edmProvDump 26.12.19 확인).
# PromptReco MINIAOD 는 RECO process 하나뿐(PAT 없음, CMSSW_15_0_X) → METfilter 는 RECO.
# egammaEra: EgammaPostRecoTools 의 Run3 valid era 는 '2022-Prompt' 하나뿐이고
# runEnergyCorrections=False (VID 만) 이므로 모든 연도에 '2022-Prompt' 사용.
#
# 실행:  cmsRun runMergedLeptonNtuplizer_data2025_cfg.py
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
        '/store/data/Run2025C/Muon0/MINIAOD/PromptReco-v1/000/392/296/00000/9d327477-4bce-4354-a666-582f67ae080e.root'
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
process.GlobalTag.globaltag = cms.string('150X_dataRun3_Prompt_v1')

# ---- ntuplizer ----
process.load('ZprimeTo4l.MergedAnalysisRun3.mergedLeptonNtuplizer_cfi')
process.mergedLeptonNtuplizer.isMC = cms.bool(False)
process.mergedLeptonNtuplizer.eventFilters = cms.InputTag('TriggerResults', '', 'RECO')
process.mergedLeptonNtuplizer.minLeptons = cms.uint32(0)   # 0 = skim 없음

process.p = cms.Path(process.mergedLeptonProducers + process.mergedLeptonNtuplizer)
