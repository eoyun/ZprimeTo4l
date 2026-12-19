# =============================================================================
# MergedLeptonNtuplizer cfg (Run 3) — MC 2024 (RunIII2024Summer24), CRAB 제출용
#
# 26.11.26_22preEE (CMSSW_13_0_13) 의 cfg 를 24/25/26 용으로 옮김.
# CRAB 이 source.fileNames 를 덮어쓰므로 아래 파일은 로컬 테스트용 예시.
#
# GTv2 / GTv4 두 버전이 있고 차이는 GlobalTag 뿐.
# GT 150X_mcRun3_2024_realistic_v2 = MiniAODv6 production GT (edmProvDump 26.12.19 확인).
# MC 는 generator / slimmedAddPileupInfo / prunedGenParticles 를 읽음. METfilter 는 PAT.
# egammaEra: EgammaPostRecoTools 의 Run3 valid era 는 '2022-Prompt' 하나뿐이고
# runEnergyCorrections=False (VID 만) 이므로 모든 연도에 '2022-Prompt' 사용.
#
# 실행:  cmsRun runMergedLeptonNtuplizer_MC2024_GTv2_cfg.py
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
        '/store/mc/RunIII2024Summer24MiniAODv6/ZZto4L_TuneCP5_13p6TeV_powheg-pythia8/MINIAODSIM/150X_mcRun3_2024_realistic_v2-v2/2520000/60de118a-1654-42ea-880b-5a6f98d8a9cb.root'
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
process.GlobalTag.globaltag = cms.string('150X_mcRun3_2024_realistic_v2')

# ---- ntuplizer ----
process.load('ZprimeTo4l.MergedAnalysisRun3.mergedLeptonNtuplizer_cfi')
process.mergedLeptonNtuplizer.isMC = cms.bool(True)
process.mergedLeptonNtuplizer.eventFilters = cms.InputTag('TriggerResults', '', 'PAT')
process.mergedLeptonNtuplizer.minLeptons = cms.uint32(0)   # 0 = skim 없음

process.p = cms.Path(process.mergedLeptonProducers + process.mergedLeptonNtuplizer)
