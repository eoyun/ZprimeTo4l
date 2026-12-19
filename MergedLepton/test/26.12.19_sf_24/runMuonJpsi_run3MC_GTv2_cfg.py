# =============================================================================
# MuonJpsi cfg (Run 3) — MC 2024 (RunIII2024Summer24 MiniAODv6), GT v2, CRAB 제출용
# 26.11.05_sf 의 cfg 를 기반으로 함. CRAB 이 source.fileNames 를 덮어씀(아래는 로컬 테스트용 예시).
# =============================================================================
import FWCore.ParameterSet.Config as cms
from Configuration.Eras.Era_Run3_cff import Run3

process = cms.Process('MuonJpsiAnalyzer',Run3)

process.load('Configuration.StandardSequences.EndOfProcess_cff')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('FWCore.Modules.printContent_cfi')
process.load('Configuration.EventContent.EventContent_cff')

process.maxEvents = cms.untracked.PSet(
    input = cms.untracked.int32(-1)
)

process.source = cms.Source("PoolSource",
    fileNames = cms.untracked.vstring(
    # 'file:MiniAOD.root'
    #'/store/data/Run2022C/ParkingSingleMuon0/MINIAOD/PromptReco-v1/000/356/489/00000/4144d69c-dc68-4443-b307-765fdaaef674.root'
    #'/store/data/Run2022C/ParkingSingleMuon0/MINIAOD/PromptReco-v1/000/356/488/00000/05236315-30ed-4c16-9288-2a5b7c8786e0.root'
    '/store/mc/RunIII2024Summer24MiniAODv6/ButoJpsiK-Jpsito2Mu_TuneCP5_13p6TeV_pythia8-evtgen/MINIAODSIM/150X_mcRun3_2024_realistic_v2-v2/120000/4f6475b2-2636-4c3c-8c74-d371ef47a6fa.root'
    #'/store/data/Run2022E/Muon/MINIAOD/PromptReco-v1/000/359/045/00000/f0d64bed-172f-470b-bdf3-7abc1be22c5d.root'
    #"/store/mc/Run3Summer22MiniAODv4/DYto2L-4Jets_MLL-50_TuneCP5_13p6TeV_madgraphMLM-pythia8/MINIAODSIM/130X_mcRun3_2022_realistic_v5-v2/2520000/017afd05-e111-41dc-9802-86e708952417.root"
    ),
    secondaryFileNames = cms.untracked.vstring()
)

#process.options = cms.untracked.PSet( wantSummary = cms.untracked.bool(True),SkipEvent = cms.untracked.vstring('ProductNotFound') )
process.options = cms.untracked.PSet( wantSummary = cms.untracked.bool(True) )

process.TFileService = cms.Service("TFileService",
    fileName = cms.string('out.root')
)

process.MessageLogger.cerr.FwkReport.reportEvery = 1000
process.printContent.verbose = True

process.load("Configuration.Geometry.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
process.GlobalTag.globaltag = cms.string("150X_mcRun3_2024_realistic_v2")  # MiniAODv6 production GT, edmProvDump 26.12.19 확인

process.load("TrackingTools.TransientTrack.TransientTrackBuilder_cfi")
process.load("Geometry.CommonTopologies.bareGlobalTrackingGeometry_cfi")
process.load("RecoLocalCalo.EcalRecAlgos.EcalSeverityLevelESProducer_cfi")
process.load("ZprimeTo4l.ModifiedHEEP.ModifiedHEEPIdVarValueMapProducer_cfi")
process.load("ZprimeTo4l.ModifiedHEEP.ModifiedEcalRecHitIsolationScone_cfi")
process.load("ZprimeTo4l.MergedLepton.MergedLeptonIDProducer_cfi")
process.load("ZprimeTo4l.MergedLepton.MuonJpsi_cfi")


runVIDmodules = [
    'RecoEgamma.ElectronIdentification.Identification.heepElectronID_HEEPV70_cff',
    'ZprimeTo4l.ModifiedHEEP.Identification.modifiedHeepElectronID_cff',
    'ZprimeTo4l.MergedLepton.Identification.mergedElectronID_20UL18_cff'
]

from RecoEgamma.EgammaTools.EgammaPostRecoTools import setupEgammaPostRecoSeq
setupEgammaPostRecoSeq(process,
                       runEnergyCorrections=False,
                       runVID=True,
                       eleIDModules=runVIDmodules,
                       phoIDModules=[],
                       era='2022-Prompt')

process.modifiedHEEPIDVarValueMaps2nd = process.ModifiedHEEPIDVarValueMaps.clone(
    elesMiniAOD=cms.InputTag("slimmedElectrons")
)


process.evtCounter = cms.EDAnalyzer('SimpleEventCounter')
process.evtCounter.isMC = cms.bool(True)

from HLTrigger.HLTfilters.hltHighLevel_cfi import hltHighLevel
process.hltFilter = hltHighLevel.clone()
process.hltFilter.throw = cms.bool(False)
#process.hltFilter.HLTPaths = cms.vstring("HLT_IsoMu24*") # HLT_Mu9_IP6_part* # HLT_IsoMu24_v*
process.hltFilter.HLTPaths = ["HLT_Mu55_v*","HLT_Mu50_v*","HLT_CascadeMu100_v*","HLT_HighPtTkMu100_v*"] # HLT_Mu9_IP6_part* # HLT_IsoMu24_v*
process.hltFilter.TriggerResultsTag = cms.InputTag("TriggerResults","","HLT")

process.MuonJpsi.isMC = cms.bool(True)

process.p = cms.Path(
    process.evtCounter+
    #process.hltFilter+
    process.egammaPostRecoSeq+
    process.MuonJpsi
)

# Automatic addition of the customisation function from Configuration.DataProcessing.Utils
from Configuration.DataProcessing.Utils import addMonitoring

#call to customisation function addMonitoring imported from Configuration.DataProcessing.Utils
process = addMonitoring(process)

# Add early deletion of temporary data products to reduce peak memory need
from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)
# End adding early deletion
