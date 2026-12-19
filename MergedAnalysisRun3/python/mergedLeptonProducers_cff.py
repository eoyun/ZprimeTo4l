import FWCore.ParameterSet.Config as cms

# Producer chain required by MergedLeptonNtuplizer (schema v4), the same chain as
# ResolveAnalysisRun3: modified-HEEP ValueMaps (Run-2 and Run-3 packages), VID through
# egammaPostRecoSeq (HEEP V70, modifiedHeepElectronID, ModifiedHEEPRun3ID), second
# producer instances keyed on the post-reco slimmedElectrons, and the seed-gain map.
#
# The caller must set process.GlobalTag.globaltag (data and MC differ) and put the
# returned sequence before the ntuplizer in the path.
from RecoEgamma.EgammaTools.EgammaPostRecoTools import setupEgammaPostRecoSeq
from ZprimeTo4l.ResolveAnalysisRun3.ModHeepSecondInstances_cff import setupModHeepSecondInstances

vidModules = [
    'RecoEgamma.ElectronIdentification.Identification.heepElectronID_HEEPV70_cff',
    'ZprimeTo4l.ModifiedHEEP.Identification.modifiedHeepElectronID_cff',
    'ZprimeTo4l.ModifiedHEEPRun3.Identification.modifiedHeepElectronID_cff',
]

def setupMergedLeptonProducers(process, egammaEra='2022-Prompt'):
    # Conditions: ECAL rechit isolation and track extrapolation need geometry/B field.
    process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')
    process.load('Configuration.Geometry.GeometryRecoDB_cff')
    process.load('Configuration.StandardSequences.MagneticField_cff')
    process.load('TrackingTools.TransientTrack.TransientTrackBuilder_cfi')
    process.load('RecoLocalCalo.EcalRecAlgos.EcalSeverityLevelESProducer_cfi')

    # First instances: inputs of the VID modules, keyed on the input-MiniAOD electrons.
    process.load('ZprimeTo4l.ModifiedHEEP.ModifiedHEEPIdVarValueMapProducer_cfi')
    process.load('ZprimeTo4l.ModifiedHEEP.ModifiedEcalRecHitIsolationScone_cfi')
    process.load('ZprimeTo4l.ModifiedHEEPRun3.ModifiedHEEPIdVarValueMapProducer_cfi')
    process.load('ZprimeTo4l.ModifiedHEEPRun3.ModifiedEcalRecHitIsolationScone_cfi')

    # Energy scale/smearing is applied downstream (correctionlib): no .dat files needed.
    setupEgammaPostRecoSeq(process,
                           runEnergyCorrections=False,
                           runVID=True,
                           eleIDModules=vidModules,
                           phoIDModules=[],
                           era=egammaEra)

    # Second instances: keyed on the post-reco slimmedElectrons read by the ntuplizer.
    secondInstances = setupModHeepSecondInstances(process)

    process.seedGainEle = cms.EDProducer('ElectronSeedGainProducer',
        src = cms.InputTag('slimmedElectrons'))

    return cms.Sequence(
        process.ModifiedHEEPIDVarValueMaps
        + process.ModifiedEcalRecHitIsolationScone
        + process.ModifiedHEEPIDVarValueMapsRun3
        + process.ModifiedEcalRecHitIsolationSconeRun3
        + process.egammaPostRecoSeq
        + secondInstances
        + process.seedGainEle)
