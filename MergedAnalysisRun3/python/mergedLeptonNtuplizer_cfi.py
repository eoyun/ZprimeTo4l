import FWCore.ParameterSet.Config as cms

mergedLeptonNtuplizer = cms.EDAnalyzer(
    "MergedLeptonNtuplizer",
    isMC=cms.bool(True),
    srcMuon=cms.InputTag("slimmedMuons"),
    srcElectron=cms.InputTag("slimmedElectrons"),
    srcPV=cms.InputTag("offlineSlimmedPrimaryVertices"),
    beamSpot=cms.InputTag("offlineBeamSpot"),
    rho=cms.InputTag("fixedGridRhoFastjetAll"),
    srcMET=cms.InputTag("slimmedMETs"),
    srcPuppiMET=cms.InputTag("slimmedMETsPuppi"),
    triggerResults=cms.InputTag("TriggerResults", "", "HLT"),
    # Run-3 single high-pT muon OR; numeric HLT versions are matched automatically.
    # Records the decision without removing events. Names have no _v suffix.
    singleHighPtMuonPaths=cms.vstring(
        "HLT_Mu50", "HLT_CascadeMu100", "HLT_HighPtTkMu100",
    ),
    eventFilters=cms.InputTag("TriggerResults", "", "PAT"),
    triggerObjects=cms.InputTag("slimmedPatTrigger"),
    generator=cms.InputTag("generator"),
    pileup=cms.InputTag("slimmedAddPileupInfo"),
    genParticles=cms.InputTag("prunedGenParticles"),
    # Electron ID inputs from mergedLeptonProducers_cff (second instances, keyed on the
    # post-reco slimmedElectrons). All are required: missing products stop the job.
    addGsfTrk=cms.InputTag("modifiedHEEPIDVarValueMaps2nd", "eleAddGsfTrk"),
    seedGain=cms.InputTag("seedGainEle"),
    modHeepModule=cms.string("modifiedHEEPIDVarValueMaps2nd"),
    modEcalIso=cms.InputTag("ModifiedEcalRecHitIsolationScone2nd", "EcalRecHitIso"),
    modEcalIsoRun3=cms.InputTag("ModifiedEcalRecHitIsolationSconeRun32nd", "EcalRecHitIso"),
    # Run-2 Analysis acceptance. Resolved uses TuneP pt; merged uses reco pt.
    muPtMin=cms.double(20.),
    muEtaMax=cms.double(2.4),
    eleEtaMax=cms.double(2.5),
    eleGapLo=cms.double(1.4442),
    eleGapHi=cms.double(1.566),
    # No channel/multiplicity skim by default; also keeps electron-only events.
    minLeptons=cms.uint32(0),
)
