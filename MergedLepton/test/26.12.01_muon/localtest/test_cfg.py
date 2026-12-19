# Local test of the CRAB cfg (../runMergedMuon_run3_cfg.py) on any input file.
# usage: cmsRun test_cfg.py inputFiles=file:/pnfs/...root maxEvents=500 outName=out.root
import os, sys
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing('analysis')
options.inputFiles = 'file:/pnfs/knu.ac.kr/data/cms/store/user/yeo/HToAATo4L_H750A1_TuneCP5_13p6TeV-pythia8_v1/Run3Summer24_MiniAODv6/260928_033024/0000/MiniAODv6_63.root'
options.maxEvents = 500
# own option: VarParsing's outputFile appends _numEventN to the name
options.register('outName', 'hists_Muon_test.root', VarParsing.multiplicity.singleton, VarParsing.varType.string, 'TFileService output')
options.parseArguments()

# the CRAB cfg has no argument parsing; hide our args from it while importing
_argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from runMergedMuon_run3_cfg import *
sys.argv = _argv

process.source.fileNames = cms.untracked.vstring(options.inputFiles)
process.maxEvents.input = options.maxEvents
process.TFileService.fileName = options.outName
process.MessageLogger.cerr.FwkReport.reportEvery = 100
