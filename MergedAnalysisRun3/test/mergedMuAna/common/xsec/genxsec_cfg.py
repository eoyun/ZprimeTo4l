"""Generator cross section of a MINIAODSIM dataset with GenXSecAnalyzer (standard CMS recipe).

cmsRun genxsec_cfg.py dataset=/ZZto4L_.../MINIAODSIM maxFiles=5
Prints 'After filter: final cross section = X +- Y pb' at the end of the job.
"""
import subprocess
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

opt = VarParsing("analysis")
opt.register("dataset", "", VarParsing.multiplicity.singleton, VarParsing.varType.string, "DAS dataset")
opt.register("maxFiles", 5, VarParsing.multiplicity.singleton, VarParsing.varType.int, "files to read")
opt.parseArguments()

files = subprocess.check_output(["dasgoclient", "-query", f"file dataset={opt.dataset}"], text=True).split()
process = cms.Process("GenXSec")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.FwkReport.reportEvery = 100000
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(
    ["root://cms-xrd-global.cern.ch/" + f for f in files[:opt.maxFiles]]))
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opt.maxEvents))
process.xsec = cms.EDAnalyzer("GenXSecAnalyzer")
process.p = cms.Path(process.xsec)
