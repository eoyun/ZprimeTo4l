"""Check the ROOT schema produced by cmsRun ... maxEvents=0 (not event validation)."""
import sys
import ROOT

f = ROOT.TFile.Open(sys.argv[1])
assert f and not f.IsZombie(), "Cannot open output"
d = f.GetDirectory("mergedLeptonNtuplizer")
assert d, "Missing module directory"
tree = d.Get("Events")
assert tree and tree.GetEntries() == 0
branches = {b.GetName(): b.GetClassName() for b in tree.GetListOfBranches()}
for name in ("muon_pt", "muon_modifiedtrackiso", "muon_modifiedIsoRun2", "muon_modifiedIsoMerged",
             "muon_relIsoMerged", "muon_emS25", "muon_segCompatibility", "electron_pt",
             "electron_modEcalHcalIso", "electron_modEcalHcalIsoRun3", "electron_modTrkIso",
             "electron_normDParaIn"):
    assert branches.get(name) == "vector<float>", (name, branches.get(name))
for name in ("muon_index", "muon_passMergedBaseline", "muon_passResolved", "muon_passMergedIso",
             "muon_passMergedAcceptance", "muon_isoNeighborMerged", "electron_passRun2Pt",
             "electron_passHeepV70", "electron_passModHeep", "electron_passModifiedHEEPRun3ID",
             "electron_bitmapModifiedHEEPRun3ID", "electron_addGsfIdx", "electron_seedGain",
             "muon_isHighPt", "muon_isTrackerHighPt", "muon_tuneP_nValidMuonHits",
             "muon_expectedMatchedStations", "muon_stationMask", "muon_nMatchedRPCLayers"):
    assert branches.get(name) == "vector<int>", (name, branches.get(name))
for name in ("met_pt", "met_phi", "puppiMet_pt", "hlt_names", "filter_status",
             "trigObj_pathOffsets", "trigObj_labels", "gen_pt"):
    assert name in branches, name
assert tree.GetLeaf("event").GetTypeName() == "ULong64_t"
assert tree.GetLeaf("genWeight").GetTypeName() == "Double_t"
assert tree.GetLeaf("hlt_passSingleHighPtMuon").GetTypeName() == "Bool_t"
assert branches.get("hlt_singleHighPtMuon_status") == "vector<int>"
for prefix in ("met_", "puppiMet_"):
    for level in ("", "raw_", "type1_", "type01_", "xy_", "type1XY_", "type01XY_",
                  "type1Smear_", "type01Smear_", "type1SmearXY_", "type01SmearXY_"):
        for name in ("pt", "phi", "px", "py", "sumEt"):
            assert tree.GetLeaf(prefix + level + name).GetTypeName() == "Float_t"
        assert tree.GetLeaf(prefix + level + "valid").GetTypeName() == "Bool_t"
assert not any("bdt" in name.lower() or "m4l" in name for name in branches)
assert "electron_modifiedHeepRun3Valid" not in branches
norm = d.Get("norm")
assert [norm.GetBinContent(i) for i in (1, 2, 3)] == [0., 0., 0.]
meta = d.Get("meta")
assert meta.GetBinContent(1) == 4
assert [meta.GetBinContent(i) for i in (3, 4, 5)] == [0., 0., 0.]
assert d.Get("configuration")
print("Empty ntuple schema check passed:", len(branches), "branches")
f.Close()
