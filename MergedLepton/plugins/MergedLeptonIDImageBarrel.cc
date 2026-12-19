#include <memory>
#include <iostream>


#include "ZprimeTo4l/ModifiedHEEP/interface/ModifiedDEtaInSeed.h"


#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "CommonTools/UtilAlgos/interface/TFileService.h"
#include "FWCore/Framework/interface/ConsumesCollector.h"

#include "DataFormats/PatCandidates/interface/Electron.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/Math/interface/deltaPhi.h"
#include "DataFormats/MuonReco/interface/MuonSelectors.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "DataFormats/EcalDetId/interface/ESDetId.h"
#include "DataFormats/EcalDetId/interface/EBDetId.h"

#include "Geometry/CaloGeometry/interface/CaloGeometry.h"
#include "Geometry/CaloGeometry/interface/CaloCellGeometry.h"
#include "Geometry/Records/interface/CaloGeometryRecord.h"

#include "FWCore/Common/interface/TriggerNames.h"
#include "DataFormats/Common/interface/TriggerResults.h"
#include "DataFormats/PatCandidates/interface/TriggerObjectStandAlone.h"
#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/HepMCCandidate/interface/GenParticleFwd.h"

#include "SimDataFormats/GeneratorProducts/interface/GenEventInfoProduct.h"
#include "SimDataFormats/PileupSummaryInfo/interface/PileupSummaryInfo.h"

#include "TrackingTools/GsfTools/interface/MultiTrajectoryStateMode.h"
#include "TrackingTools/GsfTools/interface/MultiTrajectoryStateTransform.h"
#include "TrackingTools/GsfTools/interface/GsfPropagatorAdapter.h"
#include "TrackingTools/IPTools/interface/IPTools.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrack.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"

#include "RecoVertex/KinematicFitPrimitives/interface/KinematicState.h"
#include "RecoVertex/KinematicFitPrimitives/interface/KinematicParticleFactoryFromTransientTrack.h"
#include "RecoVertex/KinematicFit/interface/KinematicParticleVertexFitter.h"
#include "RecoVertex/KinematicFit/interface/KinematicParticleFitter.h"

#include "Geometry/TrackerGeometryBuilder/interface/TrackerGeometry.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
#include "TrackingTools/GeomPropagators/interface/StateOnTrackerBound.h"
#include "TrackingTools/GeomPropagators/interface/AnalyticalPropagator.h"
#include "TrackingTools/TrajectoryState/interface/TrajectoryStateOnSurface.h"
#include "TrackingTools/PatternTools/interface/TransverseImpactPointExtrapolator.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "RecoEgamma/EgammaElectronAlgos/interface/ElectronUtilities.h"
#include "RecoTracker/Record/interface/TrackerRecoGeometryRecord.h"
#include "RecoTracker/TkDetLayers/interface/GeometricSearchTracker.h"
#include "DataFormats/EgammaCandidates/interface/GsfElectron.h"
#include "DataFormats/EgammaReco/interface/PreshowerCluster.h"
#include "DataFormats/EgammaReco/interface/SuperCluster.h"

#include "TH1D.h"
#include "TH2F.h"
#include "TTree.h"
#include "TString.h"
#include "TMath.h"

// produce TTree for merged electron training with H->AA->4e events

class MergedLeptonIDImageBarrel : public edm::one::EDAnalyzer<edm::one::SharedResources> {
public:
  explicit MergedLeptonIDImageBarrel(const edm::ParameterSet&);
  virtual ~MergedLeptonIDImageBarrel() {}
  bool extrapolate(const reco::GsfElectron& aEle, const reco::TrackBase& addTrk,
                   const math::XYZPoint& beamSpotPos, const edm::EventSetup& iSetup,
                   EleRelPointPair& scAtVtx, EleRelPointPair& seedAtCalo);

private:
  virtual void beginJob() override;
  virtual void analyze(const edm::Event&, const edm::EventSetup&) override;
  virtual void endJob() override;


  const edm::EDGetTokenT<edm::View<pat::Electron>> srcEle_;
  const edm::EDGetTokenT<edm::View<reco::Vertex>> pvToken_;
  const edm::EDGetTokenT<edm::View<PileupSummaryInfo>> pileupToken_;
  const edm::EDGetTokenT<edm::ValueMap<reco::GsfTrackRef>> addGsfTrkToken_;
  const edm::EDGetTokenT<edm::ValueMap<pat::PackedCandidateRef>> addPackedCandToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> trkIsoMapToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> dPerpInToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> dEtaInSeed2ndToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> dPhiInSC2ndToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> alphaTrackToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> alphaCaloToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> normDParaInToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> union5x5covIeIeToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> union5x5covIeIpToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> union5x5dEtaInToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> union5x5dPhiInToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> union5x5EnergyToken_;
  const edm::EDGetTokenT<edm::View<pat::PackedCandidate>> packedPFcandToken_;
  //const edm::EDGetTokenT<EcalRecHitCollection> ESrecHitToken_;
  const edm::EDGetTokenT<EcalRecHitCollection> EBrecHitToken_;
  const edm::EDGetTokenT<edm::View<reco::GsfElectron>> emObjectToken_;
  const edm::EDGetTokenT<edm::View<reco::GenParticle>> genptcToken_;

  const edm::EDGetTokenT<GenEventInfoProduct> generatorToken_;
  const edm::EDGetTokenT<double> prefweight_token;

  const edm::EDGetTokenT<edm::TriggerResults> triggerToken_;
  const edm::EDGetTokenT<edm::View<pat::TriggerObjectStandAlone>> triggerobjectsToken_;

  const edm::EDGetTokenT<reco::BeamSpot> beamspotToken_;

  edm::ConsumesCollector collector_ = consumesCollector();
  
  const std::vector<std::string> trigList_;

  const edm::FileInPath purwgtPath_;

  const bool isMC_;

  const double ptThresTag_;
  const double IPthresTag_;
  const double dzThres_;
  const double probThres_;
  const double ptThresK_;
  const double d0Thres_;
  const double cosAlpha2dThres_;
  const edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> magneticToken_;
  const edm::ESGetToken<GeometricSearchTracker, TrackerRecoGeometryRecord> geotrkToken_;
  const edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> ttbToken_;
  edm::ESGetToken<CaloGeometry, CaloGeometryRecord> geometryToken_;
  edm::ESGetToken<CaloTopology, CaloTopologyRecord> topologyToken_;

  // PDG mass & error
  const double elmass_ = 0.0005109989461;
  const double elmassErr_ = 0.0000000000031;
  const double pionMass_ = 0.13957039;
  const double pionMassErr_ = 0.00000018;
  const double kaonMass_ = 0.493677;
  const double kaonMassErr_ = 0.000016;
  const double jpsiMass_ = 3.0969;

  std::unique_ptr<TFile> purwgtFile_;
  TH1D* purwgt_;

  std::map<std::string,TH1*> histo1d_;
  std::map<std::string,TH2*> histo2d_;

  //TTree* EStree_ = nullptr;
  //std::vector<float> ESenergy;
  //std::vector<float> EStime;
  //std::vector<int> ESsix;
  //std::vector<int> ESsiy;
  //std::vector<int> ESzside;
  //std::vector<int> ESstrip;
  //std::vector<int> ESplane;
  //std::vector<float> ESx;
  //std::vector<float> ESy;
  //std::vector<float> ESz;

  TTree* EBtree_ = nullptr;
  std::vector<float> EBenergy;
  std::vector<float> EBtime;
  std::vector<int> EBzside;
  std::vector<int> EBix;
  std::vector<int> EBiy;
  std::vector<float> EBx;
  std::vector<float> EBy;
  std::vector<float> EBz;

  TTree* ImageTree_ = nullptr;
  std::vector<std::vector<float>> EBImage_branch; 
  //std::vector<std::vector<float>> ES1Image_branch; 
  //std::vector<std::vector<float>> ES2Image_branch; 
  int label_num_ele;
  int label_num_ele_hard;
  float pT_gsfele;
  float eta_gsfele;
  float phi_gsfele;
  int isAddTrk;
  int isEleCleaningID;
  std::vector<float> dEta;// original trk, add trk
  std::vector<float> dPhi;
  std::vector<float> etaEleTrk;// original trk, add trk
  std::vector<float> phiEleTrk;
  std::vector<int> EleXY;
  float genDR;

  int imageSize_;
  //int ESimageSize_;

  PositionCalc posCalcLog_;

public:
  struct dielectron {
    dielectron(const KinematicState& refitEle1,
               const KinematicState& refitEle2,
               const pat::ElectronRef& aEle,
               const reco::TrackBase& bEle,
               const pat::MuonRef& trigMu)
    : refitFirstEle(refitEle1),
      refitSecondEle(refitEle2),
      firstEle(aEle),
      secondEle(bEle),
      trigMuon(trigMu) {}

    KinematicState refitFirstEle;
    KinematicState refitSecondEle;
    pat::ElectronRef firstEle;
    reco::TrackBase secondEle;
    pat::MuonRef trigMuon;
  };

  struct dielectronFit {
    dielectronFit(const KinematicState& dielState,
                  const dielectron& diel,
                  const double achi2,
                  const double andof)
    : dielectronState(dielState),
      dielec(diel),
      chi2(achi2),
      ndof(andof) {}

    KinematicState dielectronState;
    dielectron dielec;
    double chi2;
    double ndof;

    bool operator < (const dielectronFit& other) const {
      return TMath::Prob(chi2,static_cast<int>(std::rint(ndof))) > TMath::Prob(other.chi2,static_cast<int>(std::rint(other.ndof)));
    };
  };

  struct decaychain {
    decaychain(const dielectron& diel,
               const KinematicState& refitCand,
               const pat::PackedCandidateRef& cand1,
               const KinematicState& bmeson,
               const float bmesonChi2,
               const float bmesonNdof,
               const float d0,
               const float cos)
    : dielec(diel),
      refitThirdTrk(refitCand),
      thirdTrk(cand1),
      Bmeson(bmeson),
      BmesonChi2(bmesonChi2),
      BmesonNdof(bmesonNdof),
      d0thirdTrk(d0),
      cosAlpha2d(cos) {}

    dielectron dielec;
    KinematicState refitThirdTrk;
    pat::PackedCandidateRef thirdTrk;
    KinematicState Bmeson;
    float BmesonChi2;
    float BmesonNdof;
    float d0thirdTrk;
    float cosAlpha2d;

    bool operator < (const decaychain& other) const {
      return TMath::Prob(BmesonChi2,static_cast<int>(std::rint(BmesonNdof))) > TMath::Prob(other.BmesonChi2,static_cast<int>(std::rint(other.BmesonNdof)));
    };
  };
};

MergedLeptonIDImageBarrel::MergedLeptonIDImageBarrel(const edm::ParameterSet& iConfig) :
srcEle_(consumes<edm::View<pat::Electron>>(iConfig.getParameter<edm::InputTag>("srcEle"))),
pvToken_(consumes<edm::View<reco::Vertex>>(iConfig.getParameter<edm::InputTag>("srcPv"))),
pileupToken_(consumes<edm::View<PileupSummaryInfo>>(iConfig.getParameter<edm::InputTag>("pileupSummary"))),
addGsfTrkToken_(consumes<edm::ValueMap<reco::GsfTrackRef>>(iConfig.getParameter<edm::InputTag>("addGsfTrkMap"))),
addPackedCandToken_(consumes<edm::ValueMap<pat::PackedCandidateRef>>(iConfig.getParameter<edm::InputTag>("addPackedCandMap"))),
trkIsoMapToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("trkIsoMap"))),
dPerpInToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("dPerpIn"))),
dEtaInSeed2ndToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("dEtaInSeed2nd"))),
dPhiInSC2ndToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("dPhiInSC2nd"))),
alphaTrackToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("alphaTrack"))),
alphaCaloToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("alphaCalo"))),
normDParaInToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("normalizedDParaIn"))),
union5x5covIeIeToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("union5x5covIeIe"))),
union5x5covIeIpToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("union5x5covIeIp"))),
union5x5dEtaInToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("union5x5dEtaIn"))),
union5x5dPhiInToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("union5x5dPhiIn"))),
union5x5EnergyToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("union5x5Energy"))),
packedPFcandToken_(consumes<edm::View<pat::PackedCandidate>>(iConfig.getParameter<edm::InputTag>("packedPFcand"))),
EBrecHitToken_(consumes<EcalRecHitCollection>(iConfig.getParameter<edm::InputTag>("EBrecHits"))),
emObjectToken_(consumes<edm::View<reco::GsfElectron>>(iConfig.getParameter<edm::InputTag>("emObjectProducer"))),
genptcToken_(consumes<edm::View<reco::GenParticle>>(iConfig.getParameter<edm::InputTag>("genptc"))),
generatorToken_(consumes<GenEventInfoProduct>(iConfig.getParameter<edm::InputTag>("generator"))),
prefweight_token(consumes<double>(edm::InputTag("prefiringweight:nonPrefiringProb"))),
triggerToken_(consumes<edm::TriggerResults>(iConfig.getParameter<edm::InputTag>("triggerResults"))),
triggerobjectsToken_(consumes<edm::View<pat::TriggerObjectStandAlone>>(iConfig.getParameter<edm::InputTag>("triggerObjects"))),
beamspotToken_(consumes<reco::BeamSpot>(iConfig.getParameter<edm::InputTag>("beamSpot"))),
trigList_(iConfig.getParameter<std::vector<std::string>>("trigList")),
purwgtPath_(iConfig.getParameter<edm::FileInPath>("PUrwgt")),
isMC_(iConfig.getParameter<bool>("isMC")),
ptThresTag_(iConfig.getParameter<double>("ptThresTag")),
IPthresTag_(iConfig.getParameter<double>("IPthresTag")),
dzThres_(iConfig.getParameter<double>("dzThres")),
probThres_(iConfig.getParameter<double>("probThres")),
ptThresK_(iConfig.getParameter<double>("ptThresK")),
d0Thres_(iConfig.getParameter<double>("d0Thres")),
cosAlpha2dThres_(iConfig.getParameter<double>("cosAlpha2dThres")),
magneticToken_(esConsumes()),
geotrkToken_(esConsumes()),
ttbToken_(esConsumes(edm::ESInputTag("","TransientTrackBuilder"))),
geometryToken_(esConsumes()),
topologyToken_(esConsumes()),
imageSize_(iConfig.getParameter<int>("imageSize"))
{
  std::cout<<"hello"<<std::endl;
  std::cout<<"hello2"<<std::endl;
  
  usesResource("TFileService");
}

bool MergedLeptonIDImageBarrel::extrapolate(const reco::GsfElectron& aEle, const reco::TrackBase& addTrk,
                                     const math::XYZPoint& beamSpotPos, const edm::EventSetup& iSetup,
                                     EleRelPointPair& scAtVtx, EleRelPointPair& seedAtCalo) {
  // track-cluster matching (see RecoEgamma/EgammaElectronAlgos/src/GsfElectronAlgo.cc)
  //edm::ESHandle<MagneticField> magFieldHandle;
  //iSetup.get<IdealMagneticFieldRecord>().get(magFieldHandle);
  const MagneticField* magFieldHandle = &iSetup.getData(magneticToken_);
  // at innermost/outermost point
  // edm::ESHandle<TrackerGeometry> trackerHandle;
  // iSetup.get<TrackerDigiGeometryRecord>().get(trackerHandle);
  // auto mtsTransform = std::make_unique<MultiTrajectoryStateTransform>(trackerHandle.product(),magFieldHandle.product());
  // TrajectoryStateOnSurface innTSOS = mtsTransform->innerStateOnSurface(*addGsfTrk);
  // TrajectoryStateOnSurface outTSOS = mtsTransform->outerStateOnSurface(*addGsfTrk);

  // unfortunately above requires trackExtra - which is only available in RECO
  // instead we start from track vtx then propagate free state to inner/outer surface
  // no recHit hence make a reasonable approximation that
  // inner surface is pixel barrel & outer surface is tracker envelope

  //edm::ESHandle<GeometricSearchTracker> trackerSearchHandle;
  //iSetup.get<TrackerRecoGeometryRecord>().get(trackerSearchHandle);
  const GeometricSearchTracker* trackerSearchHandle = &iSetup.getData(geotrkToken_);

  const auto& pixelBarrelLayers = trackerSearchHandle->pixelBarrelLayers();
  BarrelDetLayer* innermostLayer = nullptr;
  float innermostRadius = std::numeric_limits<float>::max();

  for (const auto* alayer : pixelBarrelLayers) {
    float aradius = alayer->surface().rSpan().first;
    if ( aradius < innermostRadius ) {
      innermostRadius = aradius;
      innermostLayer = const_cast<BarrelDetLayer*>(alayer);
    }
  }

  // GlobalTag matters here (tracker alignment)
  FreeTrajectoryState freestate(GlobalTrajectoryParameters(GlobalPoint(addTrk.referencePoint().x(),
                                                                       addTrk.referencePoint().y(),
                                                                       addTrk.referencePoint().z()),
                                                           GlobalVector(addTrk.momentum().x(),
                                                                        addTrk.momentum().y(),
                                                                        addTrk.momentum().z()),
                                                           addTrk.charge(),
                                                           magFieldHandle),
                                CurvilinearTrajectoryError(addTrk.covariance()));
  auto gsfPropagator = std::make_unique<GsfPropagatorAdapter>(AnalyticalPropagator(magFieldHandle));
  auto extrapolator = std::make_unique<TransverseImpactPointExtrapolator>(*gsfPropagator);
  TrajectoryStateOnSurface innTSOS = gsfPropagator->propagate(freestate,innermostLayer->surface());
  StateOnTrackerBound stateOnBound(gsfPropagator.get());
  TrajectoryStateOnSurface outTSOS = stateOnBound(freestate);

  if ( innTSOS.isValid() && outTSOS.isValid() ) {
    // at seed
    TrajectoryStateOnSurface seedTSOS = extrapolator->extrapolate(*(outTSOS.freeState()), // with TSOS assert fails (not a real measurement)
                                                                  GlobalPoint(aEle.superCluster()->seed()->position().x(),
                                                                              aEle.superCluster()->seed()->position().y(),
                                                                              aEle.superCluster()->seed()->position().z()));
    //std::cout<<aEle.superCluster()->seed()->position().x()<<" | "<<aEle.superCluster()->seed()->position().y()<<" | "<<aEle.superCluster()->seed()->position().z()<<" | "<<std::endl;
    if (!seedTSOS.isValid()){
      seedTSOS = outTSOS;
    }
    TrajectoryStateOnSurface sclTSOS = extrapolator->extrapolate(*(innTSOS.freeState()), // with TSOS assert fails (not a real measurement)
                                                                 GlobalPoint(aEle.superCluster()->x(),
                                                                             aEle.superCluster()->y(),
                                                                             aEle.superCluster()->z()));
    if (!sclTSOS.isValid())
      sclTSOS = outTSOS;

    GlobalPoint seedPos, sclPos;
    multiTrajectoryStateMode::positionFromModeCartesian(seedTSOS,seedPos);
    multiTrajectoryStateMode::positionFromModeCartesian(sclTSOS,sclPos);

    scAtVtx = EleRelPointPair(aEle.superCluster()->position(),sclPos,beamSpotPos);
    seedAtCalo = EleRelPointPair(aEle.superCluster()->seed()->position(),seedPos,beamSpotPos);

    return true;
  }

  return false;
}

void MergedLeptonIDImageBarrel::beginJob() {
  TH1::SetDefaultSumw2();
  edm::Service<TFileService> fs;

  purwgtFile_ = std::make_unique<TFile>(purwgtPath_.fullPath().c_str(),"READ");
  purwgt_ = static_cast<TH1D*>(purwgtFile_->Get("PUrwgt"));

  histo1d_["totWeightedSum"] = fs->make<TH1D>("totWeightedSum","totWeightedSum",1,0.,1.);
  histo1d_["cutflow"] = fs->make<TH1D>("cutflow","cutflow",30,0.,30.);
  histo1d_["mva_HasTrkEB"] = fs->make<TH1D>("mva_HasTrkEB","MVA score",200,-1.,1.);
  histo1d_["nPV"] = fs->make<TH1D>("nPV","nPV",99,0.,99.);
  histo1d_["PUsummary"] = fs->make<TH1D>("PUsummary","PUsummary",99,0.,99.);

  //EStree_ = fs->make<TTree>("ESTree","ESTree");
  //EStree_->Branch("ESenergy",&ESenergy,32000,0);
  //EStree_->Branch("EStime",&EStime,32000,0);
  //EStree_->Branch("ESsix",&ESsix,32000,0);
  //EStree_->Branch("ESsiy",&ESsiy,32000,0);
  //EStree_->Branch("ESzside",&ESzside,32000,0);
  //EStree_->Branch("ESstrip",&ESstrip,32000,0);
  //EStree_->Branch("ESplane",&ESplane,32000,0);
  //EStree_->Branch("ESx",&ESx,32000,0);
  //EStree_->Branch("ESy",&ESy,32000,0);
  //EStree_->Branch("ESz",&ESz,32000,0);

  EBtree_ = fs->make<TTree>("EBTree","EBTree");
  EBtree_->Branch("EBenergy",&EBenergy,32000,0);
  EBtree_->Branch("EBtime",&EBtime,32000,0);
  EBtree_->Branch("EBix",&EBix,32000,0);
  EBtree_->Branch("EBiy",&EBiy,32000,0);
  EBtree_->Branch("EBzside",&EBzside,32000,0);
  EBtree_->Branch("EBx",&EBx,32000,0);
  EBtree_->Branch("EBy",&EBy,32000,0);
  EBtree_->Branch("EBz",&EBz,32000,0);

  ImageTree_ = fs->make<TTree>("ImageTree","ImageTree");
  ImageTree_->Branch("EBImage",&EBImage_branch,32000,0);
  //ImageTree_->Branch("ES1Image",&ES1Image_branch,32000,0);
  //ImageTree_->Branch("ES2Image",&ES2Image_branch,32000,0);
  ImageTree_->Branch("NumEle",&label_num_ele,"NumEle/I");
  ImageTree_->Branch("NumEleHard",&label_num_ele_hard,"NumEleHard/I");
  ImageTree_->Branch("pT",&pT_gsfele,"pT/F");
  ImageTree_->Branch("eta",&eta_gsfele,"eta/F");
  ImageTree_->Branch("phi",&phi_gsfele,"phi/F");
  ImageTree_->Branch("IsAddTrk",&isAddTrk,"IsAddTrk/I");
  ImageTree_->Branch("IsEleCleaningID",&isEleCleaningID,"IsEleCleaningID/I");
  ImageTree_->Branch("dPhi",&dPhi,32000,0);
  ImageTree_->Branch("dEta",&dEta,32000,0);
  ImageTree_->Branch("phiEleTrk",&phiEleTrk,32000,0);
  ImageTree_->Branch("etaEleTrk",&etaEleTrk,32000,0);
  ImageTree_->Branch("genDR",&genDR,"genDR/F");
  ImageTree_->Branch("EleXY",&EleXY,32000,0);
}

void MergedLeptonIDImageBarrel::endJob() {
  purwgtFile_->Close();
}


void MergedLeptonIDImageBarrel::analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) {
  edm::Handle<edm::View<reco::Vertex>> pvHandle;
  iEvent.getByToken(pvToken_, pvHandle);
  double aWeight = 1.;

  if (isMC_) {
    edm::Handle<double> theprefweight;
    iEvent.getByToken(prefweight_token, theprefweight);
    double prefiringweight = *theprefweight;

    edm::Handle<GenEventInfoProduct> genInfo;
    iEvent.getByToken(generatorToken_, genInfo);
    double mcweight = genInfo->weight();

    aWeight = prefiringweight*mcweight/std::abs(mcweight);

    edm::Handle<edm::View<PileupSummaryInfo>> pusummary;
    iEvent.getByToken(pileupToken_, pusummary);

    for (unsigned int idx = 0; idx < pusummary->size(); ++idx) {
      const auto& apu = pusummary->refAt(idx);

      int bx = apu->getBunchCrossing();

      if (bx==0) { // in-time PU only
        auto npu = apu->getTrueNumInteractions();
        aWeight *= purwgt_->GetBinContent( purwgt_->FindBin(apu->getTrueNumInteractions()) );
        histo1d_["PUsummary"]->Fill( static_cast<float>(npu)+0.5, aWeight );

        break;
      }
    }
  }
  
  const CaloGeometry* caloGeom = &iSetup.getData(geometryToken_);
  edm::Handle< edm::View<reco::GsfElectron> > emObjectHandle;
  iEvent.getByToken(emObjectToken_,emObjectHandle);

  //edm::Handle<EcalRecHitCollection> ESrecHitHandle;
  //iEvent.getByToken(ESrecHitToken_, ESrecHitHandle);
  
  edm::Handle<EcalRecHitCollection> EBrecHitHandle;
  iEvent.getByToken(EBrecHitToken_, EBrecHitHandle);
  
  edm::Handle<edm::View<reco::GenParticle>> genptcHandle;
  iEvent.getByToken(genptcToken_, genptcHandle);

  edm::Handle<edm::ValueMap<reco::GsfTrackRef>> addGsfTrkMap;
  iEvent.getByToken(addGsfTrkToken_, addGsfTrkMap);

  edm::Handle<edm::ValueMap<pat::PackedCandidateRef>> addPackedCandHandle;
  iEvent.getByToken(addPackedCandToken_, addPackedCandHandle);

  edm::Handle<reco::BeamSpot> beamSpotHandle;
  iEvent.getByToken(beamspotToken_, beamSpotHandle);

  std::vector<reco::GenParticleRef> promptEles;
  std::vector<reco::GenParticleRef> Eles;
  std::cout<<"##################### evt statt ###################"<<std::endl;
  for (unsigned int idx =0; idx<genptcHandle->size();++idx){
	  const auto& genPtc = genptcHandle->refAt(idx);
	  std::cout <<"flag : "<< genPtc->statusFlags().flags_<<" | status : "<<genPtc->status()<<" | pdg : " <<genPtc->pdgId()<<" | hard "<<genPtc->isHardProcess() <<" | fromhard : " <<genPtc->fromHardProcessFinalState()<<" | pt : "<< genPtc->pt()<<" | eta : "<<genPtc->eta()<<" | phi : "<<genPtc->phi() <<std::endl;    
	  //if ( ( std::abs(genPtc->pdgId())==11 ) && genPtc->fromHardProcessFinalState() ) promptEles.push_back(genPtc.castTo<reco::GenParticleRef>());
	  if ( ( std::abs(genPtc->pdgId())==11 )) promptEles.push_back(genPtc.castTo<reco::GenParticleRef>());
	  if ( ( std::abs(genPtc->pdgId())==11 ) && genPtc->isPromptFinalState() ) Eles.push_back(genPtc.castTo<reco::GenParticleRef>());
  }

  // ESenergy.clear();
  // EStime.clear();
  // ESsix.clear();
  // ESsiy.clear();
  // ESstrip.clear();
  // ESplane.clear();
  // ESzside.clear();
  // ESx.clear();
  // ESy.clear();
  // ESz.clear();
  // for (auto& silicon : *ESrecHitHandle){
  //   ESenergy.push_back(silicon.energy());
  //   EStime.push_back(silicon.time());
  //   auto idES = ESDetId(silicon.detid());
  //   const auto& siliconGeo = caloGeom->getGeometry(silicon.detid());

  //   ESsix.push_back(idES.six());
  //   ESsiy.push_back(idES.siy());
  //   ESstrip.push_back(idES.strip());
  //   ESzside.push_back(idES.zside());
  //   ESplane.push_back(idES.plane());
  //   ESx.push_back((float)siliconGeo->getPosition().x());
  //   ESy.push_back((float)siliconGeo->getPosition().y());
  //   ESz.push_back((float)siliconGeo->getPosition().z());
  // }
  // EStree_->Fill();

  EBenergy.clear();
  EBtime.clear();
  EBix.clear();
  EBiy.clear();
  EBzside.clear();
  EBx.clear();
  EBy.clear();
  EBz.clear();

  for (auto& crystal : *EBrecHitHandle){
    EBenergy.push_back(crystal.energy());
    EBtime.push_back(crystal.time());
    auto idEB = EBDetId(crystal.detid());
    const auto& crystalGeo = caloGeom->getGeometry(crystal.detid());
    EBix.push_back(idEB.ieta());
    EBiy.push_back(idEB.iphi());
    EBzside.push_back(idEB.zside());
    EBx.push_back((float)crystalGeo->getPosition().x());
    EBy.push_back((float)crystalGeo->getPosition().y());
    EBz.push_back((float)crystalGeo->getPosition().z());
    
  }
  EBtree_->Fill();
  int idx =0;
  for (const auto& electron : *emObjectHandle){
    const auto& aEle = emObjectHandle->refAt(idx);
    idx ++;

    if (abs(electron.eta())>1.479 ){
      continue;
    }
    dPhi.clear();
    dEta.clear();
    phiEleTrk.clear();
    etaEleTrk.clear();
    const auto& seedPosition = electron.superCluster()->seed()->position();
    //std::cout<<aEle<<std::endl;
    const auto& orgGsfTrk = electron.gsfTrack();
    const auto& addGsfTrk = (*addGsfTrkMap)[aEle];
    const auto& addPackedCand = (*addPackedCandHandle)[aEle];
    const reco::TrackBase* addTrk = addGsfTrk.get();
    //calculate first and 2nd ele position
    //
   // float eta_first = seedPosition.eta() - electron.deltaEtaSeedClusterTrackAtCalo();
   // float phi_first = reco::reducePhiRange( seedPosition.phi() - electron.deltaPhiSeedClusterTrackAtCalo());

    auto beamSpot = beamSpotHandle.product();

    double dEtaInSeed2nd = std::numeric_limits<float>::max();
    double dPhiInSeed2nd = std::numeric_limits<float>::max();

    auto scAtVtx = EleRelPointPair(math::XYZPoint(),math::XYZPoint(),beamSpot->position());
    auto seedAtCalo = EleRelPointPair(math::XYZPoint(),math::XYZPoint(),beamSpot->position());

    if ( extrapolate(electron,*addTrk,beamSpot->position(),iSetup,scAtVtx,seedAtCalo) ) {
      dPhiInSeed2nd = seedAtCalo.dPhi();
      dEtaInSeed2nd = seedAtCalo.dEta();
    }


    //float eta_2nd = -( dEtaInSeed2nd - electron.superCluster()->seed()->eta() );
    //float phi_2nd = reco::reducePhiRange( -( dPhiInSeed2nd - electron.superCluster()->phi() ) );  
    //if ( (addGsfTrk==orgGsfTrk || std::sqrt( dPhiInSeed2nd * dPhiInSeed2nd + dEtaInSeed2nd * dEtaInSeed2nd ) > 0.1 ) && addPackedCand.isNonnull() ){
    if ( (addGsfTrk==orgGsfTrk) && addPackedCand.isNonnull() ){
      addTrk = addPackedCand->bestTrack();
      //std::cout<< std::sqrt( dPhiInSeed2nd * dPhiInSeed2nd + dEtaInSeed2nd * dEtaInSeed2nd ) <<" : dR" <<std::endl; 
      dEtaInSeed2nd = std::numeric_limits<float>::max();
      dPhiInSeed2nd = std::numeric_limits<float>::max();
      //std::cout<<"### packedcand ###"<<std::endl;
    }
    if ( extrapolate(electron,*addTrk,beamSpot->position(),iSetup,scAtVtx,seedAtCalo) ) {
      dPhiInSeed2nd = seedAtCalo.dPhi();
      dEtaInSeed2nd = seedAtCalo.dEta();
    }
    isEleCleaningID = 0;
    for (size_t i = 0;i<emObjectHandle->size();i++){
        const auto& ele_sub = emObjectHandle->at(i);
        const auto& orgGsfTrk_sub = ele_sub.gsfTrack();
        if (addGsfTrk == orgGsfTrk_sub && orgGsfTrk_sub != orgGsfTrk) {
    		const reco::TrackBase* orgTrk = orgGsfTrk.get();
    		const reco::TrackBase* orgTrk_sub = orgGsfTrk_sub.get();
    		double phi_ele = orgTrk->phi();
    		double eta_ele = orgTrk->eta();
    		double phi_ele_sub = orgTrk_sub->phi();
    		double eta_ele_sub = orgTrk_sub->eta();
    			//std::cout<<"Electron Cleaning is needed!!"<<std::endl;
    			//std::cout<<phi_ele<<" | "<<phi_ele_sub<<" | "<<eta_ele<<" | "<<eta_ele_sub<<std::endl;
    		phiEleTrk.push_back(phi_ele);
    		phiEleTrk.push_back(phi_ele_sub);
    		etaEleTrk.push_back(eta_ele);
    		etaEleTrk.push_back(eta_ele_sub);
    		isEleCleaningID = 1;
        }
    } 

    //eta_2nd = -( dEtaInSeed2nd - electron.superCluster()->seed()->eta() );
    //phi_2nd = reco::reducePhiRange( -( dPhiInSeed2nd - electron.superCluster()->phi() ) );       
    if (orgGsfTrk.get()->pt() < 20 || addTrk->pt() < 10) continue;
    dPhi.push_back(electron.deltaPhiSeedClusterTrackAtCalo());
    dEta.push_back(electron.deltaEtaSeedClusterTrackAtCalo());
    //if(addTrk == orgGsfTrk.get() || std::sqrt( dPhiInSeed2nd * dPhiInSeed2nd + dEtaInSeed2nd * dEtaInSeed2nd ) > 0.1 ) isAddTrk = 0;
    if(addTrk == orgGsfTrk.get()) isAddTrk = 0;
    else {
      isAddTrk = 1;
      //dPhi.push_back(reco::reducePhiRange(seedPosition.phi()-addTrk.phi()));
      //dEta.push_back(seedPosition.eta()-addTrk.eta());

      dPhi.push_back(dPhiInSeed2nd);
      dEta.push_back(dEtaInSeed2nd);
      if (abs(dEtaInSeed2nd)>0.){
        // std::cout<<eta_2nd << " | "<<phi_2nd<<" | pt "<<addTrk->pt()<<" 2nd" <<std::endl;
        // std::cout<<seedPosition.eta()<<" | "<<seedPosition.phi()<<std::endl;
      }
      //std::cout<<eta_2nd << " | "<<phi_2nd<<" 2nd" <<std::endl;
    }

    //std::cout<<"hello"<<std::endl;
    //std::cout<<"pT : "<<electron.pt()<<std::endl;
    //std::cout<<"5x5 energy : "<<electron.e5x5()<<std::endl;
    //std::cout<<electron.superCluster()->seed()->eta()<<" | "<<seedPosition.eta()<<std::endl;
    //std::cout<<orgGsfTrk.get()->pt()<<" | add : "<<addTrk->pt()<<" | "<<isAddTrk<<std::endl;
    std::vector<float> genelexy;
    int halfSize = imageSize_ / 2;
    //int EShalfSize = ESimageSize_ / 2;
    std::vector<std::vector<float>> EBImage(imageSize_,std::vector<float>(imageSize_,0.0));
    //std::vector<std::vector<float>> ESImage_plane1(ESimageSize_*32,std::vector<float>(ESimageSize_,0.0));
    //std::vector<std::vector<float>> ESImage_plane2(ESimageSize_,std::vector<float>(ESimageSize_*32,0.0));
    const EBDetId* matchedCrystal = nullptr;
    //const ESDetId* matchedSilicon = nullptr;
    int matched_ix=electron.superCluster()->seedCrysIEtaOrIx();
    int matched_iy=electron.superCluster()->seedCrysIPhiOrIy();
    //float minDistance = std::numeric_limits<float>::max();
    int matched_gen_ele = 0;
    int matched_gen_prompt_ele = 0;
    pT_gsfele = electron.pt();
    eta_gsfele = electron.eta();
    phi_gsfele = electron.phi();
    std::vector<size_t> index_gen_ele;
    std::vector<float> geneleetaphi; 
    //for (const auto& ele : promptEles){
    for (size_t iEle = 0; iEle <promptEles.size(); ++iEle){
       const auto ele = *(promptEles.at(iEle));
       float dEta = ele.eta()-seedPosition.eta();
       float dPhi = ele.phi()-seedPosition.phi();
       float dR = std::sqrt(dEta * dEta + dPhi * dPhi);
       if (dR < 0.1){ 
          matched_gen_prompt_ele ++;
	  index_gen_ele.push_back(iEle);
	  geneleetaphi.push_back(ele.eta());
	  geneleetaphi.push_back(ele.phi());
	  //std::cout<< ele->eta()<<" | "<<ele->phi()<<" gen"<<std::endl;
       }
    }
    if (matched_gen_prompt_ele > 1) {
	    genDR = reco::deltaR(*(promptEles.at(index_gen_ele.at(0))),*(promptEles.at(index_gen_ele.at(1))));
    }
    else genDR = -1;
    //if (matched_gen_prompt_ele > 0) std::cout << genDR << " | "<< aEle <<" | "<< promptEles.at(index_gen_ele.at(0))->eta()<<" | "<<promptEles.at(index_gen_ele.at(0))->phi() << " | "<< matched_gen_prompt_ele << std::endl;
    //if (matched_gen_prompt_ele > 1) std::cout<<"hello : "<<promptEles.at(index_gen_ele.at(1))->eta()<<" | "<<promptEles.at(index_gen_ele.at(1))->phi()<<std::endl;
    for (const auto& ele : Eles){
       float dEta = ele->eta()-seedPosition.eta();
       float dPhi = ele->phi()-seedPosition.phi();
       float dR = std::sqrt(dEta * dEta + dPhi * dPhi);
       if (dR < 0.1) matched_gen_ele ++;
    }
    //for (const auto& hit : *EBrecHitHandle){
    //  const auto& detID = hit.id();
    //  EBDetId id_xtal(hit.detid());
    //  const auto& hitPosition = caloGeom->getGeometry(detID);
    //  if (hitPosition->getPosition().z() * seedPosition.z() < 0) continue;
    //  float deltaX = hitPosition->getPosition().x()-seedPosition.x();
    //  float deltaY = hitPosition->getPosition().y()-seedPosition.y();

    //  float distance = std::sqrt(deltaX * deltaX + deltaY * deltaY);
    //  if (distance < minDistance){
    //    minDistance = distance;
    //    matchedCrystal = &id_xtal;
    //    matched_ix = id_xtal.ix();
    //    matched_iy = id_xtal.iy();
    //  }
    //}
    //if (matchedCrystal){
    float first_mindeta_first_gen = std::numeric_limits<float>::max();
    float first_mindphi_first_gen = std::numeric_limits<float>::max();
    float first_mindeta_second_gen = std::numeric_limits<float>::max();
    float first_mindphi_second_gen = std::numeric_limits<float>::max();
    float second_mindeta_first_gen = std::numeric_limits<float>::max();
    float second_mindphi_first_gen = std::numeric_limits<float>::max();
    float second_mindeta_second_gen = std::numeric_limits<float>::max();
    float second_mindphi_second_gen = std::numeric_limits<float>::max();
    int first_mindeta_index_first_gen = -1;
    int second_mindeta_index_first_gen = -1;
    int first_mindeta_index_second_gen = -1;
    int second_mindeta_index_second_gen = -1;
    int first_mindphi_index_first_gen = -1;
    int second_mindphi_index_first_gen = -1;
    int first_mindphi_index_second_gen = -1;
    int second_mindphi_index_second_gen = -1;
    for (const auto& hit : *EBrecHitHandle){
      const auto& detID = hit.id();
      auto id_xtal =EBDetId(hit.detid());
      const auto& hitPosition = caloGeom->getGeometry(detID);

      int dX = matched_ix-id_xtal.ieta();
      int dY = matched_iy-id_xtal.iphi();
      //std::cout<<dX<<" | "<<abs(dX)<<" | "<<id_xtal.ix()<<" | "<<matchedCrystal->ix()<<std::endl;
      if (abs(dX) <= halfSize && abs(dY) <= halfSize){
	int iX = dX + halfSize;
	int iY = dY + halfSize;
        EBImage[iX][iY] = hit.energy();
	if (geneleetaphi.size() == 4){
	  float deta_first_iter = std::abs(hitPosition->getPosition().eta() - geneleetaphi.at(0)); 
	  float deta_second_iter = std::abs(hitPosition->getPosition().eta() - geneleetaphi.at(2));
	  float dphi_first_iter = std::abs(hitPosition->getPosition().phi() - geneleetaphi.at(1)); 
	  float dphi_second_iter = std::abs(hitPosition->getPosition().phi() - geneleetaphi.at(3));
	  if (deta_first_iter < first_mindeta_first_gen){
	    second_mindeta_first_gen = first_mindeta_first_gen;
	    first_mindeta_first_gen = deta_first_iter;
	    second_mindeta_index_first_gen = first_mindeta_index_first_gen;
	    first_mindeta_index_first_gen = iX;
	  } else if (deta_first_iter < second_mindeta_first_gen){
	    second_mindeta_first_gen = deta_first_iter;
	    second_mindeta_index_first_gen = iX;
	  }
	  if (deta_second_iter < first_mindeta_second_gen){
	    second_mindeta_second_gen = first_mindeta_second_gen;
	    first_mindeta_second_gen = deta_second_iter;
	    second_mindeta_index_second_gen = first_mindeta_index_second_gen;
	    first_mindeta_index_second_gen = iX;
	  } else if (deta_second_iter < second_mindeta_second_gen){
	    second_mindeta_first_gen = deta_second_iter;
	    second_mindeta_index_second_gen = iX;
	  }
	  if (dphi_first_iter < first_mindphi_first_gen){
	    second_mindphi_first_gen = first_mindphi_first_gen;
	    first_mindphi_first_gen = dphi_first_iter;
	    second_mindphi_index_first_gen = first_mindphi_index_first_gen;
	    first_mindphi_index_first_gen = iY;
	  } else if (dphi_first_iter < second_mindphi_first_gen){
	    second_mindphi_first_gen = dphi_first_iter;
	    second_mindphi_index_first_gen = iY;
	  }
	  if (dphi_second_iter < first_mindphi_second_gen){
	    second_mindphi_second_gen = first_mindphi_second_gen;
	    first_mindphi_second_gen = dphi_second_iter;
	    second_mindphi_index_second_gen = first_mindphi_index_second_gen;
	    first_mindphi_index_second_gen = iY;
	  } else if (dphi_second_iter < second_mindphi_second_gen){
	    second_mindphi_first_gen = dphi_second_iter;
	    second_mindphi_index_second_gen = iY;
	  }
	}
      }
    }
    int subeta_first_gen;
    int subphi_first_gen;
    int subeta_second_gen;
    int subphi_second_gen;
    int sign;
    if (geneleetaphi.size() == 4){
      if (first_mindeta_index_first_gen > second_mindeta_index_first_gen) sign = -1;
      else sign = 1;
      subeta_first_gen = (int) sign * first_mindeta_first_gen / (first_mindeta_first_gen + second_mindeta_first_gen) * 14; 
      if (first_mindeta_index_second_gen > second_mindeta_index_second_gen) sign = -1;
      else sign = 1;
      subeta_second_gen = (int) sign * first_mindeta_second_gen / (first_mindeta_second_gen + second_mindeta_second_gen) * 14; 
      if (first_mindphi_index_first_gen > second_mindphi_index_first_gen) sign = -1;
      else sign = 1;
      subphi_first_gen = (int) sign * first_mindphi_first_gen / (first_mindphi_first_gen + second_mindphi_second_gen) * 14; 
      if (first_mindphi_index_second_gen > second_mindphi_index_second_gen) sign = -1;
      else sign = 1;
      subphi_second_gen = (int) sign * first_mindphi_second_gen / (first_mindphi_second_gen + second_mindphi_second_gen) * 14; 
      EleXY.push_back(first_mindeta_index_first_gen * 14 + subeta_first_gen);
      EleXY.push_back(first_mindphi_index_first_gen * 14 + subphi_first_gen);
      EleXY.push_back(first_mindeta_index_second_gen * 14 + subeta_second_gen);
      EleXY.push_back(first_mindphi_index_second_gen * 14 + subphi_second_gen);
      std::cout<< " 1st eta :" <<first_mindeta_index_first_gen * 14 + subeta_first_gen <<
	      " | 1st phi : " <<first_mindphi_index_first_gen * 14 + subphi_first_gen <<
	      " | 2nd eta : " <<first_mindeta_index_second_gen * 14 + subeta_second_gen <<
	      " | 2nd phi : " <<first_mindphi_index_second_gen * 14 + subphi_second_gen <<std::endl;

    }
    //}
    std::cout<<matched_ix << " | "<<matched_iy<<" | genele phi eta : "<<geneleetaphi.size()<<std::endl;
    for (const auto& row : EBImage) {
      for (const auto& pixel : row) {
        std::cout << pixel << " ";
      }
      std::cout << std::endl;
    }
    //matched_ix=ESDetId(electron.superCluster()->preshowerClusters().seed()).six();
    //matched_iy=ESDetId(electron.superCluster()->preshowerClusters().seed()).siy();
    matched_ix=std::numeric_limits<int>::min();
    matched_iy=std::numeric_limits<int>::min();
    //minDistance = std::numeric_limits<float>::max();
    //for (const auto& hit : *ESrecHitHandle){
    //  const auto& detID = hit.id();
    //  ESDetId id_silicon(hit.detid());
    //  const auto& hitPosition = caloGeom->getGeometry(detID);
    //  if (hitPosition->getPosition().z() * seedPosition.z() < 0) continue;

    //  float deltaEta = hitPosition->getPosition().eta()-electron.superCluster()->seed()->eta();
    //  float deltaPhi = hitPosition->getPosition().phi()-electron.superCluster()->seed()->phi();

    //  float distance = std::sqrt(deltaEta * deltaEta + deltaPhi * deltaPhi);
    //  if (distance < minDistance){
    //    minDistance = distance;
    //    matchedSilicon = &id_silicon;
    //    matched_ix = id_silicon.six();
    //    matched_iy = id_silicon.siy();
    //  }
    //  
    //}
    //std::cout<<matched_ix <<" | "<<matched_iy<<std::endl;
    //if (matchedSilicon){
    //  
    //  for (const auto& hit : *ESrecHitHandle){
    //    const auto& detID = hit.id();
    //    ESDetId id_silicon(hit.detid());
    //    const auto& hitPosition = caloGeom->getGeometry(detID);
    //    if (hitPosition->getPosition().z() * seedPosition.z() < 0) continue;
    //    int dX = matched_ix-id_silicon.six();
    //    int dY = matched_iy-id_silicon.siy();
    //    if (abs(dX) <= EShalfSize && abs(dY) <= EShalfSize){
    //      int iX = dX + EShalfSize;
    //      int iY = dY + EShalfSize;
    //      if (id_silicon.plane() == 1)ESImage_plane1[iX*32+(int)id_silicon.strip()-1][iY] = hit.energy();
    //      if (id_silicon.plane() == 2)ESImage_plane2[iX][iY*32+id_silicon.strip()-1] = hit.energy();
    //      //if (id_silicon.plane() == 1)ESImage_plane1[iX*32+(int)id_silicon.strip()-1][iY] = id_silicon.siy();
    //      //if (id_silicon.plane() == 2)ESImage_plane2[iX][iY*32+id_silicon.strip()-1] = id_silicon.siy();
    //    }
    //  
    //  
    //  }
    //}
    //for (const auto& row : ESImage_plane1) {
    //  for (const auto& pixel : row) {
    //    std::cout << pixel << " ";
    //  }
    //  std::cout << std::endl;
    //}
    //std::cout << "----" << std::endl;
    //for (const auto& row : ESImage_plane2) {
    //  for (const auto& pixel : row) {
    //    std::cout << pixel << " ";
    //  }
    //  std::cout << std::endl;
    //}
    //std::cout << "----" << std::endl;
    EBImage_branch = EBImage;
    //ES1Image_branch = ESImage_plane1;
    //ES2Image_branch = ESImage_plane2;
    //std::cout << matched_gen_prompt_ele <<" | "<<matched_gen_ele<<std::endl;
    //std::cout << "----" << std::endl;
    label_num_ele_hard = matched_gen_prompt_ele;
    label_num_ele = matched_gen_ele;
    ImageTree_->Fill();
  }



  return;
}

DEFINE_FWK_MODULE(MergedLeptonIDImageBarrel);
