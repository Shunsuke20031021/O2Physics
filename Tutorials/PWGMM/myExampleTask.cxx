// #include "Framework/runDataProcessing.h"
// #include "Framework/AnalysisTask.h"
// #include "Framework/AnalysisDataModel.h"
#include "Framework/runDataProcessing.h"
#include "Framework/AnalysisTask.h"
#include "Common/DataModel/TrackSelectionTables.h"


using namespace o2;
using namespace o2::framework;
using myCompleteTracks = soa::Join<aod::Tracks, aod::TrackExtra, aod::TracksDCA, aod::McTrackLabels>;

struct myExampleTask {
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  Configurable<int> nBinsPt{"nBinsPt", 100, "N bins in pT histo"};
  Configurable<float> maxDCAxy{"maxDCAxy", 0.2, "max DCAxy (in cm)"};
  Configurable<float> minTPCCrossedRows{"minTPCCrossedRows", 70, "in crossed rows in the TPC"};
  Configurable<float> maxPVz{"maxPVz", 100.0f, "max value of PVz (cm)"};

  void init(InitContext const&)
  {
    const AxisSpec axisCounter{1, 0.0f, +1.0f, ""};
    const AxisSpec axisEta{30, -1.5f, +1.5f, "#eta"};
    const AxisSpec axisPt{nBinsPt,0,10,"p_T"};
    const AxisSpec axisDeltaPt{100, -1.0, +1.0, "#Delta(p_{T})"};

    histos.add("ptResolution", "ptResolution", kTH2F, {axisPt, axisDeltaPt});
    histos.add("eventCounter", "eventCounter", kTH1F, {axisCounter});
    histos.add("etaHistogram", "etaHistogram", kTH1F, {axisEta});
    histos.add("ptHistogram", "ptHistogram", kTH1F, {axisPt});
    histos.add("ptHistogramPion", "ptHistogramPion", kTH1F, {axisPt});
    histos.add("ptHistogramKaon", "ptHistogramKaon", kTH1F, {axisPt});
    histos.add("ptHistogramProton", "ptHistogramProton", kTH1F, {axisPt});
  }

  void process(aod::Collision const& collision, myCompleteTracks const& tracks, aod::McParticles const&)
  {
    if(fabs(collision.posZ())>maxPVz){
      return;
    }
    histos.fill(HIST("eventCounter"), 0.5f);
    for (auto& track : tracks){
      if(track.has_mcParticle()){
      auto mcParticle = track.mcParticle();
      histos.fill(HIST("ptResolution"), track.pt(), track.pt() - mcParticle.pt());
        if(mcParticle.isPhysicalPrimary() && fabs(mcParticle.y())<0.5){
          if(abs(mcParticle.pdgCode())==211) histos.fill(HIST("ptHistogramPion"), mcParticle.pt());
          if(abs(mcParticle.pdgCode())==321) histos.fill(HIST("ptHistogramKaon"), mcParticle.pt());
          if(abs(mcParticle.pdgCode())==2212) histos.fill(HIST("ptHistogramProton"), mcParticle.pt());
        }
      }
      if( track.tpcNClsCrossedRows() < minTPCCrossedRows ) continue;
      if( fabs(track.dcaXY()) > maxDCAxy) continue;
      histos.fill(HIST("etaHistogram"), track.eta());
      histos.fill(HIST("ptHistogram"), track.pt());
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<myExampleTask>(cfgc)};
}