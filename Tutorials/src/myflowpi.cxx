#include "Framework/runDataProcessing.h"
#include "Framework/AnalysisTask.h"
#include "Common/DataModel/TrackSelectionTables.h"
#include "Common/DataModel/PIDResponseTPC.h"
// #include "Common/DataModel/PIDResponseTOF.h"
#include <TMath.h>
#include <cmath>
#include <vector>

using namespace o2;
using namespace o2::framework;
using primaryTracks = soa::Join<aod::Tracks, aod::TrackExtra, aod::TracksDCA, aod::pidTPCPi, aod::pidTPCKa, aod::pidTPCPr>;
using v0Tracks = soa::Join<aod::Tracks, aod::TrackExtra, aod::TracksDCA, aod::pidTPCPi, aod::pidTPCPr>;
// --- save four-momentum ---
struct Track4Mom {
  float px, py, pz, E;
};

struct myExampleTask {
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  Configurable<int> nBinsPt{"nBinsPt", 100, "N bins in pT histo"};
  Configurable<float> maxDCAxy{"maxDCAxy", 0.2, "max DCAxy (in cm)"};
  Configurable<float> minTPCCrossedRows{"minTPCCrossedRows", 40, "in crossed rows in the TPC"};
  Configurable<float> maxPVz{"maxPVz", 100.0f, "max value of PVz (cm)"};
  
  Configurable<float> nSigCutTPC{"nSigCutTPC", 5.0f, "N-sigma cut for TPC PID"}; // sigma cut for pion identification
  // Configurable<float> nSigCutTOF{"nSigCutTOF", 3.0f, "N-sigma cut for TOF PID"};

  void init(InitContext const&)
  {
    const AxisSpec axisCounter{1, 0.0f, +1.0f, ""};
    const AxisSpec axisEta{30, -3.0f, +3.0f, "#eta"};
    const AxisSpec axisPtLinear{100, 0.0f, 20.0f, "p_{T} (GeV/c)"};
    
    // setting theta and phi
    const AxisSpec axisTheta{100, 0.0f, (float)TMath::Pi(), "#theta (rad)"};
    const AxisSpec axisPhi{100, 0.0f, (float)TMath::TwoPi(), "#phi (rad)"};
    // setting rapidity
    const AxisSpec axisY{120, -3.0f, +3.0f, "y"};
    // invariant mass
    const AxisSpec axisMass{1000, 0.0f, 10.0f, "Invariant Mass (GeV/c^{2})"};
    // cut flow v0 
    // 0: All V0s, 1: Valid Index, 2: Crossed Rows Pass, 3: PID Pass (K0s), 4: Mass > 0
    const AxisSpec axisCutFlow{6, -0.5f, 5.5f, "Cut Stage"};
    histos.add("CutFlow", "Cut Flow", kTH1F, {axisCutFlow});

    histos.add("eventCounter", "eventCounter", kTH1F, {axisCounter});
    histos.add("etaHistogram", "etaHistogram", kTH1F, {axisEta});
    histos.add("ptHistogram", "ptHistogram", kTH1F, {axisPtLinear});

    // histograms for pion+ & pion- pt VS theta and pt VS phi
    histos.add("PtThetaPiPlus", "p_{T} vs #theta for #pi^{+}", kTProfile, {axisPtLinear});
    histos.add("PtThetaPiMinus", "p_{T} vs #theta for #pi^{-}", kTProfile, {axisPtLinear});
    histos.add("PtPhiPiPlus", "p_{T} vs #phi for #pi^{+}", kTProfile, {axisPtLinear});
    histos.add("PtPhiPiMinus", "p_{T} vs #phi for #pi^{-}", kTProfile, {axisPtLinear});
    // pt of pion+ & pion-
    histos.add("PtHistogramPionPlus", "p_{T} for #pi^{+}", kTH1F, {axisPtLinear});
    histos.add("PtHistogramPionMinus", "p_{T} for #pi^{-}", kTH1F, {axisPtLinear});

    // --- pion plus ---
    histos.add("PtPionPlus", "p_{T} for #pi^{+}", kTH1F, {axisPtLinear});
    histos.add("ThetaPionPlus", "theta for #pi^{+}", kTH1F, {axisTheta});
    histos.add("PhiPionPlus", "phi for #pi^{+}", kTH1F, {axisPhi});
    histos.add("EtaPionPlus", "#eta for #pi^{+}", kTH1F, {axisEta});
    histos.add("YPionPlus", "y for #pi^{+}", kTH1F, {axisY});

    // --- pion minus ---
    histos.add("PtPionMinus", "p_{T} for #pi^{-}", kTH1F, {axisPtLinear});
    histos.add("ThetaPionMinus", "theta for #pi^{-}", kTH1F, {axisTheta});
    histos.add("PhiPionMinus", "phi for #pi^{-}", kTH1F, {axisPhi});
    histos.add("EtaPionMinus", "#eta for #pi^{-}", kTH1F, {axisEta});
    histos.add("YPionMinus", "y for #pi^{-}", kTH1F, {axisY});

    // --- kaon plus ---
    histos.add("PtKaonPlus", "p_{T} for K^{+}", kTH1F, {axisPtLinear});
    histos.add("ThetaKaonPlus", "theta for K^{+}", kTH1F, {axisTheta});
    histos.add("PhiKaonPlus", "phi for K^{+}", kTH1F, {axisPhi});
    histos.add("EtaKaonPlus", "#eta for K^{+}", kTH1F, {axisEta});
    histos.add("YKaonPlus", "y for K^{+}", kTH1F, {axisY});

    // --- kaon minus ---
    histos.add("PtKaonMinus", "p_{T} for K^{-}", kTH1F, {axisPtLinear});
    histos.add("ThetaKaonMinus", "theta for K^{-}", kTH1F, {axisTheta});
    histos.add("PhiKaonMinus", "phi for K^{-}", kTH1F, {axisPhi});
    histos.add("EtaKaonMinus", "#eta for K^{-}", kTH1F, {axisEta});
    histos.add("YKaonMinus", "y for K^{-}", kTH1F, {axisY});

    // --- proton plus ---
    histos.add("PtProtonPlus", "p_{T} for #bar{p}", kTH1F, {axisPtLinear});
    histos.add("ThetaProtonPlus", "theta for #bar{p}", kTH1F, {axisTheta});
    histos.add("PhiProtonPlus", "phi for #bar{p}", kTH1F, {axisPhi});
    histos.add("EtaProtonPlus", "#eta for #bar{p}", kTH1F, {axisEta});
    histos.add("YProtonPlus", "y for #bar{p}", kTH1F, {axisY});

    // --- proton minus ---
    histos.add("PtProtonMinus", "p_{T} for #bar{p}", kTH1F, {axisPtLinear});
    histos.add("ThetaProtonMinus", "theta for #bar{p}", kTH1F, {axisTheta});
    histos.add("PhiProtonMinus", "phi for #bar{p}", kTH1F, {axisPhi});
    histos.add("EtaProtonMinus", "#eta for #bar{p}", kTH1F, {axisEta});
    histos.add("YProtonMinus", "y for #bar{p}", kTH1F, {axisY});

    // --- K0s Invariant Mass ---
    histos.add("MassK0s", "K^{0}_{s} #rightarrow #pi^{+}#pi^{-} Invariant Mass", kTH1F, {axisMass});
    // --- Background ---
    histos.add("MassK0s_Bkg_pp", "#pi^{+}#pi^{+} Invariant Mass (Background)", kTH1F, {axisMass});
    histos.add("MassK0s_Bkg_mm", "#pi^{-}#pi^{-} Invariant Mass (Background)", kTH1F, {axisMass});
    // --- lambda Invariant Mass ---
    histos.add("MassLambda", "#Lambda #rightarrow p + #pi^{-} Invariant Mass", kTH1F, {axisMass});
    histos.add("MassAntiLambda", "#bar{#Lambda} #rightarrow #bar{p} + #pi^{+} Invariant Mass", kTH1F, {axisMass});
    // --- check v0 table ---
    histos.add("v0trackeventcounter", "v0trackeventcounter", kTH1F, {axisCounter});
    histos.add("v0trackpt", "v0trackpt", kTH1F, {axisPtLinear});
    histos.add("v0tracketa", "v0tracketa", kTH1F, {axisEta});
    histos.add("v0trackphi", "v0trackphi", kTH1F, {axisPhi});
    // --- v0 positive track ---
    histos.add("v0PosTrackPt", "v0 Pos Daughter Track p_{T}", kTH1F, {axisPtLinear});
    histos.add("v0PosTrackEta", "v0 Pos Daughter Track #eta", kTH1F, {axisEta});
    histos.add("v0PosTrackPhi", "v0 Pos Daughter Track #phi", kTH1F, {axisPhi});
    // --- v0 negative track ---
    histos.add("v0NegTrackPt", "v0 Neg Daughter Track p_{T}", kTH1F, {axisPtLinear});
    histos.add("v0NegTrackEta", "v0 Neg Daughter Track #eta", kTH1F, {axisEta});
    histos.add("v0NegTrackPhi", "v0 Neg Daughter Track #phi", kTH1F, {axisPhi});
  }

  void process(aod::Collision const& collision, primaryTracks const& pTracks, v0Tracks const& vTracks, aod::V0s const& v0s, aod::Tracks const&)
  {
    if(std::fabs(collision.posZ()) > maxPVz){
      return;
    }
    if (pTracks.size() == 0 && vTracks.size() == 0) return;
    histos.fill(HIST("eventCounter"), 0.5f);

    // --- particle mass ---
    const float massPi = 0.13957f;
    const float massKa = 0.49368f;
    const float massPr = 0.93827f;

    // --- save 1event pion info ---
    std::vector<Track4Mom> pionPlusList;
    std::vector<Track4Mom> pionMinusList;

    // for (auto& track : tracks){
    //   // track selection
    //   if( track.tpcNClsCrossedRows() < minTPCCrossedRows ) continue;
    //   if( std::fabs(track.dcaXY()) > maxDCAxy) continue;
      
    //   histos.fill(HIST("etaHistogram"), track.eta());
    //   histos.fill(HIST("ptHistogram"), track.pt());
      
    //   float pt = track.pt();
    //   float phi = track.phi();
    //   float eta = track.eta();
    //   // convert eta to theta
    //   float theta = 2.0f * std::atan(std::exp(-track.eta()));

    //   auto fillParticle = [&](float nSigma,float mass,
    //                             const auto& hPtPos, const auto& hThetaPos, const auto& hEtaPos, const auto& hPhiPos, const auto& hYPos,
    //                             const auto& hPtNeg, const auto& hThetaNeg, const auto& hEtaNeg, const auto& hPhiNeg, const auto& hYNeg)
    //                             {
    //   if (std::fabs(nSigma) >= nSigCutTPC) return;

    //   // --- calculate rapidity ---
    //   float p = track.p();
    //   float pz = track.pz();
    //   float E = std::sqrt((p * p) + (mass * mass));
    //   float y = 0.5f * std::log((E + pz)/(E - pz));

    //   if (track.sign() > 0) {
    //         histos.fill(hPtPos,pt);
    //         histos.fill(hThetaPos, theta);
    //         histos.fill(hEtaPos, eta);
    //         histos.fill(hPhiPos, phi);
    //         histos.fill(hYPos, y);
    //   } else if (track.sign() < 0){
    //         histos.fill(hPtNeg,pt);
    //         histos.fill(hThetaNeg, theta);
    //         histos.fill(hEtaNeg, eta);
    //         histos.fill(hPhiNeg, phi);
    //         histos.fill(hYNeg, y);
    //   }
    //   };

    //   fillParticle(track.tpcNSigmaPi(), massPi,
    //                   HIST("PtPionPlus"), HIST("ThetaPionPlus"), HIST("EtaPionPlus"), HIST("PhiPionPlus"), HIST("YPionPlus"),
    //                   HIST("PtPionMinus"), HIST("ThetaPionMinus"), HIST("EtaPionMinus"), HIST("PhiPionMinus"), HIST("YPionMinus"));
    //   fillParticle(track.tpcNSigmaKa(), massKa,
    //                   HIST("PtKaonPlus"), HIST("ThetaKaonPlus"), HIST("EtaKaonPlus"), HIST("PhiKaonPlus"),HIST("YKaonPlus"),
    //                   HIST("PtKaonMinus"), HIST("ThetaKaonMinus"), HIST("EtaKaonMinus"), HIST("PhiKaonMinus"), HIST("YKaonMinus"));
    //   fillParticle(track.tpcNSigmaPr(), massPr,
    //                   HIST("PtProtonPlus"), HIST("ThetaProtonPlus"), HIST("EtaProtonPlus"), HIST("PhiProtonPlus"), HIST("YProtonPlus"),
    //                   HIST("PtProtonMinus"), HIST("ThetaProtonMinus"), HIST("EtaProtonMinus"), HIST("PhiProtonMinus"), HIST("YProtonMinus"));

    //     // --- kTProfile for pion ---
    //   if (std::fabs(track.tpcNSigmaPi()) < nSigCutTPC) 
    //   {
    //     float px = track.px();
    //     float py = track.py(); 
    //     float pz = track.pz();
    //     float E = std::sqrt((px * px) + (py * py) + (pz * pz) + (massPi * massPi));

    //   if (track.sign() > 0) {
    //     pionPlusList.push_back({px, py, pz, E});
    //     histos.fill(HIST("PtThetaPiPlus"), pt, theta);
    //     histos.fill(HIST("PtPhiPiPlus"), pt, phi);
    //   } else if (track.sign() < 0) {
    //     pionMinusList.push_back({px, py, pz, E});
    //     histos.fill(HIST("PtThetaPiMinus"), pt, theta);
    //     histos.fill(HIST("PtPhiPiMinus"), pt, phi);
    //   }

    //   }
    // } // end of track loop
  for (auto& track : pTracks){
      // common TPC cut 
      if ( track.tpcNClsCrossedRows() < minTPCCrossedRows ) continue;

      float pt = track.pt();
      float phi = track.phi();
      float eta = track.eta();
      float theta = 2.0f * std::atan(std::exp(-eta));
      float dcaXY = std::fabs(track.dcaXY());
      // --- fill histograms for primary tracks ---
      auto fillParticle = [&](float nSigma,float mass,
                                const auto& hPtPos, const auto& hThetaPos, const auto& hEtaPos, const auto& hPhiPos, const auto& hYPos,
                                const auto& hPtNeg, const auto& hThetaNeg, const auto& hEtaNeg, const auto& hPhiNeg, const auto& hYNeg)
      {
        if (std::fabs(nSigma) >= nSigCutTPC) return;
        float p = track.p();
        float pz = track.pz();
        float E = std::sqrt((p * p) + (mass * mass));
        float y = 0.5f * std::log((E + pz)/(E - pz));

        if (track.sign() > 0) {
              histos.fill(hPtPos,pt); 
              histos.fill(hThetaPos, theta); 
              histos.fill(hEtaPos, eta); 
              histos.fill(hPhiPos, phi); 
              histos.fill(hYPos, y);
        } else if (track.sign() < 0){
              histos.fill(hPtNeg,pt); 
              histos.fill(hThetaNeg, theta); 
              histos.fill(hEtaNeg, eta); 
              histos.fill(hPhiNeg, phi); 
              histos.fill(hYNeg, y);
        }
      };

      // Process Primary Tracks
      if (dcaXY < maxDCAxy) {
          histos.fill(HIST("etaHistogram"), eta);
          histos.fill(HIST("ptHistogram"), pt);

          // pTracks
          fillParticle(track.tpcNSigmaPi(), massPi, HIST("PtPionPlus"), HIST("ThetaPionPlus"), HIST("EtaPionPlus"), HIST("PhiPionPlus"), HIST("YPionPlus"), HIST("PtPionMinus"), HIST("ThetaPionMinus"), HIST("EtaPionMinus"), HIST("PhiPionMinus"), HIST("YPionMinus"));
          fillParticle(track.tpcNSigmaKa(), massKa, HIST("PtKaonPlus"), HIST("ThetaKaonPlus"), HIST("EtaKaonPlus"), HIST("PhiKaonPlus"),HIST("YKaonPlus"), HIST("PtKaonMinus"), HIST("ThetaKaonMinus"), HIST("EtaKaonMinus"), HIST("PhiKaonMinus"), HIST("YKaonMinus"));
          fillParticle(track.tpcNSigmaPr(), massPr, HIST("PtProtonPlus"), HIST("ThetaProtonPlus"), HIST("EtaProtonPlus"), HIST("PhiProtonPlus"), HIST("YProtonPlus"), HIST("PtProtonMinus"), HIST("ThetaProtonMinus"), HIST("EtaProtonMinus"), HIST("PhiProtonMinus"), HIST("YProtonMinus"));
      
          if (std::fabs(track.tpcNSigmaPi()) < nSigCutTPC) {
              if (track.sign() > 0) {
                  histos.fill(HIST("PtThetaPiPlus"), pt, theta); histos.fill(HIST("PtPhiPiPlus"), pt, phi);
              }  else if (track.sign() < 0) {
                  histos.fill(HIST("PtThetaPiMinus"), pt, theta); histos.fill(HIST("PtPhiPiMinus"), pt, phi);
              }
          }
      } 
  } 


  // --- v0 analysis ---
  for (auto& track : vTracks){
      if ( track.tpcNClsCrossedRows() < minTPCCrossedRows ) continue;
      float dcaXY = std::fabs(track.dcaXY());

      // Process Secondary Tracks 
      if (std::fabs(track.tpcNSigmaPi()) < nSigCutTPC) {
          if (dcaXY > 0.1f && dcaXY < 1.2f) { // ノイズ除去のため
              float px = track.px();
              float py = track.py(); 
              float pz = track.pz();
              float E = std::sqrt((px * px) + (py * py) + (pz * pz) + (massPi * massPi));

              if (track.sign() > 0) {
                  pionPlusList.push_back({px, py, pz, E});
              } else if (track.sign() < 0) {
                  pionMinusList.push_back({px, py, pz, E});
              }
          }
      }
  }
      
      // // --- calc of K0s invariant mass ---
      // for (const auto& p1 : pionPlusList){
      //   for (const auto& p2 : pionMinusList){
          
      //     float pxTot = p1.px + p2.px;
      //     float pyTot = p1.py + p2.py;
      //     float pzTot = p1.pz + p2.pz;
      //     float ETot = p1.E + p2.E;

      //     float massSq = (ETot * ETot) - (pxTot * pxTot + pyTot * pyTot + pzTot * pzTot);
      //     if (massSq > 0.0f) {
      //       histos.fill(HIST("MassK0s"), std::sqrt(massSq));
      //     }
      //   }
      // }
      // ---  using v0 table ---
      // --- setting index ---
      auto findLocalIndex = [&](int globalIdx) -> int {
          int localIdx = 0;
          for (auto& t : vTracks) {
              if (t.index() == globalIdx) return localIdx;
              localIdx++;
          }
          return -1;
      };
      for (auto& v0 : v0s){
        // --- calc of mass using v0 table ---
        histos.fill(HIST("CutFlow"),0);

        int posLocalIdx = findLocalIndex(v0.posTrack().index());
        int negLocalIdx = findLocalIndex(v0.negTrack().index());

        if (posLocalIdx < 0 || negLocalIdx < 0) continue;
        // --- index entry ---
        histos.fill(HIST("CutFlow"),1);

        auto myPosTrack = *(vTracks.begin() + posLocalIdx);
        auto myNegTrack = *(vTracks.begin() + negLocalIdx);

        if (myPosTrack.tpcNClsCrossedRows() < minTPCCrossedRows ||
            myNegTrack.tpcNClsCrossedRows() < minTPCCrossedRows) continue;
        // --- after TPC cut entry ---
        histos.fill(HIST("CutFlow"),2);

        histos.fill(HIST("v0trackeventcounter"), 0.5f);

        histos.fill(HIST("v0PosTrackPt"), myPosTrack.pt());
        histos.fill(HIST("v0PosTrackEta"), myPosTrack.eta());
        histos.fill(HIST("v0PosTrackPhi"), myPosTrack.phi());

        histos.fill(HIST("v0NegTrackPt"), myNegTrack.pt());
        histos.fill(HIST("v0NegTrackEta"), myNegTrack.eta());
        histos.fill(HIST("v0NegTrackPhi"), myNegTrack.phi());

        // float posDcaXY = std::fabs(myPosTrack.dcaXY());
        // float negDcaXY = std::fabs(myNegTrack.dcaXY());

        // calc momentum
        float pxTot = myPosTrack.px() + myNegTrack.px();
        float pyTot = myPosTrack.py() + myNegTrack.py();
        float pzTot = myPosTrack.pz() + myNegTrack.pz();
        float pTotSq = pxTot * pxTot + pyTot * pyTot + pzTot * pzTot;
        // calc v0 momentum
        float ptV0 = std::sqrt(pxTot * pxTot + pyTot * pyTot);
        float pV0 = std::sqrt(pTotSq);
        float etaV0 = 0.5f * std::log((pV0 + pzTot) / (pV0 - pzTot)); // 簡易的なeta
        float phiV0 = std::atan2(pyTot, pxTot);
        if (phiV0 < 0) phiV0 += 2.0f * TMath::Pi();

        histos.fill(HIST("v0trackpt"), ptV0);
        histos.fill(HIST("v0tracketa"), etaV0);
        histos.fill(HIST("v0trackphi"), phiV0);

        float pPosSq = myPosTrack.p() * myPosTrack.p();
        float pNegSq = myNegTrack.p() * myNegTrack.p();

        // --- k0s mass ---
            if (std::fabs(myPosTrack.tpcNSigmaPi())< nSigCutTPC &&
                std::fabs(myNegTrack.tpcNSigmaPi())< nSigCutTPC) {

                histos.fill(HIST("CutFlow"),3);

                float E_pos = std::sqrt(pPosSq + massPi * massPi);
                float E_neg = std::sqrt(pNegSq + massPi * massPi);
                float massSq = (E_pos + E_neg) * (E_pos + E_neg) - pTotSq;
                if (massSq > 0.0f) {
                  histos.fill(HIST("CutFlow"),4);
                  histos.fill(HIST("MassK0s"), std::sqrt(massSq));
                }
            }
        
        // --- lambda mass ---
            if (std::fabs(myPosTrack.tpcNSigmaPr())< nSigCutTPC &&
                std::fabs(myNegTrack.tpcNSigmaPi())< nSigCutTPC) {
                float E_pos = std::sqrt(pPosSq + massPr * massPr);
                float E_neg = std::sqrt(pNegSq + massPi * massPi);
                float massSq = (E_pos + E_neg) * (E_pos + E_neg) - pTotSq;
                if (massSq > 0.0f) histos.fill(HIST("MassLambda"), std::sqrt(massSq));
            }
        // --- lambda bar mass ---
            if (std::fabs(myPosTrack.tpcNSigmaPi())< nSigCutTPC &&
                std::fabs(myNegTrack.tpcNSigmaPr())< nSigCutTPC) {
                float E_pos = std::sqrt(pPosSq + massPi * massPi);
                float E_neg = std::sqrt(pNegSq + massPr * massPr);
                float massSq = (E_pos + E_neg) * (E_pos + E_neg) - pTotSq;
                if (massSq > 0.0f) histos.fill(HIST("MassAntiLambda"), std::sqrt(massSq));
            } 
      }
      // Background pion+ & pion+
      for (size_t i = 0; i < pionPlusList.size(); ++i){
        for (size_t j = i + 1; j < pionPlusList.size(); ++j){

          const auto& p1 = pionPlusList[i];
          const auto& p2 = pionPlusList[j];

          float pxTot = p1.px + p2.px;
          float pyTot = p1.py + p2.py;
          float pzTot = p1.pz + p2.pz;
          float ETot = p1.E + p2.E;

          float massSq = (ETot * ETot) - (pxTot * pxTot + pyTot * pyTot + pzTot * pzTot);
          if (massSq > 0.0f) {
            histos.fill(HIST("MassK0s_Bkg_pp"), std::sqrt(massSq));
          }
        }
      }
      // Background pion- & pion-
      for (size_t i =0; i < pionMinusList.size(); ++i){
        for (size_t j = i + 1; j < pionMinusList.size(); ++j){
          const auto& p1 = pionMinusList[i];
          const auto& p2 = pionMinusList[j];

          float pxTot = p1.px + p2.px;
          float pyTot = p1.py + p2.py;
          float pzTot = p1.pz + p2.pz;
          float ETot = p1.E + p2.E;

          float massSq = (ETot * ETot) - (pxTot * pxTot + pyTot * pyTot + pzTot * pzTot);
          if (massSq > 0.0f) {
            histos.fill(HIST("MassK0s_Bkg_mm"), std::sqrt(massSq));
          }
        }
      }

    }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<myExampleTask>(cfgc)};
}