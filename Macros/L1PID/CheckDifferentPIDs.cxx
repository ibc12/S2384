#include "ActCutsManager.h"
#include "ActDataManager.h"
#include "ActKinematics.h"
#include "ActMergerData.h"
#include "ActModularData.h"
#include "ActTypes.h"

#include "ROOT/RDataFrame.hxx"
#include "ROOT/TThreadedObject.hxx"

#include "TCanvas.h"
#include "TH2.h"
#include "TH2D.h"
#include "TString.h"

#include <fstream>
#include <map>
#include <string>

#include "../../PrettyStyle.C"

void CheckDifferentPIDs()
{
    PrettyStyle(true, true);
    // Get all data for 7Li (there is no triton there, so easier to see deuterium)
    std::string beam {"11Li"};
    std::string target {"d"};
    std::string light {"p"};

    auto inFile {TString::Format("../../PostAnalysis/Outputs/tree_preprocess_F_%s.root", beam.c_str())};

    // RDataFrame
    ROOT::EnableImplicitMT();
    ROOT::RDataFrame dforigin {"PreProcessed_Tree", inFile};

    // Filter GATCONF == L1
    auto df = dforigin.Filter([](ActRoot::ModularData& mod) { return mod.Get("GATCONF") == 8; }, {"ModularData"});
    auto df_theta_bigger_100 = df.Filter([](ActRoot::MergerData& m) { return m.fThetaLight > 100; }, {"MergerData"});
    auto df_phi_between_80_100 =
        df.Filter([](ActRoot::MergerData& m)
                  { return (m.fPhiLight >= 80 && m.fPhiLight <= 100) || (m.fPhiLight >= -100 && m.fPhiLight <= -80); },
                  {"MergerData"});
    auto df_phi_between_80_100_theta_bigger_100 = df_theta_bigger_100.Filter(
        [](ActRoot::MergerData& m)
        { return (m.fPhiLight >= 80 && m.fPhiLight <= 100) || (m.fPhiLight >= -100 && m.fPhiLight <= -80); },
        {"MergerData"});
    // Get the cut for PID
    ActRoot::CutsManager<std::string> cuts;
    cuts.ReadCut("l1",
                 TString::Format("../../PostAnalysis/Cuts/pid_%s_l1_%s.root", light.c_str(), beam.c_str()).Data());

    // Fill histogram TL vs Q and ThetaLight vs Q for both dfs
    auto hL1_track = new TH2D("hL1_track", "L1 RawTL vs Q;RawTL [ua];Q_{total}", 240, 0, 120, 2000, 0, 300000);
    auto hL1_track_mm = new TH2D("hL1_track_mm", "L1 TL vs Q (total);TL [mm];Q_{total}", 320, 0, 200, 2000, 0, 300000);
    auto hL1_track_mm_Qave =
        new TH2D("hL1_track_mm_Qave", "L1 TL vs Q (ave);TL [mm];Q_{ave}", 320, 0, 200, 200, 0, 5000);

    // Histogram for pid for events with theta bigger than 100 degrees
    auto hL1_track_theta_bigger_100 =
        new TH2D("hL1_track_theta_bigger_100", "L1 RawTL vs Q (total) for #theta > 100;RawTL [ua];Q_{total}", 240, 0,
                 120, 2000, 0, 300000);
    auto hL1_track_mm_theta_bigger_100 =
        new TH2D("hL1_track_mm_theta_bigger_100", "L1 TL vs Q (total) for #theta > 100;TL [mm];Q_{total}", 320, 0, 200,
                 2000, 0, 300000);
    auto hL1_track_mm_Qave_theta_bigger_100 =
        new TH2D("hL1_track_mm_Qave_theta_bigger_100", "L1 TL vs Q (ave) for #theta > 100;TL [mm];Q_{ave}", 320, 0, 200,
                 200, 0, 5000);

    // Histograms for pid for events with phi between 80 and 100 degrees
    auto hL1_track_phi_between_80_100 =
        new TH2D("hL1_track_phi_between_80_100", "L1 RawTL vs Q (total) for 80 < #phi < 100;RawTL [ua];Q_{total}", 240,
                 0, 120, 2000, 0, 300000);
    auto hL1_track_mm_phi_between_80_100 =
        new TH2D("hL1_track_mm_phi_between_80_100", "L1 TL vs Q (total) for 80 < #phi < 100;TL [mm];Q_{total}", 320, 0,
                 200, 2000, 0, 300000);
    auto hL1_track_mm_Qave_phi_between_80_100 =
        new TH2D("hL1_track_mm_Qave_phi_between_80_100", "L1 TL vs Q (ave) for 80 < #phi < 100;TL [mm];Q_{ave}", 320, 0,
                 200, 200, 0, 5000);

    // Histograms for pid for events with phi between 80 and 100 degrees and theta bigger than 100 degrees
    auto hL1_track_phi_between_80_100_theta_bigger_100 =
        new TH2D("hL1_track_phi_between_80_100_theta_bigger_100",
                 "L1 RawTL vs Q (total) for 80 < #phi < 100 and #theta > 100;RawTL [ua];Q_{total}", 240, 0, 120, 2000,
                 0, 300000);
    auto hL1_track_mm_phi_between_80_100_theta_bigger_100 = new TH2D(
        "hL1_track_mm_phi_between_80_100_theta_bigger_100",
        "L1 TL vs Q (total) for 80 < #phi < 100 and #theta > 100;TL [mm];Q_{total}", 320, 0, 200, 2000, 0, 300000);
    auto hL1_track_mm_Qave_phi_between_80_100_theta_bigger_100 =
        new TH2D("hL1_track_mm_Qave_phi_between_80_100_theta_bigger_100",
                 "L1 TL vs Q (ave) for 80 < #phi < 100 and #theta > 100;TL [mm];Q_{ave}", 320, 0, 200, 200, 0, 5000);


    df.Foreach(
        [&](const ActRoot::MergerData& m)
        {
            hL1_track->Fill(m.fLight.fRawTL, m.fLight.fQtotal);
            hL1_track_mm->Fill(m.fLight.fTL, m.fLight.fQtotal);
            hL1_track_mm_Qave->Fill(m.fLight.fTL, m.fLight.fQave);
        },
        {"MergerData"});

    df_theta_bigger_100.Foreach(
        [&](const ActRoot::MergerData& m)
        {
            hL1_track_theta_bigger_100->Fill(m.fLight.fRawTL, m.fLight.fQtotal);
            hL1_track_mm_theta_bigger_100->Fill(m.fLight.fTL, m.fLight.fQtotal);
            hL1_track_mm_Qave_theta_bigger_100->Fill(m.fLight.fTL, m.fLight.fQave);
        },
        {"MergerData"});

    df_phi_between_80_100.Foreach(
        [&](const ActRoot::MergerData& m)
        {
            hL1_track_phi_between_80_100->Fill(m.fLight.fRawTL, m.fLight.fQtotal);
            hL1_track_mm_phi_between_80_100->Fill(m.fLight.fTL, m.fLight.fQtotal);
            hL1_track_mm_Qave_phi_between_80_100->Fill(m.fLight.fTL, m.fLight.fQave);
        },
        {"MergerData"});

    df_phi_between_80_100_theta_bigger_100.Foreach(
        [&](const ActRoot::MergerData& m)
        {
            hL1_track_phi_between_80_100_theta_bigger_100->Fill(m.fLight.fRawTL, m.fLight.fQtotal);
            hL1_track_mm_phi_between_80_100_theta_bigger_100->Fill(m.fLight.fTL, m.fLight.fQtotal);
            hL1_track_mm_Qave_phi_between_80_100_theta_bigger_100->Fill(m.fLight.fTL, m.fLight.fQave);
        },
        {"MergerData"});

    // Draw the histograms
    auto* c_all_theta = new TCanvas("c_all_theta", "c_all_theta", 1200, 800);
    c_all_theta->Divide(3, 1);
    c_all_theta->cd(1);
    hL1_track->DrawClone("COLZ");
    c_all_theta->cd(2);
    hL1_track_mm->DrawClone("COLZ");
    c_all_theta->cd(3);
    hL1_track_mm_Qave->DrawClone("COLZ");

    auto* c_theta_bigger_100 = new TCanvas("c_theta_bigger_100", "c_theta_bigger_100", 1200, 800);
    c_theta_bigger_100->Divide(3, 1);
    c_theta_bigger_100->cd(1);
    hL1_track_theta_bigger_100->DrawClone("COLZ");
    c_theta_bigger_100->cd(2);
    hL1_track_mm_theta_bigger_100->DrawClone("COLZ");
    c_theta_bigger_100->cd(3);
    hL1_track_mm_Qave_theta_bigger_100->DrawClone("COLZ");

    auto* c_phi_between_80_100 = new TCanvas("c_phi_between_80_100", "c_phi_between_80_100", 1200, 800);
    c_phi_between_80_100->Divide(3, 1);
    c_phi_between_80_100->cd(1);
    hL1_track_phi_between_80_100->DrawClone("COLZ");
    c_phi_between_80_100->cd(2);
    hL1_track_mm_phi_between_80_100->DrawClone("COLZ");
    c_phi_between_80_100->cd(3);
    hL1_track_mm_Qave_phi_between_80_100->DrawClone("COLZ");

    auto* c_phi_between_80_100_theta_bigger_100 =
        new TCanvas("c_phi_between_80_100_theta_bigger_100", "c_phi_between_80_100_theta_bigger_100", 1200, 800);
    c_phi_between_80_100_theta_bigger_100->Divide(3, 1);
    c_phi_between_80_100_theta_bigger_100->cd(1);
    hL1_track_phi_between_80_100_theta_bigger_100->DrawClone("COLZ");
    c_phi_between_80_100_theta_bigger_100->cd(2);
    hL1_track_mm_phi_between_80_100_theta_bigger_100->DrawClone("COLZ");
    c_phi_between_80_100_theta_bigger_100->cd(3);
    hL1_track_mm_Qave_phi_between_80_100_theta_bigger_100->DrawClone("COLZ");
}