// Builds the (d,p) Final_Tree of the L1 events that pass YOUR TLvis cuts, with the same steps as PostAnalysis:
//   Pipe1 : L1 (GATCONF == 8, light cluster) of tree_preprocess_F_7Li  + TLvis cut instead of the RawTL cut
//   Pipe2 : EVertex (SRIM 1H, TL), EBeam, RecEBeam, Ex, ThetaCM  (copied from Pipes/Pipe2_Ex.cxx)
//   Pipe3 : the three filters of Pipes/Pipe3_Filter.cxx
// Output: ./Outputs/TLvis/tree_ex_F_7Li_d_p_TLvis_<mode>_filtered.root  (tree Final_Tree), which is the input of
// Fit_lDependent_TLvis.cxx and Ang_lDependent_TLvis.cxx
//
// mode = "all"      : cut ./Cuts/TLvis/tlvis_p_all.root for every |eps|
//        "eps"      : cuts ./Cuts/TLvis/tlvis_p_eps<i>.root per |eps| class
//        "official" : PostAnalysis cut in RawTL (check: must give the same L1 events as tree_ex_F_7Li_d_p_filtered.root)
// Usage: root -l -b -q 'TLvis_MakeTree.cxx("all")'
#include "ActKinematics.h"
#include "ActMergerData.h"
#include "ActModularData.h"
#include "ActParticle.h"
#include "ActSRIM.h"
#include "ActTPCData.h"

#include "ROOT/RDataFrame.hxx"

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TMath.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"

#include <iostream>
#include <string>
#include <vector>

#include "../../PrettyStyle.C"
#include "TLvisCuts.h"

void TLvis_MakeTree(TString mode = "all")
{
    PrettyStyle(false, true);
    std::string beam {"7Li"}, target {"d"}, light {"p"};

    TLvis::Selector sel {mode};
    if(!sel.Ok())
    {
        std::cout << "No cut found for mode " << mode << ": draw them first with TLvis_DrawPID.cxx\n";
        return;
    }
    const auto aux = TLvis::ReadInfo();

    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df {"PreProcessed_Tree", "../../PostAnalysis/Outputs/tree_preprocess_F_7Li.root"};

    // ---- Pipe1: L1 + TLvis cut
    auto dfL1 = df.Filter([](ActRoot::MergerData& m, ActRoot::ModularData& mod)
                          { return (mod.Get("GATCONF") == 8) && (m.fLightIdx != -1); },
                          {"MergerData", "ModularData"});
    auto dfInfo = dfL1.Define("TLvisInfo",
                              [&aux](ActRoot::MergerData& m)
                              { return TLvis::MakeInfo(aux, m.fRun, m.fEntry, m.fLight.fTL, m.fLight.fRawTL, m.fLight.fQtotal); },
                              {"MergerData"})
                      .Define("TLvis", [](const TLvis::Info& i) { return i.TLvis; }, {"TLvisInfo"})
                      .Define("absEps", [](const TLvis::Info& i) { return i.eps; }, {"TLvisInfo"});
    auto nL1 = dfL1.Count();
    auto nNoInfo = dfInfo.Filter([](float t) { return t < 0; }, {"TLvis"}).Count();
    // "official" works on RawTL and does not need Step2; the TLvis modes need sFirst
    bool needTLvis = mode != "official"; // official60 needs eps (Step2)
    auto gated = dfInfo.Filter([&sel, needTLvis](const TLvis::Info& i) { return (!needTLvis || i.TLvis >= 0) && sel.Pass(i); },
                               {"TLvisInfo"});

    // ---- Pipe2: kinematics (as Pipes/Pipe2_Ex.cxx)
    auto* srim {new ActPhysics::SRIM};
    srim->ReadTable(light, "../../Calibrations/SRIM/1H_900mb_CF4_95-5.txt");
    srim->ReadTable(beam, TString::Format("../../Calibrations/SRIM/%s_900mb_CF4_95-5.txt", beam.c_str()).Data());
    srim->ReadTable("mylar", TString::Format("../../Calibrations/SRIM/%s_Mylar.txt", beam.c_str()).Data());
    auto dfVertex = gated.Define("EVertex",
                                 [&](const ActRoot::MergerData& d)
                                 {
                                     double ret {};
                                     if(d.fLight.IsFilled())
                                         ret = srim->EvalInitialEnergy(light, d.fLight.fEs.front(), d.fLight.fTL);
                                     else // L1 trigger
                                         ret = srim->EvalEnergy(light, d.fLight.fTL);
                                     return ret;
                                 },
                                 {"MergerData"});
    ActPhysics::Particle pb {beam};
    ActPhysics::Particle pt {target};
    ActPhysics::Particle pl {light};
    double initialEnergy {7.558};
    initialEnergy = srim->Slow("mylar", initialEnergy * pb.GetAMU(), 0.0168);
    initialEnergy = srim->Slow(beam, initialEnergy, 60);
    initialEnergy = initialEnergy / pb.GetAMU();
    auto def = dfVertex.Define("EBeam", [&](const ActRoot::MergerData& d)
                               { return srim->Slow(beam, initialEnergy * pb.GetAMU(), d.fRP.X()); }, {"MergerData"});
    ActPhysics::Kinematics kin {pb, pt, pl, initialEnergy * pb.GetAMU()};
    def = def.Define("RecEBeam", [&](double EVertex, float ThetaLight)
                     { return kin.ReconstructBeamEnergyFromLabKinematics(EVertex, ThetaLight * TMath::DegToRad()); },
                     {"EVertex", "fThetaLight"});
    std::vector<ActPhysics::Kinematics> vkins {def.GetNSlots()};
    for(auto& k : vkins)
        k = kin;
    def = def.DefineSlot("Ex",
                         [&](unsigned int slot, const ActRoot::MergerData& d, double EVertex, double EBeam)
                         {
                             vkins[slot].SetBeamEnergy(EBeam);
                             return vkins[slot].ReconstructExcitationEnergy(EVertex, (d.fThetaLight) * TMath::DegToRad());
                         },
                         {"MergerData", "EVertex", "EBeam"});
    def = def.DefineSlot("ThetaCM",
                         [&](unsigned int slot, const ActRoot::MergerData& d, double EVertex, double EBeam)
                         {
                             vkins[slot].SetBeamEnergy(EBeam);
                             return vkins[slot].ReconstructTheta3CMFromLab(EVertex, (d.fThetaLight) * TMath::DegToRad()) *
                                    TMath::RadToDeg();
                         },
                         {"MergerData", "EVertex", "EBeam"});

    // ---- Pipe3: filters (as Pipes/Pipe3_Filter.cxx)
    auto dfFilter = def.Filter([](ActRoot::MergerData& m) { return !(m.fHeavy.fQave > 2000.); }, {"MergerData"})
                        .Filter(
                            [](ActRoot::MergerData& m)
                            {
                                auto TL {m.fHeavy.fTL};
                                auto theta {m.fThetaHeavy * TMath::DegToRad()};
                                auto x_end {m.fRP.X() + TL * TMath::Cos(theta)};
                                return !(x_end < 240);
                            },
                            {"MergerData"})
                        .Filter(
                            [](ActRoot::MergerData& m, ActRoot::TPCData& tpc)
                            {
                                auto rp {m.fRP};
                                auto rp_x {rp.X() / 2};
                                auto rp_y {rp.Y() / 2};
                                int counter {};
                                for(auto& cluster : tpc.fClusters)
                                    for(auto& v : cluster.GetRefToVoxels())
                                        if(v.GetPosition().Y() > rp_y - 3 && v.GetPosition().Y() < rp_y + 3 &&
                                           v.GetPosition().X() > rp_x - 10 && v.GetPosition().X() < rp_x + 10)
                                            if(v.GetCharge() > 3000.)
                                                counter++;
                                return !(counter > 1);
                            },
                            {"MergerData", "GETTree_TPCData"});

    gSystem->mkdir("./Outputs/TLvis", true);
    auto outfile {TString::Format("./Outputs/TLvis/tree_ex_F_7Li_d_p_TLvis_%s_filtered.root", mode.Data())};
    auto nGated = gated.Count();
    auto hEx = dfFilter.Histo1D({"hExL1", TString::Format("L1, TLvis cut (%s);E_{x} [MeV];counts / 50 keV", mode.Data()), 260, -3, 10},
                                "Ex");
    dfFilter.Snapshot("Final_Tree", outfile.Data(),
                      {"MergerData", "EVertex", "EBeam", "RecEBeam", "Ex", "ThetaCM", "TLvis", "absEps"});
    std::cout << "L1 events: " << *nL1 << " (without Step2 TLvis: " << *nNoInfo << ")\n"
              << "inside the cut (" << mode << "): " << *nGated << " ; after Pipe3 filters: " << hEx->GetEntries() << '\n'
              << "Saved " << outfile << '\n';

    // Comparison with the official p cut (PostAnalysis), L1 only
    ROOT::RDataFrame dfOff {"Final_Tree", "../../PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root"};
    auto hOff = dfOff.Filter([](ActRoot::MergerData& m) { return m.fLight.IsFilled() == false; }, {"MergerData"})
                    .Histo1D({"hExOff", "official cut;E_{x} [MeV];counts / 50 keV", 260, -3, 10}, "Ex");
    std::cout << "official p cut (tree_ex_F_7Li_d_p_filtered, L1): " << hOff->GetEntries() << '\n';
    auto* c = new TCanvas("cTLvisEx", "Ex TLvis cut", 900, 600);
    hOff->SetLineColor(kGray + 2);
    hOff->SetFillColorAlpha(kGray, 0.4);
    hEx->SetLineColor(kRed + 1);
    hEx->SetLineWidth(2);
    hEx->SetMaximum(1.15 * std::max(hEx->GetMaximum(), hOff->GetMaximum()));
    hEx->DrawClone("hist");
    hOff->DrawClone("hist same");
    hEx->DrawClone("hist same");
    c->BuildLegend(0.55, 0.75, 0.89, 0.89);
    c->SaveAs(TString::Format("./Outputs/TLvis/Ex_TLvis_%s.png", mode.Data()));
}
