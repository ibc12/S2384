// Copy of Fits/7Li_dp_testL1/Ang_lDependent.cxx for the L1 events that pass the TLvis cuts.
// Only changes: input tree (TLvis_MakeTree.cxx output), paths relative to Macros/Charge Profile and outputs in
// ./Outputs/TLvis/<mode>/ (run Fit_lDependent_TLvis.cxx with the same mode first: it writes the interface).
// mode = "all" | "eps" | "official"
// Usage: root -l 'Ang_lDependent_TLvis.cxx("all")'
#include "ActKinematics.h"
#include "ActMergerData.h"

#include "ROOT/RDataFrame.hxx"

#include "TCanvas.h"
#include "TColor.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TStyle.h"

#include "AngComparator.h"
#include "AngDifferentialXS.h"
#include "AngFitter.h"
#include "AngGlobals.h"
#include "AngIntervals.h"
#include "FitInterface.h"
#include "Interpolators.h"
#include "PhysExperiment.h"

#include <string>
#include <vector>

#include "../../PrettyStyle.C"
#include "../../Fits/Histos.h"

// Align the lower limit to the next interval boundary.
double AlignMin(double x, double thetaMin, double thetaMax, double thetaStep)
{
    if(x <= thetaMin)
        return thetaMin;

    if(x >= thetaMax)
        return thetaMax;

    double n {(x - thetaMin) / thetaStep};
    double nearest {std::round(n)};

    if(std::abs(n - nearest) < 1.e-9)
        n = nearest;

    return std::min(thetaMax, thetaMin + std::ceil(n) * thetaStep);
}

// Align the upper limit to the previous interval boundary.
double AlignMax(double x, double thetaMin, double thetaMax, double thetaStep)
{
    if(x >= thetaMax)
        return thetaMax;

    if(x <= thetaMin)
        return thetaMin;

    double n {(x - thetaMin) / thetaStep};
    double nearest {std::round(n)};

    if(std::abs(n - nearest) < 1.e-9)
        n = nearest;

    return std::max(thetaMin, thetaMin + std::floor(n) * thetaStep);
}

void Ang_lDependent_TLvis(TString mode = "all", bool isLab = false)
{
    const TString out {TString::Format("./Outputs/TLvis/%s/", mode.Data())};
    gSystem->mkdir(out, true);
    // PrettyStyle(false);
    if(isLab)
        Angular::ToggleIsLab();

    ROOT::EnableImplicitMT();

    ROOT::RDataFrame df {"Final_Tree", TString::Format("./Outputs/TLvis/tree_ex_F_7Li_d_p_TLvis_%s_filtered.root", mode.Data()).Data()};
    // ROOT::RDataFrame df {"Final_Tree", "../../PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root"};
    auto def {df.Filter([](ActRoot::MergerData& m) { return m.fLight.IsFilled() == false; },
                        {"MergerData"})}; // only silicons
    // auto def {df.Filter(
    //     [](ActRoot::MergerData& m)
    //     { return (m.fLight.IsFilled() == false && std::abs(m.fPhiLight) < 162 && std::abs(m.fPhiLight) > 25); },
    //     {"MergerData"})};

    // Book histograms
    auto hEx {def.Histo1D(S2384Fit::Exdp_7Li, "Ex")};

    ROOT::RDF::RResultPtr<TH2D> hKin {};
    if(isLab)
        hKin =
            def.Histo2D({"hKin", "Lab;#theta_{Lab};E_{Lab} [MeV]", 300, 0, 120, 300, 0, 60}, "fThetaLight", "EVertex");
    else
        hKin = def.Histo2D({"hCM", "CM;#theta_{CM};E [MeV]", 300, 0, 120, 300, 0, 60}, "ThetaCM", "EVertex");

    // Init intervals
    double thetaMin = isLab ? 70.0 : 8;
    double thetaMax = isLab ? 80.0 : 40;
    double thetaStep = isLab ? 2.5 : 2.0;
    Angular::Intervals ivs {thetaMin, thetaMax, S2384Fit::Exdp_7Li, thetaStep, 2};
    if(isLab)
        def.Foreach([&](float thetalab, double ex) { ivs.Fill(thetalab, ex); }, {"fThetaLight", "Ex"});
    else
        def.Foreach([&](double thetacm, double ex) { ivs.Fill(thetacm, ex); }, {"ThetaCM", "Ex"});

    // Phase space
    ROOT::RDataFrame phase {"SimulationTTree", "../../Simulation/Outputs/7Li/test_rpCut/"
                                               "2H_1H_TRIUMF_Eex_0.000_nPS_1_pPS_0_L1_240rpCut_paralelization.root"};
    auto hPS {phase.Histo1D(S2384Fit::Exdp_7Li, "Eex", "weight")};
    hPS->SetNameTitle("hPS", "1n PS");
    phase.Foreach([&](double thetacm, double ex, double weight) { ivs.FillPS(0, thetacm, ex, weight); },
                  {"theta3CM", "Eex", "weight"});
    ivs.Draw();
    // Histogram of contamination
    ROOT::RDataFrame phase2 {"Final_Tree", "../../Macros/SimulationExp Comparison/Outputs/tree_ex_F_7Li_d_as_p.root"};
    auto hPS2 {phase2.Histo1D(S2384Fit::Exdp_7Li, "Ex_d_as_p")};
    hPS2->SetNameTitle("hPS2", "1n PS2");
    phase2.Foreach([&](double thetacm, double ex) { ivs.FillPS(1, thetacm, ex, 1); }, {"ThetaCM", "Ex_d_as_p"});
    ivs.TreatPS(0, 0.2);
    ivs.Draw();

    // Init fitter
    Angular::Fitter fitter {&ivs};
    fitter.SetAllowFreeMean(true);
    fitter.SetFreeMeanRange(0.15);
    fitter.SetAllowFreeAmp(true);
    fitter.Configure((out + "fit_lDependent.root").Data());
    double R {(std::pow(7, 1. / 3.) + std::pow(1, 1. / 3.)) * 1.25}; // interaction radius in fm, with r0 = 1.25 fm
    double mu {7 * 1. / (7 + 1) * 931.5};                            // reduced mass in MeV/c^2
    fitter.ApplyLambdaToModels(
        [mu, R](Fitters::Model& m)
        {
            m.SetNConvolutionPoints(4096);
            m.AddBWL(0, 1, 2.03262, mu, R);
            m.AddBWL(1, 0, 2.03262, mu, R);
            m.AddBWL(2, 1, 2.03262, mu, R);
            m.AddBWL(3, 1, 2.03262, mu, R);
            m.AddBWL(4, 0, 2.03262, mu, R);
            m.AddBWL(5, 2, 2.03262, mu, R);
            m.AddBWL(6, 2, 2.03262, mu, R);
            m.AddBWL(7, 2, 2.03262, mu, R);
            m.AddBWL(8, 1, 2.03262, mu, R);
            m.AddBWL(9, 1, 2.03262, mu, R);
            m.AddBWL(10, 1, 2.03262, mu, R);
        });
    fitter.Run();
    fitter.Draw();
    fitter.DrawCounts();

    // Interface
    Fitters::Interface inter;
    inter.Read((out + "interface_lDependent.root").Data());

    auto peaks {inter.GetKeys()};

    // Efficiency
    Interpolators::Efficiency eff;
    // for(const auto& peak : peaks)
    //{
    //     TString inputPath = isLab ? TString::Format("Inputs/effs/%s_7Li_dd_sil_lab.root", peak.c_str())
    //                                     : TString::Format("Inputs/effs/%s_7Li_dd_sil.root", peak.c_str());
    //     eff.Add(peak, inputPath.Data(), isLab ? "effLab" : "effCM");
    // }
    // eff.Add("g0", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_0_pPS_0_L1.root",
    //         isLab ? "effLab" : "effCM");
    // eff.Add("g0",
    //         "../../Simulation/Outputs/7Li/test_ang_straggling_L1/"
    //         "2H_1H_TRIUMF_Eex_0.000_nPS_0_pPS_0_L1_3-5AngStr_14pads.root",
    //         isLab ? "effLab" : "effCM");
    // eff.Add("g1",
    //         "../../Simulation/Outputs/7Li/test_ang_straggling_L1/"
    //         "2H_1H_TRIUMF_Eex_0.981_nPS_0_pPS_0_L1_3-5AngStr_14pads.root",
    //         isLab ? "effLab" : "effCM");
    eff.Add("g0",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_0.000_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("g1",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_0.981_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v0",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_2.255_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v1",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_2.700_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v2",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_3.210_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v3",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_4.100_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v4",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_4.600_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v5",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_5.400_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v6",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_6.100_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v7",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_6.530_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v8",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_7.100_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v9",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_8.000_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Add("v10",
            "../../Simulation/Outputs/7Li/"
            "2H_1H_TRIUMF_Eex_8.600_nPS_0_pPS_0_L1.root",
            isLab ? "effLab" : "effCM");
    eff.Scale(0.931);
    // Draw to check is fine
    eff.Draw();

    // Set experiment info
    PhysUtils::Experiment exp {"../../Fits/norm/7Li_norm_L1.dat"};
    // And compute differential xs!
    Angular::DifferentialXS xs {&ivs, &fitter, &eff, &exp};
    xs.DoFor(peaks);
    std::map<std::string, std::pair<double, double>> xsRanges {
        {"g0", {7, 15.5}},  {"g1", {11, 18.5}},    {"v0", {16, 22.5}},    {"v1", {15.5, 23}},
        {"v2", {18, 24.5}}, {"v3", {20.75, 26.5}}, {"v4", {22.5, 27.75}}, {"v5", {24.5, 31.25}},
        {"v6", {25, 32}},   {"v7", {25, 32.75}},   {"v8", {22.75, 34.5}}, {"v9", {22.75, 35}}};
    for(const auto& [peak, range] : xsRanges)
    {
        double minX {std::max(range.first, thetaMin)};
        double maxX {std::min(range.second, thetaMax)};

        double trimMin {AlignMin(minX, thetaMin, thetaMax, thetaStep)};
        double trimMax {AlignMax(maxX, thetaMin, thetaMax, thetaStep)};
        xs.TrimX(peak, trimMax, false);
        xs.TrimX(peak, trimMin, true);
    }
    // xs.TrimX("g0", 15.5, false);
    // xs.TrimX("g0", 7, true); // maybe 6.5 is fine but 8 is safer
    // xs.TrimX("g1", 18.5, false);
    // xs.TrimX("g1", 11, true);
    // xs.TrimX("v0", 22.5, false);
    // xs.TrimX("v0", 16, true);
    // xs.TrimX("v1", 23, false);
    // xs.TrimX("v1", 15.5, true);
    // xs.TrimX("v2", 24.5, false);
    // xs.TrimX("v2", 18, true);
    // xs.TrimX("v3", 26.5, false);
    // xs.TrimX("v3", 20.75, true);
    // xs.TrimX("v4", 27.75, false);
    // xs.TrimX("v4", 22.5, true);
    // xs.TrimX("v5", 31.25, false);
    // xs.TrimX("v5", 24.5, true);
    // xs.TrimX("v6", 32, false);
    // xs.TrimX("v6", 25, true);
    // xs.TrimX("v7", 32.75, false);
    // xs.TrimX("v7", 25, true);
    // xs.TrimX("v8", 34.5, false);
    // xs.TrimX("v8", 22.75, true);
    // xs.TrimX("v9", 35, false);
    // xs.TrimX("v9", 22.75, true);
    if(!isLab)
        xs.Write(out.Data(), "xs_lDependent");

    // Plot
    Angular::Comparator comp {"g.s", xs.Get("g0")};
    comp.Add("DA1p-Delaroche", "../../Fits/7Li_dp_testL1/Inputs/gs_DA1pcorr_Delaroche/21.g0");
    comp.Add("ADWA", "../../Fits/7Li_dp/Inputs/gs_ADWA/fort.202");
    comp.Add("ADWA DWUCK", "../../Fits/FranckCalculations/DWUCK4_personal_calculations/good_calculations/gs/xs_dw4.n");
    Angular::Comparator comp1 {"1st Ex", xs.Get("g1")};
    comp1.Add("DA1p-Delaroche", "../../Fits/7Li_dp_testL1/Inputs/g1_DA1pcorr_Delaroche/21.g1");
    comp1.Add("ADWA", "../../Fits/7Li_dp/Inputs/gs_ADWA/fort.203");
    comp1.Add("ADWA DWUCK", "../../Fits/FranckCalculations/DWUCK4_personal_calculations/good_calculations/g1/xs_dw4.n");
    Angular::Comparator comp2 {"2nd Ex", xs.Get("v0")};
    comp2.Add("ADWA", "../../Fits/7Li_dp/Inputs/gs_ADWA/fort.204");
    comp2.Add("ADWA DWUCK", "../../Fits/FranckCalculations/DWUCK4_personal_calculations/good_calculations/v0/xs_dw4.n");
    Angular::Comparator comp3 {"3rd Ex", xs.Get("v1")};
    comp3.Add("ADWA DWUCK", "../../Fits/FranckCalculations/DWUCK4_personal_calculations/good_calculations/v1/xs_dw4.n");
    // Plot
    if(isLab)
    {
        ActPhysics::Kinematics kin {"7Li(d,d)@51"};
        for(const auto& peak : peaks)
        {
            auto theo {comp.GetTheoGraphs()};
            for(const auto& [name, gtheo] : theo)
            {
                auto trans {kin.TransfromCMCrossSectionToLab(gtheo)};
                comp.Replace(name, (TGraphErrors*)trans->Clone());
                delete trans;
            }
        }
    }
    comp.Fit();
    comp.Draw("", true);
    comp.DrawTheo();
    comp1.Fit();
    comp1.Draw("", true);
    comp1.DrawTheo();
    comp2.Fit();
    comp2.Draw("", true);
    comp2.DrawTheo();
    comp3.Fit();
    comp3.Draw("", true);
    comp3.DrawTheo();
    auto* c0 {new TCanvas {"c0", "(d,d) canvas"}};
    c0->DivideSquare(2);
    c0->cd(1);
    hEx->DrawClone();
    c0->cd(2);
    hKin->DrawClone("colz");

    double chi2Intervals {};
    for(const auto& result : fitter.GetTFitResults())
    {
        // Process fit results
        chi2Intervals += result.Chi2();
    }
    std::cout << "Total chi2: " << chi2Intervals / fitter.GetTFitResult(0).Ndf() << "\n";
}
