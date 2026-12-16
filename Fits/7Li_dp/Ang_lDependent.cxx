#include "ActMergerData.h"

#include "ROOT/RDataFrame.hxx"

#include "TCanvas.h"
#include "TColor.h"
#include "TROOT.h"
#include "TString.h"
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
#include "../Histos.h"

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

void Ang_lDependent(bool isLab = false)
{
    // PrettyStyle(false);
    if(isLab)
        Angular::ToggleIsLab();

    ROOT::EnableImplicitMT();

    ROOT::RDataFrame df {"Final_Tree", "../../PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root"};
    auto def {df.Filter([](ActRoot::MergerData& m) { return m.fLight.IsFilled() == true; },
                        {"MergerData"})}; // only silicons, == false is for L1 events
    // auto def {df.Filter([](ActRoot::MergerData& m)
    //                     { return m.fLight.IsFilled() == true && m.fHeavy.GetNLayers() == 2; },
    //                     {"MergerData"})}; // only silicons, == false is for L1 events
    ROOT::RDataFrame phase {"SimulationTTree", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_1_pPS_0.root"};
    // Book histograms
    auto hEx {def.Histo1D(S2384Fit::Exdp_7Li, "Ex")};
    auto hCM {def.Histo2D({"hCM", "CM;#theta_{CM};E [MeV]", 300, 0, 120, 300, 0, 60}, "ThetaCM", "EVertex")};

    // Init intervals
    double thetaMin {15};
    double thetaMax {100}; // It was 80
    double thetaStep {7.5};
    Angular::Intervals ivs {thetaMin, thetaMax, S2384Fit::Exdp_7Li, thetaStep, 1};
    def.Foreach([&](double thetacm, double ex) { ivs.Fill(thetacm, ex); }, {"ThetaCM", "Ex"});
    phase.Foreach([&](double thetacm, double ex, double weight) { ivs.FillPS(0, thetacm, ex, weight); },
                  {"theta3CM", "Eex_side", "weight"});
    // phase.Foreach([&](double thetacm, double ex, double weight) { ivs.FillPS(0, thetacm, ex, weight); },
    //               {"theta3CM", "EexGateHeavy_side", "weight"});
    ivs.TreatPS(0, 0.2);
    ivs.Draw();
    // Init fitter
    Angular::Fitter fitter {&ivs};
    fitter.SetAllowFreeMean(true);
    fitter.SetFreeMeanRange(0.15);
    fitter.SetAllowFreeAmp(true);
    fitter.Configure("./Outputs/fit_lDependent.root");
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
        });
    fitter.Run();
    fitter.Draw();
    fitter.DrawCounts();

    // Interface
    Fitters::Interface inter;
    inter.Read("./Outputs/interface_lDependent.root");
    auto peaks {inter.GetKeys()};

    // Efficiency
    Interpolators::Efficiency eff;
    eff.Add("g0", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("g1", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.981_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v0", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_2.255_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v1", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_2.700_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v2", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_3.210_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v3", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_4.100_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v4", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_5.400_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v5", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_6.100_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v6", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_6.530_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v7", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_7.100_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v8", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_8.000_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    eff.Add("v9", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_4.600_nPS_0_pPS_0.root",
            isLab ? "effLabside" : "effCMside");
    // Scale the efficiencies
    eff.Scale(0.946);

    // eff.Add("ps0", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_1_pPS_0.root", isLab ? "effLab" :
    // "effCM");
    //  eff.Add("g1", "./Inputs/effs/g1_7Li_dp_sil.root", "effCM");
    //   Draw to check is fine
    eff.Draw();

    // Set experiment info
    PhysUtils::Experiment exp {"../norm/7Li_norm.dat"};
    // And compute differential xs!
    Angular::DifferentialXS xs {&ivs, &fitter, &eff, &exp};
    std::map<std::string, std::pair<double, double>> xsRanges {
        {"g0", {29, 64}},   {"g1", {28.5, 67.5}}, {"v0", {33.5, 72.5}}, {"v1", {36, 77.6}},
        {"v2", {35.5, 78}}, {"v3", {37.75, 83}},  {"v4", {41, 94}},     {"v5", {43, 97}},
        {"v6", {44, 98}},   {"v7", {45.75, 94}},  {"v8", {46, 86}},     {"v9", {40, 86}}};
    xs.DoFor(peaks);
    // Check if any range, thetaMin + N*thetaStep, the min or max of the range is outside the interval, if so, trim to
    // the interval
    for(const auto& [peak, range] : xsRanges)
    {
        double minX {std::max(range.first, thetaMin)};
        double maxX {std::min(range.second, thetaMax)};

        double trimMin {AlignMin(minX, thetaMin, thetaMax, thetaStep)};
        double trimMax {AlignMax(maxX, thetaMin, thetaMax, thetaStep)};
        xs.TrimX(peak, trimMax, false);
        xs.TrimX(peak, trimMin, true);
    }
    // xs.TrimX("g0", 64, false);
    // xs.TrimX("g0", 29, true); // maybe 6.5 is fine but 8 is safer
    // xs.TrimX("g1", 67.5, false);
    // xs.TrimX("g1", 28.5, true);
    // xs.TrimX("v0", 72.5, false);
    // xs.TrimX("v0", 33.5, true);
    // xs.TrimX("v1", 77.6, false);
    // xs.TrimX("v1", 36, true);
    // xs.TrimX("v2", 78, false);
    // xs.TrimX("v2", 35.5, true);
    // xs.TrimX("v3", 83, false);
    // xs.TrimX("v3", 37.75, true);
    // xs.TrimX("v4", 94, false);
    // xs.TrimX("v4", 41, true);
    // xs.TrimX("v5", 97, false);
    // xs.TrimX("v5", 43, true);
    // xs.TrimX("v6", 98, false);
    // xs.TrimX("v6", 44, true);
    // xs.TrimX("v7", 94, false);
    // xs.TrimX("v7", 45.75, true);
    // xs.TrimX("v8", 86, false);
    // xs.TrimX("v8", 46, true);
    // xs.TrimX("v9", 86, false);
    // xs.TrimX("v9", 40, true);
    xs.Write("./Outputs/", "xs_lDependent");

    // Plot
    // Comparators!
    for(const auto& peak : peaks)
        inter.AddAngularDistribution(peak, xs.Get(peak));
    inter.ReadCompConfig("./comps.conf");
    inter.FillComp();
    inter.FitComp();

    // Angular::Comparator comp {"g.s", xs.Get("g0")};
    // comp.Add("ADWA", "./Inputs/gs_ADWA/fort.202");
    // comp.Add("ADWA corrected front version", "./Inputs/gs_ADWA_newFront/fort.202");
    // // // comp.Add("ADWA twofnr", "./Inputs/gs_ADWA/21.gs");
    // // // comp.Add("ADWA finite range", "./Inputs/gs_ADWA_FiniteRange/fort.202");
    // // // comp.Add("DA1p-Delaroche", "./Inputs/gs_DA1p_Delaroche/21.g0");
    // // // comp.Add("Daehnik-Delaroche", "./Inputs/gs_Daehnik_Delaroche/21.g0");
    // // // comp.Add("DA1pcorr-Delaroche", "./Inputs/gs_DA1pcorr_Delaroche/21.g0");
    // // // comp.Add("DA1pcorr-Delaroche tweakPar", "./Inputs/gs_DA1pcorr_Delaroche_tweakPar/21.g0");
    // // // comp.Add("DA1pcorr-JLMmicroscopic (fermi)", "./Inputs/gs_DA1pcorr_JLMmicroscopic/21.g0");
    // // // comp.Add("DA1pcorr-JLMmicroscopic (oscillator)", "./Inputs/gs_DA1pcorr_JLMmicroscopic_other/21.g0");
    // // // comp.Add("DA1pcorr-Perey", "./Inputs/gs_DA1pcorr_Perey/21.g0");
    // // // comp.Add("DA1pcorr-CH89", "./Inputs/gs_DA1pcorr_CH89/21.g0");
    // // // comp.Add("DA1pcorr-Becheti", "./Inputs/gs_DA1pcorr_Bechetti/21.g0");
    // // // comp.Add("DA1pcorr-Menet", "./Inputs/gs_DA1pcorr_Menet/21.g0");
    // Angular::Comparator comp1 {"1st Ex", xs.Get("g1")};
    // // // comp1.Add("Daehnik-Delaroche 1st Ex", "./Inputs/g1_Daehnik_Delaroche/21.g1");
    // // comp1.Add("DA1pcorr-Delaroche 1st Ex", "./Inputs/g1_DA1pcorr_Delaroche/21.g1");
    // // comp1.Add("ADWA 1st Ex", "./Inputs/gs_ADWA/fort.203");
    // comp1.Add("ADWA 1st corrected front version", "./Inputs/gs_ADWA_newFront/fort.203");
    // Angular::Comparator comp2 {"2nd Ex", xs.Get("v0")};
    // // comp2.Add("Daehnik-Delaroche 2nd Ex", "./Inputs/g2_Daehnik_Delaroche/21.g2");
    // // comp2.Add("DA1pcorr-Delaroche 2nd Ex", "./Inputs/g2_DA1pcorr_Delaroche/21.g2");
    // comp2.Add("ADWA 2nd Ex - bound 200keV", "./Inputs/gs_ADWA/fort.204");
    // comp2.Add("ADWA 2nd Ex - bound 200keV corrected front version", "./Inputs/gs_ADWA_newFront/fort.205");
    // comp2.Add("ADWA 2nd Ex - bound 100keV", "./Inputs/gs_ADWA/fort.205");
    // comp2.Add("ADWA 2nd Ex - bound 100keV corrected front version", "./Inputs/gs_ADWA_newFront/fort.205");
    // comp2.Add("ADWA 2nd Ex - unbound", "./Inputs/gs_ADWA/fort.206");
    // comp2.Add("ADWA 2nd Ex - unbound corrected front version", "./Inputs/gs_ADWA_newFront/fort.206");
    // Angular::Comparator comp3 {"3rd Ex", xs.Get("v1")};
    // comp3.Add("ADWA weak bound 1+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.202");
    // comp3.Add("ADWA weak bound 2+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.203");
    // comp3.Add("ADWA weak bound 4-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.204");
    // comp3.Add("ADWA weak bound 0+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.205");
    // comp3.Add("ADWA weak bound 1-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.206");
    // Angular::Comparator comp4 {"4th Ex", xs.Get("v2")};
    // comp4.Add("ADWA weak bound 1+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.202");
    // comp4.Add("ADWA weak bound 2+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.203");
    // comp4.Add("ADWA weak bound 4-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.204");
    // comp4.Add("ADWA weak bound 0+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.205");
    // comp4.Add("ADWA weak bound 1-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.206");
    // Angular::Comparator comp5 {"5th Ex", xs.Get("v3")};
    // comp5.Add("ADWA weak bound 1+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.202");
    // comp5.Add("ADWA weak bound 2+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.203");
    // comp5.Add("ADWA weak bound 4-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.204");
    // comp5.Add("ADWA weak bound 0+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.205");
    // comp5.Add("ADWA weak bound 1-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.206");
    // Angular::Comparator comp6 {"6th Ex", xs.Get("v4")};
    // comp6.Add("ADWA weak bound 1+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.202");
    // comp6.Add("ADWA weak bound 2+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.203");
    // comp6.Add("ADWA weak bound 4-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.204");
    // comp6.Add("ADWA weak bound 0+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.205");
    // comp6.Add("ADWA weak bound 1-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.206");
    // Angular::Comparator comp7 {"7th Ex", xs.Get("v5")};
    // comp7.Add("ADWA weak bound 1+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.202");
    // comp7.Add("ADWA weak bound 2+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.203");
    // comp7.Add("ADWA weak bound 4-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.204");
    // comp7.Add("ADWA weak bound 0+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.205");
    // comp7.Add("ADWA weak bound 1-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.206");
    // Angular::Comparator comp8 {"8th Ex", xs.Get("v6")};
    // comp8.Add("ADWA weak bound 1+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.202");
    // comp8.Add("ADWA weak bound 2+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.203");
    // comp8.Add("ADWA weak bound 4-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.204");
    // comp8.Add("ADWA weak bound 0+",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.205");
    // comp8.Add("ADWA weak bound 1-",
    //           "../../../Charlas/Ganil Colloque 2026/lineas teoricas dp weakly bound/gs_ADWA_unbound/fort.206");
    //
    //
    // comp.Draw("gs", true);
    // comp.Fit();
    // comp.Draw("gs", true);
    // // comp.DrawTheo();
    // comp1.Fit();
    // comp1.Draw("1st", true);
    // // comp1.DrawTheo();
    // comp2.Fit();
    // comp2.Draw("2nd", true);
    // comp2.DrawTheo();
    // comp3.Fit();
    // comp3.Draw("3rd", true);
    // comp3.DrawTheo();
    // comp4.Fit();
    // comp4.Draw("4th", true);
    // comp5.Fit();
    // comp5.Draw("5th", true);
    // comp6.Fit();
    // comp6.Draw("6th", true);
    // comp7.Fit();
    // comp7.Draw("7th", true);
    // comp8.Fit();
    // comp8.Draw("8th", true);

    auto* c0 {new TCanvas {"c0", "(d,p) canvas"}};
    c0->DivideSquare(2);
    c0->cd(1);
    hEx->DrawClone();
    c0->cd(2);
    hCM->DrawClone("colz");

    double chi2Intervals {};
    for(const auto& result : fitter.GetTFitResults())
    {
        // Process fit results
        chi2Intervals += result.Chi2();
    }
    std::cout << "Total chi2: " << chi2Intervals / fitter.GetTFitResult(0).Ndf() << "\n";
}
