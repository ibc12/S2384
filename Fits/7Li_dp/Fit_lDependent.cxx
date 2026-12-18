#include "ActMergerData.h"

#include "ROOT/RDataFrame.hxx"

#include "TROOT.h"

#include "FitInterface.h"
#include "FitModel.h"
#include "FitRunner.h"
#include "FitUtils.h"
#include "Interpolators.h"

#include <cmath>
#include <string>
#include <vector>

#include "../../PrettyStyle.C"
#include "../Histos.h"
void Fit_lDependent()
{
    // PrettyStyle(false, false);
    ROOT::EnableImplicitMT();

    // Analysis
    ROOT::RDataFrame df {"Final_Tree", "../../PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root"};
    auto def {df.Filter([](ActRoot::MergerData& m) { return m.fLight.IsFilled() == true; }, {"MergerData"})};
    // auto def {df.Filter([](ActRoot::MergerData& m) { return (m.fLight.IsFilled() && m.fHeavy.GetNLayers() == 2) ==
    // true; }, {"MergerData"})};
    auto hEx {def.Histo1D(S2384Fit::Exdp_7Li, "Ex")};
    // Phase space
    ROOT::RDataFrame phase {"SimulationTTree", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_1_pPS_0.root"};
    auto hPS {phase.Histo1D(S2384Fit::Exdp_7Li, "Eex_side", "weight")};
    // auto hPS {phase.Histo1D(S2384Fit::Exdp_7Li, "EexGateHeavy_side", "weight")};
    hPS->SetNameTitle("hPS", "1n PS");
    // ROOT::RDataFrame phase2 {"SimulationTTree",
    // "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.478_nPS_1_pPS_0.root"}; auto hPS2
    // {phase.Histo1D(S2384Fit::Exdp_7Li, "Eex_side", "weight")}; hPS2->SetNameTitle("hPS2", "1n PS2");
    TStopwatch sw;
    sw.Start();
    hPS->GetEntries();
    std::cout << "hPS loop: " << sw.RealTime() << " s\n";
    sw.Start();
    hEx->GetEntries();
    std::cout << "hEx loop: " << sw.RealTime() << " s\n";

    // Sigmas
    Interpolators::Sigmas sigmas;
    sigmas.Read("../../Simulation/Outputs/7Li/sigmas_7Li_2H_1H.root");
    // sigmas.Read("../../Simulation/Outputs/7Li/test_ang_straggling/sigmas_7Li_2H_1H_1-4AngStr.root");

    // Interface to fit
    Fitters::Interface inter;
    double sigma {0.135}; // common init sigma for all
    double gamma {0.05};  // common init gamma for all voigts
    inter.AddState("g0", {200, 0, sigma});
    inter.AddState("g1", {0, 0.98, sigma});
    inter.AddState("v0", {60, 2.2, sigma, 0.0323}); // 32.3 keV Gamma previosly meassured
    inter.AddState("v1", {5, 2.85, sigma, 0.5});
    inter.AddState("v2", {20, 3.3, sigma, 1});
    inter.AddState("v3", {15, 3.9, sigma, 0.65});
    inter.AddState("v4", {15, 4.6, sigma, 0.65});
    inter.AddState("v5", {15, 5.2, sigma, 0.65});
    inter.AddState("v6", {15, 5.7, sigma, 1});
    inter.AddState("v7", {10, 6.3, sigma, 0.035});
    inter.AddState("v8", {5, 7., sigma, 0.4});
    inter.AddState("v9", {5, 7.6, sigma, 0.4});
    inter.AddState("ps0", {0.0005});
    // inter.AddState("ps1", {1e-6});
    inter.EndAddingStates();
    inter.EvalSigma(sigmas.GetGraph());
    inter.SetFixAll(2, true); // fix all sigmas
    // inter.SetBoundsAll(2, {0.01,0.3}); // sigma bounds
    // inter.SetFix("v1", 3, true); // fix gamma of v0 to 1 (previous results)
    // inter.SetFixAll(3, true); // fix all gammas
    // inter.SetBoundsAll(2, {0.05, 0.3}); // sigma bounds
    // inter.SetBounds("g0", 0, {2, 200});
    // inter.SetBounds("g1", 0, {2, 100});
    // inter.SetBounds("g2", 0, {2, 100});
    // inter.SetBounds("v0", 0, {20, 30});
    // inter.SetFix("ps0", 0, true);
    inter.SetBounds("v0", 3, {0.005, 0.1}); // gamma bounds
    inter.SetFix("v0", 3, true);
    inter.SetBounds("v1", 3, {0.1, 2});
    inter.SetBounds("v2", 3, {0.5, 1.5}); // gamma bounds
    inter.SetBounds("v3", 3, {0.001, 1});
    inter.SetBounds("v3", 0, {3, 10000});
    inter.SetBounds("v4", 3, {0.1, 1.5});
    inter.SetBounds("v5", 3, {0.03, 1});
    inter.SetBounds("v6", 3, {0.01, 1});
    inter.SetBounds("v7", 3, {0.003, 0.1});
    inter.SetBounds("v8", 3, {0.1, 0.8});
    inter.SetBounds("v8", 0, {3, 1000});
    inter.SetBounds("v9", 0, {2, 1000});
    inter.SetBounds("v9", 3, {0.1, 0.8});
    inter.SetOffsetMeanBounds(0.25);
    // inter.SetBounds("v7", 3, {0.1, 0.8});

    // Save to be used later
    inter.Write("./Outputs/interface_lDependent.root");

    // Fitting range
    double exmin {-1};
    double exmax {10};

    // Model
    Fitters::Model model {inter.GetNGauss(), inter.GetNVoigt(), {*hPS}};
    // Fitters::Model model {inter.GetNGauss(), inter.GetNVoigt(), {*hPS, *hPS2}};
    double R {(std::pow(7, 1. / 3.) + std::pow(1, 1. / 3.)) * 1.25}; // interaction radius in fm, with r0 = 1.25 fm
    double mu {7 * 1. / (7 + 1) * 931.5};                            // reduced mass in MeV/c^2
    model.AddBWL(0, 1, 2.03262 - 0.07, mu, R);
    model.AddBWL(1, 0, 2.03262, mu, R);
    model.AddBWL(2, 1, 2.03262, mu, R);
    model.AddBWL(3, 1, 2.03262, mu, R);
    model.AddBWL(4, 0, 2.03262, mu, R);
    model.AddBWL(5, 2, 2.03262, mu, R);
    model.AddBWL(6, 2, 2.03262, mu, R);
    model.AddBWL(7, 2, 2.03262, mu, R);
    model.AddBWL(8, 1, 2.03262, mu, R);
    model.AddBWL(9, 1, 2.03262, mu, R);
    model.SetNConvolutionPoints(4086); // or 8192

    // Fitters::ToggleIsLogL();

    // Run!
    Fitters::RunFit(hEx.GetPtr(), exmin, exmax, model, inter.GetInitial(), inter.GetBounds(), inter.GetFixed(),
                    ("./Outputs/fit_lDependent.root"), "7Li(d,p) fit",
                    {{"g0", "g.s"}, {"g1", "1st ex"}, {"g2", "2nd ex"}, {"v0", "3rd ex"}, {"ps0", "1-n phase"}}, false);
}
