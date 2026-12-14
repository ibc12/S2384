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
    PrettyStyle(false, false);
    ROOT::EnableImplicitMT();

    // Analysis
    ROOT::RDataFrame df {"Final_Tree", "../../PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root"};
    auto def {df.Filter([](ActRoot::MergerData& m) { return m.fLight.IsFilled() == true; }, {"MergerData"})};
    // auto def {df.Filter([](ActRoot::MergerData& m) { return (m.fLight.IsFilled() && m.fHeavy.GetNLayers() == 2) ==
    // true; }, {"MergerData"})}; Ex
    auto hEx {def.Histo1D(S2384Fit::Exdp_7Li, "Ex")};
    // Phase space
    ROOT::RDataFrame phase {"SimulationTTree", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_1_pPS_0.root"};
    auto hPS {phase.Histo1D(S2384Fit::Exdp_7Li, "Eex_side", "weight")};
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
    // sigmas.Read("../../Simulation/Outputs/7Li/sigmas_7Li_2H_1H.root");
    // sigmas.Read("../../Simulation/Outputs/7Li/test_ang_straggling/sigmas_7Li_2H_1H_1-25AngStr.root");
    // sigmas.Read("../../Simulation/Outputs/7Li/test_ang_straggling/sigmas_7Li_2H_1H_1-3AngStr.root");
    // sigmas.Read("../../Simulation/Outputs/7Li/test_ang_straggling/sigmas_7Li_2H_1H_1-35AngStr.root");
    sigmas.Read("../../Simulation/Outputs/7Li/test_ang_straggling/sigmas_7Li_2H_1H_1-4AngStr.root");
    // sigmas.Read("../../Simulation/Outputs/7Li/test_ang_straggling/sigmas_7Li_2H_1H_1-45AngStr.root");
    // sigmas.Read("../../Simulation/Outputs/7Li/test_ang_straggling/sigmas_7Li_2H_1H_1-5AngStr.root");

    // Interface to fit
    Fitters::Interface inter;
    double sigma {0.135}; // common init sigma for all
    double gamma {0.05};  // common init gamma for all voigts
    inter.AddState("g0", {200, 0, sigma});
    inter.AddState("g1", {0, 0.98, sigma});
    inter.AddState("v0", {60, 2.2, sigma, 0.01});
    inter.AddState("v1", {5, 2.85, sigma, 0.4});
    inter.AddState("v2", {20, 3.3, sigma, 1});
    inter.AddState("v3", {15, 3.9, sigma, 0.65});
    inter.AddState("v9", {15, 4.7, sigma, 0.65});
    inter.AddState("v4", {15, 5.2, sigma, 0.65});
    inter.AddState("v5", {15, 5.7, sigma, 1});
    inter.AddState("v6", {10, 6.3, sigma, 0.035});
    inter.AddState("v7", {5, 7., sigma, 0.4});
    inter.AddState("v8", {5, 7.6, sigma, 0.4});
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
    inter.SetBounds("v1", 3, {0.001, 0.1});
    inter.SetBounds("v2", 3, {0.5, 1.5}); // gamma bounds
    inter.SetBounds("v3", 3, {0.001, 1});
    inter.SetBounds("v9", 3, {0.001, 1});
    inter.SetBounds("v4", 3, {0.03, 1});
    inter.SetBounds("v5", 3, {0.01, 1});
    inter.SetBounds("v6", 3, {0.03, 1.3});
    inter.SetBounds("v7", 3, {0.1, 0.8});
    inter.SetBounds("v7", 0, {1, 1000});
    inter.SetBounds("v8", 3, {0.001, 0.8});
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
    model.AddBWL(0, 1, 2.03262, mu, R);
    model.AddBWL(1, 2, 2.03262, mu, R);
    model.AddBWL(2, 1, 2.03262, mu, R);
    model.AddBWL(3, 1, 2.03262, mu, R);
    model.AddBWL(4, 2, 2.03262, mu, R);
    model.AddBWL(5, 2, 2.03262, mu, R);
    model.AddBWL(6, 2, 2.03262, mu, R);
    model.AddBWL(7, 1, 2.03262, mu, R);
    model.AddBWL(8, 1, 2.03262, mu, R);
    model.AddBWL(9, 1, 2.03262, mu, R);
    model.SetNConvolutionPoints(4096);

    // Fitters::ToggleIsLogL();

    // Run!
    Fitters::RunFit(hEx.GetPtr(), exmin, exmax, model, inter.GetInitial(), inter.GetBounds(), inter.GetFixed(),
                    ("./Outputs/fit_lDependent.root"), "7Li(d,p) fit",
                    {{"g0", "g.s"}, {"g1", "1st ex"}, {"g2", "2nd ex"}, {"v0", "3rd ex"}, {"ps0", "1-n phase"}}, false);

    // auto* conv {model.GetConvObjs().at(0).get()};
    // double sum {}, max {}, h {(exmax - exmin) / 20000.};
    // for(double x = exmin; x < exmax; x += h)
    // {
    //     double y {(*conv)(&x, nullptr)};
    //     sum += y * h;
    //     max = std::max(max, y);
    // }
    // std::cout << "area = " << sum << "  max = " << max << '\n';

    std::cout << "Done!" << std::endl;
    std::cout << "Other checks: " << std::endl;

    // Después de Fitters::RunFit(...)
    auto fres {std::make_unique<TFile>("./Outputs/fit_lDependent.root")};
    auto* res {fres->Get<TFitResult>("FitResult")};
    const double* par {res->Parameters().data()};

    // Crea los objetos de convolución del propio `model` con los parámetros del ajuste
    model.TriggerConvolution(par, exmin, exmax);

    auto idx = [&](const char* name, int p) { return model.GetIdxFromLabel(name, p); };
    double amp {par[idx("v0", 0)]};
    double mean {par[idx("v0", 1)]};
    double sig {par[idx("v0", 2)]};
    double G0 {par[idx("v0", 3)]};
    std::cout << "amp=" << amp << " mean=" << mean << " sigma=" << sig << " Gamma0=" << G0 << '\n';

    // (a) Anchura en la resonancia y P(mean) = Gamma(mean) / Gamma0
    auto* bw {model.GetBWs().at(0).get()};
    bw->SetParameters(mean, G0);
    double gRes {2. / (TMath::Pi() * bw->Eval(mean))};
    std::cout << "Gamma(mean)=" << gRes << " MeV   P(mean)=" << gRes / G0 << '\n';

    // (b) Área y máximo de la convolución, y altura resultante de v0 en cuentas/bin
    auto* conv {model.GetConvObjs().at(0).get()};
    double sum {}, max {}, h {(exmax - exmin) / 20000.};
    for(double x = exmin; x < exmax; x += h)
    {
        double y {(*conv)(&x, nullptr)};
        sum += y * h;
        max = std::max(max, y);
    }
    std::cout << "area=" << sum << "  max=" << max << "  amp*max=" << amp * max << " cuentas/bin\n";
}
