// =============================================================================
// Step3c_FixedSigmaCentroids.cxx
// -----------------------------------------------------------------------------
// Same spectra as Step3_ExComparison (selections x range estimators, step2_fits.root), but fitted
// with the global model of Fits/7Li_dp_testL1/Fit_lDependent.cxx: 13 states (g0, g1 gaussians; v0-v10
// Voigt with l-dependent BW width), 2 phase spaces (1n PS and d-as-p), SIGMAS FIXED to the simulation
// (sigmas_7Li_2H_1H_L1.root evaluated at each state), same bounds, binning and range [-1, 10] MeV.
// If the covariance matrix of a fit is not valid (continuum parameters at their bounds), the centroid error is
// estimated as sigma_fixed/sqrt(N), N = counts within mean +- 2 sigma (flag "!!" on screen, "cov-BAD" in the txt).
// Output: centroids (and amplitudes) of every state for each selection/estimator
//   ./Outputs/step3c_centroids.txt, ./Outputs/step3c/<sel>_<est>.root (FitRunner output), step3c_centroids.png
// Usage: root -l -b -q Step3c_FixedSigmaCentroids.cxx
// =============================================================================
#include "ROOT/RDataFrame.hxx"

#include "TCanvas.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TROOT.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include "FitInterface.h"
#include "FitModel.h"
#include "FitRunner.h"
#include "FitUtils.h"
#include "Interpolators.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "../../Fits/Histos.h"
#include "../../PrettyStyle.C"

// interface identical to Fit_lDependent.cxx
using Seed = std::map<std::string, std::map<std::string, double>>; // state -> {Amp, Mean, Lg}
Fitters::Interface MakeInterface(TGraphErrors* gsig, const Seed* seed = nullptr, double scale = 1)
{
    Fitters::Interface inter;
    double sigma_g0 {0.1378};
    double sigma_g1 {0.167294};
    double sigma {0.1};
    inter.AddState("g0", {240, 0, sigma_g0});
    inter.AddState("g1", {30, 0.981, sigma_g1});
    inter.AddState("v0", {60, 2.2, sigma, 0.1});
    inter.AddState("v1", {5, 2.9, sigma, 0.01});
    inter.AddState("v2", {20, 3.4, sigma, 1});
    inter.AddState("v3", {15, 3.8, sigma, 0.65});
    inter.AddState("v4", {15, 4.7, sigma, 0.65});
    inter.AddState("v5", {15, 5.2, sigma, 1});
    inter.AddState("v6", {10, 5.7, sigma, 0.035});
    inter.AddState("v7", {5, 6.3, sigma, 0.4});
    inter.AddState("v8", {5, 7.3, sigma, 0.4});
    inter.AddState("v9", {5, 7.9, sigma, 0.4});
    inter.AddState("v10", {5, 8.6, sigma, 0.4});
    inter.AddState("ps0", {0.005});
    inter.AddState("ps1", {0.005});
    inter.EndAddingStates();
    inter.EvalSigma(gsig);
    inter.SetFixAll(2, true); // fix all sigmas
    inter.SetBounds("v0", 3, {0.005, 0.1});
    inter.SetBounds("v1", 0, {5, 1000});
    inter.SetBounds("v1", 3, {0.1, 2});
    inter.SetBounds("v2", 3, {0.5, 1.5});
    inter.SetBounds("v3", 3, {0.001, 1});
    inter.SetBounds("v4", 3, {0.1, 1.5});
    inter.SetBounds("v5", 3, {0.03, 1});
    inter.SetBounds("v6", 3, {0.01, 0.1});
    inter.SetBounds("v7", 3, {0.003, 0.1});
    inter.SetBounds("v8", 3, {0.1, 0.8});
    inter.SetBounds("v9", 3, {0.1, 0.8});
    inter.SetBounds("v10", 3, {0.1, 0.8});
    inter.SetOffsetMeanBounds(0.3);
    // smaller selections: start from the result of the full p cut (S0) with the same estimator, amplitudes scaled by
    // N_sel/N_S0 (bounds and fixed sigmas unchanged)
    if(seed)
        for(auto& [k, v] : *seed)
        {
            if(v.count("Amp"))
                inter.SetInitial(k, 0, v.at("Amp") * scale);
            if(v.count("Mean"))
                inter.SetInitial(k, 1, v.at("Mean"));
            if(v.count("Lg"))
                inter.SetInitial(k, 3, v.at("Lg"));
        }
    return inter;
}

void Step3c_FixedSigmaCentroids()
{
    PrettyStyle(false, true);
    gROOT->SetBatch(true);
    gSystem->mkdir("./Outputs/step3c", true);

    // phase spaces (as Fit_lDependent)
    ROOT::RDataFrame phase {"SimulationTTree", "../../Simulation/Outputs/7Li/test_rpCut/"
                                               "2H_1H_TRIUMF_Eex_0.000_nPS_1_pPS_0_L1_240rpCut_paralelization.root"};
    auto hPS {phase.Histo1D(S2384Fit::Exdp_7Li, "Eex", "weight")};
    hPS->SetNameTitle("hPS", "1n PS");
    ROOT::RDataFrame phase2 {"Final_Tree", "../../Macros/SimulationExp Comparison/Outputs/tree_ex_F_7Li_d_as_p.root"};
    auto hPS2 {phase2.Histo1D(S2384Fit::Exdp_7Li, "Ex_d_as_p")};
    hPS2->SetNameTitle("hPS2", "1n PS2");
    Interpolators::Sigmas sigmas;
    sigmas.Read("../../Simulation/Outputs/7Li/sigmas_7Li_2H_1H_L1.root", "gsigmas");

    // selections and estimators of Step3
    struct Est
    {
        std::string var, label;
        int color;
    };
    std::vector<Est> ests {{"exTL", "TL", kBlack},
                           {"exRBragg", "ActRoot max/5", kGreen + 2},
                           {"exR_AR", "R (fit end point)", kOrange + 7},
                           {"exRHalf_AR", "R_{1/2} (ActRoot)", kRed + 1},
                           {"exRHalf_PC", "R_{1/2} (pad column)", kAzure + 2},
                           {"exRHalf_ARF", "R_{1/2} (ActRoot, fine z)", kMagenta + 2}};
    const std::string good = "ok_AR && chi2_AR < 0.06 && chi2_AR < chi2D_AR";
    struct Sel
    {
        std::string cut, tag, label;
    };
    std::vector<Sel> sels {{"inP", "S0", "all p cut"},
                           {"inP && eps < 20", "S1", "eps<20"},
                           {"inP && eps < 20 && " + good, "S2", "core"},
                           {"inP && eps >= 20 && eps < 40", "S3", "20-40"},
                           {"inP && eps >= 40", "S4", ">=40"}};
    const std::vector<std::string> peaks {"g0", "g1", "v0", "v1", "v2", "v3", "v4", "v5", "v6", "v7", "v8", "v9", "v10"};

    TFile fin("./Outputs/step2_fits.root");
    auto* t = fin.Get<TTree>("Fits");
    std::ofstream txt("./Outputs/step3c_centroids.txt");
    txt << "# Global fit as Fit_lDependent (sigmas fixed to simulation), range [-1,10] MeV\n";
    txt << "# selection estimator N chi2/ndf | per state: mean +- err [MeV] (amplitude) ; the fixed sigmas are written after S0 exTL\n";
    // results[s][e][peak] = {mean, err, amp}
    std::vector<Seed> seeds(ests.size());
    std::vector<double> n0(ests.size());
    std::vector<std::vector<int>> okFit(sels.size(), std::vector<int>(ests.size()));
    std::vector<std::vector<std::map<std::string, std::array<double, 3>>>> R(sels.size(),
                                                                              std::vector<std::map<std::string, std::array<double, 3>>>(ests.size()));
    for(size_t s = 0; s < sels.size(); s++)
        for(size_t e = 0; e < ests.size(); e++)
        {
            auto* h = new TH1D(TString::Format("hEx_%s_%s", sels[s].tag.c_str(), ests[e].var.c_str()), "",
                               S2384Fit::Exdp_7Li.fNbinsX, S2384Fit::Exdp_7Li.fXLow, S2384Fit::Exdp_7Li.fXUp);
            t->Draw(TString::Format("%s>>%s", ests[e].var.c_str(), h->GetName()), sels[s].cut.c_str(), "goff");
            if(s == 0)
                n0[e] = h->GetEntries();
            auto inter = s == 0 ? MakeInterface(sigmas.GetGraph()) : MakeInterface(sigmas.GetGraph(), &seeds[e], h->GetEntries() / n0[e]);
            Fitters::Model model {inter.GetNGauss(), inter.GetNVoigt(), {*hPS, *hPS2}};
            double R0 {(std::pow(7, 1. / 3.) + std::pow(1, 1. / 3.)) * 1.25};
            double mu {7 * 1. / (7 + 1) * 931.5};
            const int ls[11] {1, 0, 1, 1, 0, 2, 2, 2, 1, 1, 1};
            for(int i = 0; i < 11; i++)
                model.AddBWL(i, ls[i], 2.03262, mu, R0);
            auto out = TString::Format("./Outputs/step3c/%s_%s.root", sels[s].tag.c_str(), ests[e].var.c_str());
            Fitters::RunFit(h, -1, 10, model, inter.GetInitial(), inter.GetBounds(), inter.GetFixed(), out.Data(),
                            (sels[s].label + " " + ests[e].var).c_str(), {{"g0", "g.s"}, {"g1", "1st"}}, false, true);
            TFile fr(out);
            auto* names = fr.Get<std::vector<std::string>>("ParNames");
            auto* res = fr.Get<TFitResult>("FitResult");
            okFit[s][e] = res->CovMatrixStatus() >= 2 ? (res->CovMatrixStatus() == 3 ? 2 : 1) : 0; // 2: accurate, 1: forced pos-def, 0: bad
            if(s == 0)
                for(size_t i = 0; i < names->size(); i++)
                {
                    auto& nm = (*names)[i];
                    auto u = nm.rfind('_');
                    seeds[e][nm.substr(0, u)][nm.substr(u + 1)] = res->Parameter(i);
                }
            txt << sels[s].tag << " " << ests[e].var << " " << h->GetEntries() << " " << res->Chi2() << "/" << res->Ndf()
                << (okFit[s][e] == 2 ? " cov-ok" : (okFit[s][e] == 1 ? " cov-forced-posdef" : " cov-BAD"));
            for(auto& p : peaks)
                for(size_t i = 0; i < names->size(); i++)
                    if((*names)[i] == p + "_Mean")
                    {
                        double err = res->ParError(i);
                        if(okFit[s][e] <= 1) // no accurate covariance (bad or forced pos-def): statistical estimate sigma/sqrt(N), N = counts in mean +- 2 sigma
                        {
                            double sg = res->Parameter(i + 1), m = res->Parameter(i);
                            double n = h->Integral(h->FindBin(m - 2 * sg), h->FindBin(m + 2 * sg));
                            err = n > 0 ? sg / std::sqrt(n) : 0;
                        }
                        R[s][e][p] = {res->Parameter(i), err, res->Parameter(i - 1)};
                        txt << " | " << p << " " << res->Parameter(i) << " +- " << err << " (" << res->Parameter(i - 1)
                            << ")";
                    }
            txt << '\n';
            if(s == 0 && e == 0)
            {
                txt << "# fixed sigmas [keV]:";
                for(auto& p : peaks)
                    for(size_t i = 0; i < names->size(); i++)
                        if((*names)[i] == p + "_Sigma")
                            txt << " " << p << " " << std::lround(1e3 * res->Parameter(i));
                txt << '\n';
            }
            // close the canvases RunFit creates
            gROOT->GetListOfCanvases()->Delete();
        }
    txt.close();

    // summary on screen (g0, g1, v0) in keV
    std::cout << "\nCentroids with fixed sigmas [keV]: g0 | g1 (0.981) | v0 (2.255)\n";
    for(size_t s = 0; s < sels.size(); s++)
        for(size_t e = 0; e < ests.size(); e++)
        {
            auto& r = R[s][e];
            std::cout << TString::Format("  %s %-12s %s %+5.0f +- %3.0f | %5.0f +- %3.0f | %5.0f +- %3.0f\n", sels[s].tag.c_str(),
                                         ests[e].var.c_str(), okFit[s][e] == 2 ? "  " : (okFit[s][e] == 1 ? " *" : "!!"), 1e3 * r["g0"][0], 1e3 * r["g0"][1], 1e3 * r["g1"][0], 1e3 * r["g1"][1],
                                         1e3 * r["v0"][0], 1e3 * r["v0"][1]);
        }

    // figure: centroid - reference (0, 0.981, 2.255) per estimator and selection
    const double ref[3] {0, 0.981, 2.255};
    const char* pk[3] {"g0", "g1", "v0"};
    const char* tit[3] {"g.s.", "1^{+} (0.981 MeV)", "3^{+} (2.255 MeV)"};
    auto* c = new TCanvas("c3c", "", 1500, 500);
    c->Divide(3, 1);
    for(int k = 0; k < 3; k++)
    {
        c->cd(k + 1);
        gPad->SetGrid();
        auto* fr = new TH1D(TString::Format("fr3c%d", k), TString::Format("%s;;#mu - E_{x}^{ref} [keV]", tit[k]), sels.size(), 0,
                            sels.size());
        for(size_t s = 0; s < sels.size(); s++)
            fr->GetXaxis()->SetBinLabel(s + 1, sels[s].tag.c_str());
        fr->SetMinimum(-150);
        fr->SetMaximum(150);
        fr->Draw("axis");
        auto* lg = k == 0 ? new TLegend(0.15, 0.65, 0.6, 0.92) : nullptr;
        for(size_t e = 0; e < ests.size(); e++)
        {
            auto* g = new TGraphErrors();
            for(size_t s = 0; s < sels.size(); s++)
            {
                auto& r = R[s][e][pk[k]];
                g->SetPoint(s, s + 0.25 + 0.1 * e, 1e3 * (r[0] - ref[k]));
                g->SetPointError(s, 0, 1e3 * r[1]);
            }
            g->SetMarkerStyle(20 + e);
            g->SetMarkerColor(ests[e].color);
            g->SetLineColor(ests[e].color);
            g->Draw("p same");
            if(lg)
                lg->AddEntry(g, ests[e].label.c_str(), "p");
        }
        if(lg)
        {
            lg->SetTextSize(0.035);
            lg->Draw();
        }
    }
    c->SaveAs("./Outputs/step3c_centroids.png");
}
