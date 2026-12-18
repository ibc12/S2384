// =============================================================================
// Step3_ExComparison.cxx
// -----------------------------------------------------------------------------
// Compares the L1 7Li(d,p)8Li excitation-energy spectra obtained with different
// range estimators:
//   TL        : current ActRoot track length (RP -> last voxel)
//   RBragg    : ActRoot range from profile (max/5 on the distal edge)
//   R (AR)    : end point of the SRIM fit to the ActRoot profile
//   RHalf (AR): half maximum (distal) of the SRIM fit to the ActRoot profile
//   RHalf (PC): half maximum of the SRIM fit to the pad-column profile (Step4)
//   RHalf (ARF): idem, ActRoot profile built with the fine z of the voxels
// for several event selections:
//   all p-cut | eps<20 ("parallel") | eps<20 + good proton fit ("core") | 20-40 | >40
// The g.s., 0.98 and 2.26 MeV peaks are fitted (3 gaussians + linear bkg) to
// extract centroid and sigma.
// Input : ./Outputs/step2_fits.root
// Output: ./Outputs/step3_*.png, ./Outputs/step3_resolution.txt
// =============================================================================
#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TProfile.h"
#include "TStyle.h"
#include "TTree.h"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "../../PrettyStyle.C"

struct PeakFit
{
    double mu[3] {}, emu[3] {}, sg[3] {}, esg[3] {}, n[3] {};
    bool ok {};
};

PeakFit FitPeaks(TH1D* h, int color)
{
    PeakFit r;
    auto* f = new TF1(TString::Format("f_%s", h->GetName()),
                      "[0]*TMath::Gaus(x,[1],[2])+[3]*TMath::Gaus(x,[4],[5])+[6]*TMath::Gaus(x,[7],[8])+[9]+[10]*x", -1.3,
                      3.0);
    double bw = h->GetBinWidth(1);
    double hmax = h->GetMaximum();
    f->SetParameters(hmax, -0.1, 0.2, hmax * 0.5, 0.9, 0.2, hmax * 0.7, 2.15, 0.2, 0, 0);
    f->SetParLimits(1, -0.6, 0.4);
    f->SetParLimits(4, 0.6, 1.4);
    f->SetParLimits(7, 1.8, 2.6);
    for(int k : {2, 5, 8})
        f->SetParLimits(k, 0.05, 0.6);
    for(int k : {0, 3, 6})
        f->SetParLimits(k, 0, 10 * hmax + 10);
    f->SetLineColor(color);
    f->SetNpx(1000);
    auto res = h->Fit(f, "QRLS0");
    r.ok = res.Get() && res->IsValid();
    for(int k = 0; k < 3; k++)
    {
        r.mu[k] = f->GetParameter(1 + 3 * k);
        r.emu[k] = f->GetParError(1 + 3 * k);
        r.sg[k] = f->GetParameter(2 + 3 * k);
        r.esg[k] = f->GetParError(2 + 3 * k);
        r.n[k] = f->GetParameter(3 * k) * r.sg[k] * std::sqrt(2 * TMath::Pi()) / bw;
    }
    h->GetListOfFunctions()->Add(f);
    return r;
}

void Step3_ExComparison()
{
    PrettyStyle(false, true);
    TFile fin("./Outputs/step2_fits.root");
    auto* t = (TTree*)fin.Get("Fits");

    struct Est
    {
        std::string var, label;
        int color;
    };
    std::vector<Est> ests {{"exTL", "TL (last voxel, current)", kBlack},
                           {"exRBragg", "ActRoot profile max/5", kGreen + 2},
                           {"exR_AR", "SRIM fit: end point R", kOrange + 7},
                           {"exRHalf_AR", "SRIM fit: R_{1/2} (ActRoot profile)", kRed + 1},
                           {"exRHalf_PC", "SRIM fit: R_{1/2} (pad-column profile)", kAzure + 2},
                           {"exRHalf_ARF", "SRIM fit: R_{1/2} (ActRoot profile, fine z)", kMagenta + 2}};
    // proton-like shape: the p hypothesis fits better than d
    const std::string good = "ok_AR && chi2_AR < 0.06 && chi2_AR < chi2D_AR";
    struct Sel
    {
        std::string cut, label;
    };
    std::vector<Sel> sels {{"inP", "All L1 p cut"},
                           {"inP && eps < 20", "#varepsilon < 20#circ"},
                           {"inP && eps < 20 && " + good, "#varepsilon < 20#circ + good p fit (core)"},
                           {"inP && eps >= 20 && eps < 40", "20#circ #leq #varepsilon < 40#circ"},
                           {"inP && eps >= 40", "#varepsilon #geq 40#circ"}};

    std::ofstream txt("./Outputs/step3_resolution.txt");
    txt << "# selection | estimator | N | mu_gs sigma_gs | mu_0.98 sigma_0.98 | mu_2.26 sigma_2.26  [MeV]\n";
    const int nb = 110;
    const double xmin = -2, xmax = 9;
    std::vector<std::vector<TH1D*>> hs(sels.size());
    std::vector<std::vector<PeakFit>> pf(sels.size());
    for(size_t s = 0; s < sels.size(); s++)
    {
        for(size_t e = 0; e < ests.size(); e++)
        {
            auto* h = new TH1D(TString::Format("h_%zu_%zu", s, e),
                               TString::Format("%s;E_{x} [MeV];Counts / %.0f keV", sels[s].label.c_str(),
                                               (xmax - xmin) / nb * 1e3),
                               nb, xmin, xmax);
            t->Draw(TString::Format("%s>>%s", ests[e].var.c_str(), h->GetName()), sels[s].cut.c_str(), "goff");
            h->SetLineColor(ests[e].color);
            h->SetLineWidth(2);
            auto r = FitPeaks(h, ests[e].color);
            hs[s].push_back(h);
            pf[s].push_back(r);
            txt << std::setw(45) << sels[s].cut << " | " << std::setw(12) << ests[e].var << " | " << std::setw(5)
                << h->GetEntries() << std::fixed << std::setprecision(3);
            for(int k = 0; k < 3; k++)
                txt << " | " << r.mu[k] << " " << r.sg[k] << "+-" << r.esg[k];
            txt << '\n';
            std::cout << std::setw(45) << sels[s].cut << " | " << std::setw(12) << ests[e].var << " | N="
                      << h->GetEntries() << std::fixed << std::setprecision(3);
            for(int k = 0; k < 3; k++)
                std::cout << " | mu " << r.mu[k] << " sg " << r.sg[k] << "+-" << r.esg[k] << " (n=" << std::setprecision(0)
                          << r.n[k] << std::setprecision(3) << ")";
            std::cout << '\n';
        }
    }
    txt.close();

    // ---------------- canvas: TL vs RHalf for each selection
    auto* c1 = new TCanvas("c1", "Ex TL vs RHalf", 1500, 900);
    c1->Divide(3, 2);
    for(size_t s = 0; s < sels.size(); s++)
    {
        c1->cd(s + 1);
        auto* h0 = hs[s][0];
        auto* h1 = hs[s][3];
        h0->GetXaxis()->SetRangeUser(-1.5, 4);
        h1->GetXaxis()->SetRangeUser(-1.5, 4);
        h0->SetMaximum(1.25 * std::max(h0->GetMaximum(), h1->GetMaximum()));
        h0->SetMinimum(0);
        h0->Draw("hist");
        h1->Draw("hist same");
        for(auto* h : {h0, h1})
            if(auto* f = h->GetListOfFunctions()->At(0))
                f->Draw("same");
        auto* l = new TLegend(0.45, 0.7, 0.92, 0.9);
        l->SetTextSize(0.035);
        l->AddEntry(h0, TString::Format("TL: #sigma_{gs}=%.0f keV", pf[s][0].sg[0] * 1e3), "l");
        l->AddEntry(h1, TString::Format("R_{1/2}: #sigma_{gs}=%.0f keV", pf[s][3].sg[0] * 1e3), "l");
        l->Draw();
    }
    // summary: sigma_gs vs selection for each estimator
    c1->cd(6);
    auto* fr = new TH1D("fr", ";;#sigma_{g.s.} [keV]", sels.size(), 0, sels.size());
    for(size_t s = 0; s < sels.size(); s++)
        fr->GetXaxis()->SetBinLabel(s + 1, TString::Format("S%zu", s));
    fr->SetMinimum(0);
    fr->SetMaximum(450);
    fr->Draw("axis");
    auto* lg = new TLegend(0.15, 0.62, 0.7, 0.92);
    lg->SetTextSize(0.03);
    for(size_t e = 0; e < ests.size(); e++)
    {
        auto* g = new TGraphErrors();
        for(size_t s = 0; s < sels.size(); s++)
        {
            g->SetPoint(s, s + 0.3 + 0.1 * e, pf[s][e].sg[0] * 1e3);
            g->SetPointError(s, 0, pf[s][e].esg[0] * 1e3);
        }
        g->SetMarkerStyle(20 + e);
        g->SetMarkerColor(ests[e].color);
        g->SetLineColor(ests[e].color);
        g->Draw("p same");
        lg->AddEntry(g, ests[e].label.c_str(), "p");
    }
    lg->Draw();
    c1->SaveAs("./Outputs/step3_Ex_TL_vs_RHalf.png");

    // ---------------- canvas: all estimators for the core selection
    auto* c2 = new TCanvas("c2", "Ex estimators core", 1500, 600);
    c2->Divide(2, 1);
    c2->cd(1);
    {
        auto& v = hs[2];
        v[0]->SetTitle("Core: #varepsilon < 20#circ + good p fit");
        v[0]->GetXaxis()->SetRangeUser(-1.5, 8);
        v[0]->Draw("hist");
        auto* l = new TLegend(0.45, 0.6, 0.93, 0.9);
        l->SetTextSize(0.03);
        for(size_t e = 0; e < ests.size(); e++)
        {
            v[e]->Draw("hist same");
            l->AddEntry(v[e], TString::Format("%s (%.0f keV)", ests[e].label.c_str(), pf[2][e].sg[0] * 1e3), "l");
        }
        l->Draw();
    }
    c2->cd(2);
    auto* hd = new TH2D("hd", "Core;E_{x}(TL) [MeV];E_{x}(R_{1/2}) - E_{x}(TL) [MeV]", 110, -2, 9, 100, -0.5, 0.5);
    t->Draw("exRHalf_AR-exTL:exTL>>hd", sels[2].cut.c_str(), "goff colz");
    hd->Draw("colz");
    c2->SaveAs("./Outputs/step3_Ex_estimators_core.png");

    // ---------------- range differences vs eps
    auto* c3 = new TCanvas("c3", "range diffs", 1500, 600);
    c3->Divide(3, 1);
    c3->cd(1);
    auto* h3a = new TH2D("h3a", "p cut;#varepsilon [#circ];R_{1/2}(AR) - TL [mm]", 36, 0, 90, 100, -10, 10);
    t->Draw("RHalf_AR-TL:eps>>h3a", "inP && ok_AR", "goff");
    h3a->Draw("colz");
    c3->cd(2);
    auto* h3b = new TH2D("h3b", "p cut;#varepsilon [#circ];#sigma_{fit} [mm]", 36, 0, 90, 80, 0, 8);
    t->Draw("sig_AR:eps>>h3b", "inP && ok_AR", "goff");
    h3b->Draw("colz");
    c3->cd(3);
    auto* h3c = new TH2D("h3c", "p cut;#varepsilon [#circ];#chi^{2}_{norm} (p hyp.)", 36, 0, 90, 100, 0, 0.4);
    t->Draw("chi2_AR:eps>>h3c", "inP && ok_AR", "goff");
    h3c->Draw("colz");
    c3->SaveAs("./Outputs/step3_range_vs_eps.png");

    // ---------------- canvas: other estimators for eps<20 (resolution summary)
    std::cout << "\nSummary sigma_gs [keV]\n";
    for(size_t s = 0; s < sels.size(); s++)
    {
        std::cout << std::setw(48) << sels[s].cut.substr(0, 48) << " ";
        for(size_t e = 0; e < ests.size(); e++)
            std::cout << std::setw(8) << std::setprecision(0) << pf[s][e].sg[0] * 1e3 << "+-" << pf[s][e].esg[0] * 1e3;
        std::cout << '\n';
    }
}
