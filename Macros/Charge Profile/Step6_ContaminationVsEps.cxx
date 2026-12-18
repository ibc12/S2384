// =============================================================================
// Step6_ContaminationVsEps.cxx
// -----------------------------------------------------------------------------
// Kinematic check of the deuteron contamination of the L1 proton PID cut as a
// function of the track inclination eps.
// Elastic 7Li(d,d) deuterons reconstructed with the (d,p) hypothesis land at
// Ex ~ 5.75 MeV (verified with the events inside the deuteron cut). The weight
// of that structure inside the proton cut, versus eps, measures the contamination.
// Input : ./Outputs/step2_fits.root
// Output: ./Outputs/step6_contamination.png, printout
// =============================================================================
#include "TCanvas.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TProfile.h"
#include "TH2D.h"
#include "TStyle.h"
#include "TTree.h"

#include <iostream>

#include "../../PrettyStyle.C"

void Step6_ContaminationVsEps()
{
    PrettyStyle(false, true);
    TFile fin("./Outputs/step2_fits.root");
    auto* t = (TTree*)fin.Get("Fits");
    std::vector<double> e {0, 20, 40, 50, 60, 75};
    std::vector<int> col {kBlack, kAzure + 2, kGreen + 2, kOrange + 7, kRed + 1};
    auto* c = new TCanvas("c", "contamination", 1500, 600);
    c->Divide(2, 1);
    c->cd(1);
    auto* hd = new TH1D("hd", "E_{x} with (d,p) hypothesis;E_{x} [MeV];Normalised counts", 110, -2, 9);
    t->Draw("exTL>>hd", "inD && TL>30", "goff");
    hd->Scale(1. / hd->Integral());
    hd->SetLineColor(kMagenta + 2);
    hd->SetFillColorAlpha(kMagenta, 0.2);
    hd->SetMaximum(0.3);
    hd->Draw("hist");
    auto* l = new TLegend(0.14, 0.55, 0.55, 0.9);
    l->SetTextSize(0.033);
    l->AddEntry(hd, "L1 d cut (elastic d) as (d,p)", "f");
    auto* g = new TGraphErrors();
    for(size_t k = 0; k + 1 < e.size(); k++)
    {
        TString cut = TString::Format("inP && eps>=%g && eps<%g", e[k], e[k + 1]);
        auto* h = new TH1D(TString::Format("hp%zu", k), "", 110, -2, 9);
        t->Draw(TString::Format("exTL>>hp%zu", k), cut, "goff");
        double n = h->Integral();
        double nc = h->Integral(h->FindBin(4.81), h->FindBin(6.29));
        h->Scale(1. / n);
        h->SetLineColor(col[k]);
        h->SetLineWidth(2);
        h->Draw("hist same");
        l->AddEntry(h, TString::Format("p cut, %g#circ #leq #varepsilon < %g#circ (N=%.0f)", e[k], e[k + 1], n), "l");
        double f = nc / n;
        g->SetPoint(k, 0.5 * (e[k] + e[k + 1]), f);
        g->SetPointError(k, 0.5 * (e[k + 1] - e[k]), std::sqrt(f * (1 - f) / n));
        std::cout << cut << "  N = " << n << "  fraction with Ex in [4.8,6.3] = " << f << '\n';
    }
    l->Draw();
    c->cd(2);
    gPad->DrawFrame(0, 0, 80, 1, "L1 p cut;#varepsilon [#circ];Fraction of events with E_{x} #in [4.8, 6.3] MeV");
    g->SetMarkerStyle(20);
    g->SetMarkerColor(kRed + 1);
    g->SetLineColor(kRed + 1);
    g->Draw("p");
    c->SaveAs("./Outputs/step6_contamination.png");

    // ------------------------------------------------------------------
    // Data vs simulation (Step1 + Step5): roughness and p/d charge peaks vs eps
    // ------------------------------------------------------------------
    TFile f1("./Outputs/step1.root");
    TFile f5("./Outputs/step5.root");
    auto* pRough = (TProfile*)f1.Get("pRoughP");
    auto* hAll = (TH2D*)f1.Get("hAllQE");
    auto* c2 = new TCanvas("c2", "data vs sim", 1500, 600);
    c2->Divide(2, 1);
    c2->cd(1);
    gPad->DrawFrame(0, 0, 80, 13, "Roughness of the ActRoot profile (protons);#varepsilon [#circ];Roughness");
    auto* gData = new TGraphErrors();
    for(int b = 1; b <= pRough->GetNbinsX(); b++)
        if(pRough->GetBinEntries(b) > 20)
            gData->AddPoint(pRough->GetBinCenter(b), pRough->GetBinContent(b));
    gData->SetMarkerStyle(20);
    gData->SetMarkerSize(1.3);
    gData->Draw("p");
    auto* l2 = new TLegend(0.17, 0.6, 0.7, 0.92);
    l2->SetFillStyle(0);
    l2->SetTextSize(0.032);
    l2->AddEntry(gData, "Data (L1 p cut)", "p");
    // data, ActRoot algorithm with the fine z of the voxels (Step2)
    auto* tfits = (TTree*)fin.Get("Fits");
    auto* pFine = new TProfile("pFine", "", 15, 0, 75);
    tfits->Draw("rough_ARF:eps>>pFine", "inP", "goff prof");
    auto* gFine = new TGraphErrors();
    for(int b = 1; b <= pFine->GetNbinsX(); b++)
        if(pFine->GetBinEntries(b) > 20)
            gFine->AddPoint(pFine->GetBinCenter(b), pFine->GetBinContent(b));
    gFine->SetMarkerStyle(24);
    gFine->SetMarkerSize(1.3);
    gFine->SetMarkerColor(kMagenta + 2);
    gFine->Draw("p");
    l2->AddEntry(gFine, "Data, same algorithm with fine z (Voxel::fZs)", "p");
    const char* vn[5] {"Sim. V0: integrated q, continuous z", "Sim. V1: + z quantised (2.84 mm)",
                       "Sim. V2: + GET peak height/time", "Sim. V3: + saturation", "Sim. V4: V3 with z per time bucket"};
    int vc[5] {kGray + 2, kGreen + 2, kAzure + 2, kRed + 1, kMagenta + 2};
    for(int v = 0; v < 5; v++)
    {
        auto* g = (TGraphErrors*)f5.Get(TString::Format("gRoughAR_V%d", v));
        g->SetLineColor(vc[v]);
        g->SetLineWidth(3);
        g->SetLineStyle(v == 0 || v == 4 ? 2 : 1);
        g->Draw("l");
        l2->AddEntry(g, vn[v], "l");
    }
    l2->Draw();

    c2->cd(2);
    gPad->DrawFrame(0, 0.3, 80, 1.1,
                    "Position of the p and d peaks of Q_{total}/E_{vis,p}(TL), all L1;#varepsilon [#circ];Peak / peak(#varepsilon<20#circ)");
    auto* gp = new TGraphErrors();
    auto* gd = new TGraphErrors();
    double p0 = 0, d0 = 0;
    int n0 = 0;
    std::vector<double> xs, ps, ds;
    for(int b = 1; b <= hAll->GetNbinsX(); b++)
    {
        auto* py = hAll->ProjectionY("py", b, b);
        if(py->GetEntries() < 200)
        {
            delete py;
            continue;
        }
        py->Rebin(2);
        auto peakIn = [&](double lo, double hi)
        {
            py->GetXaxis()->SetRangeUser(lo, hi);
            int mb = py->GetMaximumBin();
            // parabolic refinement
            double y0 = py->GetBinContent(mb - 1), y1 = py->GetBinContent(mb), y2 = py->GetBinContent(mb + 1);
            double den = (y0 - 2 * y1 + y2);
            double dx = den != 0 ? 0.5 * (y0 - y2) / den : 0;
            return py->GetBinCenter(mb) + dx * py->GetBinWidth(mb);
        };
        double xp = peakIn(40000, 70000);
        double xd = peakIn(66000, 105000);
        double ec = hAll->GetXaxis()->GetBinCenter(b);
        xs.push_back(ec);
        ps.push_back(xp);
        ds.push_back(xd);
        if(ec < 20)
        {
            p0 += xp;
            d0 += xd;
            n0++;
        }
        delete py;
    }
    p0 /= n0;
    d0 /= n0;
    for(size_t i = 0; i < xs.size(); i++)
    {
        // above ~55 deg the two populations merge: the "d" peak is then the merged maximum
        if(xs[i] < 45) // beyond, the p and d populations are merged
            gp->AddPoint(xs[i], ps[i] / p0);
        gd->AddPoint(xs[i], ds[i] / d0);
    }
    std::cout << "Charge peaks (eps<20): p = " << p0 << "  d = " << d0 << "  d/p = " << d0 / p0 << '\n';
    for(size_t i = 0; i < xs.size(); i++)
        std::cout << "  eps " << xs[i] << "  p/p0 " << ps[i] / p0 << "  d/d0 " << ds[i] / d0 << "  d/p0 " << ds[i] / p0 << '\n';
    gp->SetMarkerStyle(20);
    gp->SetMarkerColor(kBlue + 1);
    gd->SetMarkerStyle(21);
    gd->SetMarkerColor(kRed + 1);
    gp->Draw("p");
    gd->Draw("p");
    auto* l3 = new TLegend(0.12, 0.12, 0.47, 0.5);
    l3->SetFillStyle(0);
    l3->SetTextSize(0.027);
    l3->AddEntry(gp, "Data: proton peak", "p");
    l3->AddEntry(gd, "Data: deuteron peak", "p");
    for(int v : {2, 3})
    {
        auto* sp = (TGraphErrors*)f5.Get(TString::Format("gQp_V%d", v));
        auto* sd = (TGraphErrors*)f5.Get(TString::Format("gQd_V%d", v));
        sp->SetLineColor(kBlue + 1);
        sd->SetLineColor(kRed + 1);
        for(auto* g2 : {sp, sd})
        {
            g2->SetLineWidth(3);
            g2->SetLineStyle(v == 2 ? 2 : 1);
            g2->Draw("l");
        }
        l3->AddEntry(sp, TString::Format("Sim. p, %s", v == 2 ? "GET peak (V2)" : "GET peak + saturation (V3)"), "l");
        l3->AddEntry(sd, TString::Format("Sim. d, %s", v == 2 ? "GET peak (V2)" : "GET peak + saturation (V3)"), "l");
    }
    // alternatives excluded by the data (deuterons only, with saturation)
    for(auto [v, col, lab] : std::vector<std::tuple<int, int, const char*>> {
            {5, kOrange + 7, "Sim. d, literal 1 time bucket (80 ns), V5"}, {6, kCyan + 2, "Sim. d, peaking 0.50 #mus (V6)"}})
    {
        auto* sd = (TGraphErrors*)f5.Get(TString::Format("gQd_V%d", v));
        if(!sd)
            continue;
        sd->SetLineColor(col);
        sd->SetLineWidth(3);
        sd->SetLineStyle(7);
        sd->Draw("l");
        l3->AddEntry(sd, lab, "l");
    }
    l3->Draw();
    auto* ln = new TLine(0, p0 / d0, 80, p0 / d0);
    ln->SetLineStyle(3);
    ln->SetLineColor(kRed + 1);
    ln->Draw();
    c2->SaveAs("./Outputs/step6_data_vs_sim.png");
}
