// =============================================================================
// Step12_FitQualityDp.cxx
// -----------------------------------------------------------------------------
// What fraction of the protons of the (d,p) spectrum (L1, PostAnalysis cut
// pid_p_l1_7Li) is well described by the SRIM charge-profile fit of Step2, and
// how that fraction depends on the inclination eps (|eps| and signed eps).
//
// Inputs : Outputs/step2_fits.root (Step2, tree Fits: inP/inD events)
//          Outputs/step7b.root     (Step7b, tree Veto: elTag, r2, ExDp)
// Samples: all p cut | P-truth inside the p cut (ExDp in (-1.5,4.5), r2>30)
//          | D-truth inside the p cut (heavy elastic tag = d contamination)
// Quality levels (proton hypothesis, profile k = AR, PC, ARF):
//   L1 "converged"  : ok
//   L2 "good"       : ok && chi2n < 0.06        (threshold of the core, Sec. 3)
//   L3 "good + p"   : L2 && chi2n(p) < chi2n(d)  (shape prefers proton)
// Also the eps-free threshold: chi2n below the 90 % quantile of the P-truth
// with eps < 20 deg.
// Output : Outputs/step12_fitquality.txt, step12_fitquality.png
// =============================================================================
#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TTree.h"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>

namespace
{
struct E
{
    double eps, seps, chi2[3], chi2D[3], sig[3], ex, rh, tl;
    bool ok[3], pT, dT;
};
} // namespace

void Step12_FitQualityDp()
{
    gStyle->SetOptStat(0);
    std::map<std::pair<int, int>, std::tuple<bool, float, float>> veto;
    {
        TFile fv("./Outputs/step7b.root");
        auto* tv = fv.Get<TTree>("Veto");
        int run, entry;
        bool elTag;
        float r2, ExDp;
        tv->SetBranchAddress("run", &run);
        tv->SetBranchAddress("entry", &entry);
        tv->SetBranchAddress("elTag", &elTag);
        tv->SetBranchAddress("r2", &r2);
        tv->SetBranchAddress("ExDp", &ExDp);
        for(Long64_t i = 0; i < tv->GetEntries(); i++)
        {
            tv->GetEntry(i);
            veto[{run, entry}] = {elTag, r2, ExDp};
        }
    }
    std::vector<E> ev;
    {
        TFile f("./Outputs/step2_fits.root");
        auto* t = f.Get<TTree>("Fits");
        int run, entry;
        bool inP;
        double eps, uz, ex, tl;
        const char* tag[3] {"AR", "PC", "ARF"};
        double chi2[3], chi2D[3], sig[3], rh[3];
        bool ok[3];
        t->SetBranchAddress("run", &run);
        t->SetBranchAddress("entry", &entry);
        t->SetBranchAddress("inP", &inP);
        t->SetBranchAddress("eps", &eps);
        t->SetBranchAddress("uz", &uz);
        t->SetBranchAddress("exPipeline", &ex);
        t->SetBranchAddress("TL", &tl);
        for(int k = 0; k < 3; k++)
        {
            t->SetBranchAddress(Form("chi2_%s", tag[k]), &chi2[k]);
            t->SetBranchAddress(Form("chi2D_%s", tag[k]), &chi2D[k]);
            t->SetBranchAddress(Form("sig_%s", tag[k]), &sig[k]);
            t->SetBranchAddress(Form("ok_%s", tag[k]), &ok[k]);
            t->SetBranchAddress(Form("RHalf_%s", tag[k]), &rh[k]);
        }
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            if(!inP)
                continue;
            E e;
            e.eps = eps;
            e.seps = uz > 0 ? eps : -eps;
            e.ex = ex;
            e.tl = tl;
            e.rh = rh[0];
            for(int k = 0; k < 3; k++)
            {
                e.chi2[k] = chi2[k];
                e.chi2D[k] = chi2D[k];
                e.sig[k] = sig[k];
                e.ok[k] = ok[k];
            }
            auto it = veto.find({run, entry});
            e.pT = e.dT = false;
            if(it != veto.end())
            {
                auto [el, r2, exdp] = it->second;
                e.dT = el;
                e.pT = exdp > -1.5 && exdp < 4.5 && r2 > 30;
            }
            ev.push_back(e);
        }
    }

    // eps-free threshold: 90 % quantile of chi2(AR) of P-truth with eps < 20
    double q90[3];
    for(int k = 0; k < 3; k++)
    {
        std::vector<double> v;
        for(auto& e : ev)
            if(e.pT && e.eps < 20 && e.ok[k])
                v.push_back(e.chi2[k]);
        std::sort(v.begin(), v.end());
        q90[k] = v.empty() ? 0.06 : v[(size_t)(0.9 * v.size())];
    }
    auto lvl = [&](const E& e, int k, int L)
    {
        if(L == 5) // chi2 only, without Minuit's validity flag (many low-eps "invalid" fits are good)
            return e.chi2[k] >= 0 && e.chi2[k] < 0.06;
        if(!e.ok[k])
            return false;
        if(L == 1)
            return true;
        if(L == 4)
            return e.chi2[k] < q90[k];
        if(e.chi2[k] >= 0.06)
            return false;
        if(L == 2)
            return true;
        return e.chi2[k] < e.chi2D[k];
    };

    std::ofstream txt("./Outputs/step12_fitquality.txt");
    auto both = [&](const std::string& s)
    {
        std::cout << s;
        txt << s;
    };
    both("Step12: SRIM charge-profile fit quality of the L1 protons of the (d,p) spectrum (cut pid_p_l1_7Li)\n");
    both(Form("N p cut = %zu\n", ev.size()));
    both(Form("chi2n 90%% quantile of P-truth eps<20: AR %.4f  PC %.4f  ARF %.4f\n\n", q90[0], q90[1], q90[2]));

    const std::vector<double> bins {0, 10, 20, 30, 40, 50, 55, 60, 65, 75};
    const char* smp[3] {"p cut (all)", "P-truth", "D-truth"};
    auto inS = [](const E& e, int s) { return s == 0 || (s == 1 && e.pT) || (s == 2 && e.dT); };
    const char* lvn[5] {"", "converged", "chi2<0.06", "chi2<0.06 & p>d", "chi2<q90"};

    // global numbers
    for(int k = 0; k < 3; k++)
    {
        const char* tag[3] {"AR (ActRoot profile)", "PC (pad column)", "ARF (ActRoot, fine z)"};
        both(Form("== profile %s ==\n", tag[k]));
        for(int s = 0; s < 3; s++)
        {
            int n = 0, g[6] {};
            for(auto& e : ev)
                if(inS(e, s))
                {
                    n++;
                    for(int L = 1; L <= 5; L++)
                        g[L] += lvl(e, k, L);
                }
            both(Form("  %-12s N=%5d  converged %5.1f%%  chi2<0.06 %5.1f%%  +p>d %5.1f%%  chi2<q90 %5.1f%%  chi2<0.06 "
                      "w/o flag %5.1f%%\n",
                      smp[s], n, 100. * g[1] / n, 100. * g[2] / n, 100. * g[3] / n, 100. * g[4] / n, 100. * g[5] / n));
        }
    }
    // Ex windows of the p cut
    both("\n== AR, p cut, by Ex(d,p) window (chi2<0.06 / chi2<0.06 & p>d) ==\n");
    const double exw[][2] {{-0.5, 0.5}, {0.5, 1.5}, {1.5, 3.5}, {3.5, 6.5}, {6.5, 12}};
    for(auto& w : exw)
    {
        int n = 0, g2 = 0, g3 = 0, n20 = 0, g20 = 0;
        for(auto& e : ev)
            if(e.ex > w[0] && e.ex < w[1])
            {
                n++;
                g2 += lvl(e, 0, 2);
                g3 += lvl(e, 0, 3);
                if(e.eps < 20)
                {
                    n20++;
                    g20 += lvl(e, 0, 2);
                }
            }
        both(Form("  Ex %5.1f..%5.1f  N=%5d  %5.1f%%  %5.1f%%   (eps<20: N=%4d, %5.1f%%)\n", w[0], w[1], n, 100. * g2 / n,
                  100. * g3 / n, n20, n20 ? 100. * g20 / n20 : 0.));
    }

    // per eps bin
    auto table = [&](bool sgn, int k)
    {
        const char* pn[3] {"AR", "PC", "ARF"};
        both(Form(sgn ? "\n== by signed eps (+ cathode, - pad plane), %s profile ==\n" : "\n== by |eps|, %s profile ==\n",
                  pn[k]));
        both("  eps bin     | N p cut  frac D-truth | conv   chi2<.06  +p>d  <q90 | P-truth N  chi2<.06  +p>d | "
             "D-truth N chi2<.06 +p>d | median chi2 P-truth | med sigma P-truth | chi2<.06 w/o flag (p cut)\n");
        std::vector<std::pair<double, double>> bb;
        for(size_t b = 0; b + 1 < bins.size(); b++)
        {
            if(sgn)
                bb.push_back({-bins[b + 1], -bins[b]});
            else
                bb.push_back({bins[b], bins[b + 1]});
        }
        if(sgn)
        {
            std::reverse(bb.begin(), bb.end());
            for(size_t b = 0; b + 1 < bins.size(); b++)
                bb.push_back({bins[b], bins[b + 1]});
        }
        for(auto [lo, hi] : bb)
        {
            int n[3] {}, g[3][6] {};
            std::vector<double> c2, sg;
            for(auto& e : ev)
            {
                double x = sgn ? e.seps : e.eps;
                if(x < lo || x >= hi)
                    continue;
                for(int s = 0; s < 3; s++)
                    if(inS(e, s))
                    {
                        n[s]++;
                        for(int L = 1; L <= 5; L++)
                            g[s][L] += lvl(e, k, L);
                    }
                if(e.pT && e.ok[k])
                {
                    c2.push_back(e.chi2[k]);
                    sg.push_back(e.sig[k]);
                }
            }
            auto med = [](std::vector<double>& v)
            {
                if(v.empty())
                    return -1.;
                std::sort(v.begin(), v.end());
                return v[v.size() / 2];
            };
            auto pc = [](int a, int b) { return b ? 100. * a / b : 0.; };
            both(Form("  %+4.0f..%+4.0f  | %5d  %5.1f%%   | %5.1f %5.1f %5.1f %5.1f | %5d  %5.1f %5.1f | %5d %5.1f %5.1f "
                          "| %.3f | %.2f | %5.1f\n",
                          lo, hi, n[0], pc(n[2], n[0]), pc(g[0][1], n[0]), pc(g[0][2], n[0]), pc(g[0][3], n[0]),
                          pc(g[0][4], n[0]), n[1], pc(g[1][2], n[1]), pc(g[1][3], n[1]), n[2], pc(g[2][2], n[2]),
                          pc(g[2][3], n[2]), med(c2), med(sg), pc(g[0][5], n[0])));
        }
    };
    table(false, 0);
    table(false, 1);
    table(false, 2);
    table(true, 0);
    table(true, 1);

    // ---------------- figure
    auto* c = new TCanvas("c12", "", 1500, 900);
    c->Divide(3, 2);
    // fine eps binning for the curves
    const int nb = 15;
    auto frac = [&](int s, int k, int L, bool sgn, int col, int mk)
    {
        auto* hN = new TH1D(Form("hN%d%d%d%d", s, k, L, sgn), "", nb, sgn ? -75 : 0, 75);
        auto* hG = (TH1D*)hN->Clone(Form("hG%d%d%d%d", s, k, L, sgn));
        for(auto& e : ev)
            if(inS(e, s))
            {
                double x = sgn ? e.seps : e.eps;
                hN->Fill(x);
                if(lvl(e, k, L))
                    hG->Fill(x);
            }
        auto* g = new TGraphAsymmErrors(hG, hN, "cl=0.683 b(1,1) mode");
        g->SetMarkerStyle(mk);
        g->SetMarkerColor(col);
        g->SetLineColor(col);
        return g;
    };
    if(sizeof(nb))
    {
        // (1) p cut: three quality levels, AR
        c->cd(1);
        gPad->SetGrid();
        gPad->DrawFrame(0, 0, 75, 1.05, "p cut (d,p): AR profile;|#varepsilon| [deg];fraction of events");
        auto* lg = new TLegend(0.35, 0.72, 0.89, 0.89);
        int cols[5] {0, kGray + 2, kBlue + 1, kRed + 1, kGreen + 2};
        int mks[5] {0, 24, 20, 21, 25};
        for(int L = 1; L <= 4; L++)
        {
            auto* g = frac(0, 0, L, false, cols[L], mks[L]);
            g->Draw("P same");
            lg->AddEntry(g, L == 4 ? Form("#chi^{2}_{n} < %.3f (q90 P-truth #varepsilon<20)", q90[0]) : lvn[L], "p");
        }
        lg->Draw();
        // (2) samples, chi2<0.06
        c->cd(2);
        gPad->SetGrid();
        gPad->DrawFrame(0, 0, 75, 1.05, "#chi^{2}_{n}(p) < 0.06, AR profile;|#varepsilon| [deg];fraction well fitted");
        auto* lg2 = new TLegend(0.5, 0.7, 0.89, 0.89);
        int sc[3] {kBlack, kBlue + 1, kRed + 1};
        int sm[3] {20, 21, 22};
        for(int s = 0; s < 3; s++)
        {
            auto* g = frac(s, 0, 2, false, sc[s], sm[s]);
            g->Draw("P same");
            lg2->AddEntry(g, Form("%s (in p cut)", smp[s]), "p");
        }
        lg2->Draw();
        // (3) profiles AR / PC / ARF, P-truth
        c->cd(3);
        gPad->SetGrid();
        gPad->DrawFrame(0, 0, 75, 1.05, "P-truth in p cut, #chi^{2}_{n}(p) < 0.06;|#varepsilon| [deg];fraction well fitted");
        auto* lg3 = new TLegend(0.5, 0.7, 0.89, 0.89);
        const char* pn[3] {"ActRoot profile", "pad-column profile", "ActRoot, fine z"};
        int pcol[3] {kBlue + 1, kMagenta + 1, kOrange + 7};
        for(int k = 0; k < 3; k++)
        {
            auto* g = frac(1, k, 2, false, pcol[k], 20 + k);
            g->Draw("P same");
            lg3->AddEntry(g, pn[k], "p");
        }
        lg3->Draw();
        // (4) signed eps
        c->cd(4);
        gPad->SetGrid();
        gPad->DrawFrame(-75, 0, 75, 1.05,
                        "P-truth, #chi^{2}_{n}(p) < 0.06;signed #varepsilon [deg] (+ cathode, #minus pad plane);fraction well fitted");
        auto* lg4 = new TLegend(0.12, 0.15, 0.45, 0.3);
        for(int k = 0; k < 2; k++)
        {
            auto* g = frac(1, k, 2, true, pcol[k], 20 + k);
            g->Draw("P same");
            lg4->AddEntry(g, pn[k], "p");
        }
        lg4->Draw();
        // (5) chi2 vs eps P-truth
        c->cd(5);
        gPad->SetLogz();
        auto* h2 = new TH2D("h2c", "P-truth in p cut, AR;|#varepsilon| [deg];#chi^{2}_{n}(p)", 30, 0, 75, 60, 0, 0.3);
        for(auto& e : ev)
            if(e.pT && e.ok[0])
                h2->Fill(e.eps, e.chi2[0]);
        h2->Draw("colz");
        auto* l = new TLine(0, 0.06, 75, 0.06);
        l->SetLineColor(kRed);
        l->SetLineStyle(2);
        l->Draw();
        // (6) fraction of D-truth among the p cut vs eps, and among the good fits
        c->cd(6);
        gPad->SetGrid();
        gPad->DrawFrame(-75, 0, 75, 1.05,
                        "pad-column profile: shape prefers p (#chi^{2}_{n}(p) < #chi^{2}_{n}(d));signed #varepsilon [deg];fraction "
                        "(converged fits)");
        auto* lg6 = new TLegend(0.3, 0.13, 0.7, 0.28);
        for(int s = 1; s < 3; s++)
        {
            auto* hN = new TH1D(Form("hS6N%d", s), "", 15, -75, 75);
            auto* hG = (TH1D*)hN->Clone(Form("hS6G%d", s));
            for(auto& e : ev)
                if(inS(e, s) && e.ok[1])
                {
                    hN->Fill(e.seps);
                    if(e.chi2[1] < e.chi2D[1])
                        hG->Fill(e.seps);
                }
            auto* g = new TGraphAsymmErrors(hG, hN, "cl=0.683 b(1,1) mode");
            g->SetMarkerStyle(sm[s]);
            g->SetMarkerColor(sc[s]);
            g->SetLineColor(sc[s]);
            g->Draw("P same");
            lg6->AddEntry(g, Form("%s (in p cut)", smp[s]), "p");
        }
        lg6->Draw();
    }
    c->SaveAs("./Outputs/step12_fitquality.png");
}
