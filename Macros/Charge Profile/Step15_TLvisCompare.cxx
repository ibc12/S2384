// Step 15: user TLvis cuts per |eps| class (Cuts/TLvis/tlvis_p_eps<i>.root, none for 60-75) vs the official RawTL cut.
// Needs (in this order):
//   TLvis_MakeTree.cxx("eps"), ("official"), ("official60")
//   Fit_lDependent_TLvis.cxx(mode) and Ang_lDependent_TLvis.cxx(mode) for the three modes
// Outputs: ./Outputs/step15_summary.txt, step15_pid_cuts.png, step15_ex.png, step15_xs.png
#include "ActMergerData.h"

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
#include "TStyle.h"

#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "TLvis_DrawPID.cxx"

void Step15_TLvisCompare()
{
    const std::vector<TString> modes {"official", "official60", "eps"};
    const std::vector<TString> lab {"corte oficial (RawTL)", "corte oficial, |#varepsilon| < 60#circ", "cortes TL_{vis} por |#varepsilon|"};
    const int col[3] {kGray + 2, kBlue + 1, kRed + 1};
    std::ofstream txt("./Outputs/step15_summary.txt");
    auto both = [&](const TString& s)
    {
        std::cout << s;
        txt << s;
    };

    // ---- PID with the user cuts
    TLvis_DrawPID(-2);
    if(auto* c = (TCanvas*)gROOT->GetListOfCanvases()->FindObject("cTLvisAll"))
        c->SaveAs("./Outputs/step15_pid_cuts.png");

    // ---- D-truth (elastic tag) and P-truth from Step 14
    std::map<std::pair<int, int>, int> truth; // 0 p, 1 d
    {
        TFile f("./Outputs/step14_data.root");
        auto* t = f.Get<TTree>("D");
        int run, entry;
        bool pT, dT;
        t->SetBranchAddress("run", &run);
        t->SetBranchAddress("entry", &entry);
        t->SetBranchAddress("pT", &pT);
        t->SetBranchAddress("dT", &dT);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            if(dT || pT)
                truth[{run, entry}] = dT ? 1 : 0;
        }
    }

    // ---- events of each selection
    struct E
    {
        double ex, eps, thcm;
    };
    std::vector<std::map<std::pair<int, int>, E>> ev(3);
    std::vector<TH1D*> hEx(3);
    for(int m = 0; m < 3; m++)
    {
        ROOT::RDataFrame df {"Final_Tree", TString::Format("./Outputs/TLvis/tree_ex_F_7Li_d_p_TLvis_%s_filtered.root", modes[m].Data()).Data()};
        auto& mp = ev[m];
        df.Foreach([&](ActRoot::MergerData& d, double ex, float eps, double th)
                   { if(!d.fLight.IsFilled()) mp[{d.fRun, d.fEntry}] = {ex, eps, th}; },
                   {"MergerData", "Ex", "absEps", "ThetaCM"});
        hEx[m] = new TH1D(TString::Format("hEx_%s", modes[m].Data()), ";E_{x}(^{8}Li) [MeV];counts / 100 keV", 130, -3, 10);
        for(auto& [k, e] : mp)
            hEx[m]->Fill(e.ex);
    }
    const std::vector<double> eB {0, 20, 40, 50, 60, 75};
    struct W
    {
        const char* n;
        double a, b;
    };
    const std::vector<W> win {{"g.s. [-0.5,0.5]", -0.5, 0.5},     {"0.98 [0.6,1.4]", 0.6, 1.4},  {"2.26 [1.8,2.8]", 1.8, 2.8},
                              {"5.75 [4.8,6.3]", 4.8, 6.3},       {"all", -100, 100}};
    auto tagD = [&](const std::pair<int, int>& k)
    {
        auto it = truth.find(k);
        return it != truth.end() && it->second == 1;
    };
    both("L1 events (after Pipe3 filters): ");
    for(int m = 0; m < 3; m++)
        both(TString::Format(" %s %zu ;", modes[m].Data(), ev[m].size()));
    both("\n\nEvents per |eps| class [tagged elastic d among them]\n  |eps|    official        official60      eps(TLvis)   | only official  only TLvis\n");
    for(int ib = 0; ib <= (int)eB.size() - 1; ib++)
    {
        bool all = ib == (int)eB.size() - 1;
        auto in = [&](const E& e) { return all || (e.eps >= eB[ib] && e.eps < eB[ib + 1]); };
        int n[3] {}, d[3] {}, onlyO = 0, onlyT = 0, dO = 0, dT = 0;
        for(int m = 0; m < 3; m++)
            for(auto& [k, e] : ev[m])
                if(in(e))
                {
                    n[m]++;
                    d[m] += tagD(k);
                }
        for(auto& [k, e] : ev[0])
            if(in(e) && !ev[2].count(k))
            {
                onlyO++;
                dO += tagD(k);
            }
        for(auto& [k, e] : ev[2])
            if(in(e) && !ev[0].count(k))
            {
                onlyT++;
                dT += tagD(k);
            }
        both(TString::Format("  %s  %5d [%4d]   %5d [%4d]   %5d [%4d] | %5d [%4d]  %5d [%4d]\n",
                             all ? " all  " : TString::Format("%2.0f-%2.0f ", eB[ib], eB[ib + 1]).Data(), n[0], d[0], n[1], d[1],
                             n[2], d[2], onlyO, dO, onlyT, dT));
    }
    both("\nEvents per Ex window [tagged elastic d]\n  window            official        official60      eps(TLvis)   | only official  only TLvis\n");
    for(auto& w : win)
    {
        auto in = [&](const E& e) { return e.ex > w.a && e.ex < w.b; };
        int n[3] {}, d[3] {}, onlyO = 0, onlyT = 0, dO = 0, dT = 0;
        for(int m = 0; m < 3; m++)
            for(auto& [k, e] : ev[m])
                if(in(e))
                {
                    n[m]++;
                    d[m] += tagD(k);
                }
        for(auto& [k, e] : ev[0])
            if(in(e) && !ev[2].count(k))
            {
                onlyO++;
                dO += tagD(k);
            }
        for(auto& [k, e] : ev[2])
            if(in(e) && !ev[0].count(k))
            {
                onlyT++;
                dT += tagD(k);
            }
        both(TString::Format("  %-16s %5d [%4d]   %5d [%4d]   %5d [%4d] | %5d [%4d]  %5d [%4d]\n", w.n, n[0], d[0], n[1], d[1], n[2], d[2],
                             onlyO, dO, onlyT, dT));
    }

    // ---- global Ex fit (Fit_lDependent)
    both("\nGlobal Ex fit (Fit_lDependent): amplitude (counts), mean [MeV]\n");
    for(int m = 0; m < 3; m++)
    {
        TFile f(TString::Format("./Outputs/TLvis/%s/fit_lDependent.root", modes[m].Data()));
        auto* names = f.Get<std::vector<std::string>>("ParNames");
        auto* r = f.Get<TFitResult>("FitResult");
        if(!names || !r)
            continue;
        both(TString::Format("  %-11s chi2/ndf %5.1f/%d", modes[m].Data(), r->Chi2(), r->Ndf()));
        for(const std::string p : {"g0", "g1", "v0"})
            for(size_t i = 0; i < names->size(); i++)
                if((*names)[i] == p + "_Amp")
                    both(TString::Format(" | %s A %6.1f +- %4.1f  mu %+6.3f", p.c_str(), r->Parameter(i), r->ParError(i),
                                         r->Parameter(i + 1)));
        both("\n");
    }

    // ---- differential cross sections
    both("\nDifferential cross sections (Ang_lDependent), theta_CM : official | official60 | eps(TLvis) | eps/official\n");
    const std::vector<std::string> peaks {"g0", "g1", "v0"};
    const std::vector<std::string> plab {"g.s. (0)", "1^{+} (0.98 MeV)", "3^{+} (2.26 MeV)"};
    std::vector<std::vector<TGraphErrors*>> gxs(3, std::vector<TGraphErrors*>(3));
    for(int ip = 0; ip < 3; ip++)
    {
        for(int m = 0; m < 3; m++)
        {
            gxs[ip][m] = new TGraphErrors(TString::Format("./Outputs/TLvis/%s/xs/%s_xs_lDependent.dat", modes[m].Data(), peaks[ip].c_str()),
                                          "%lg %lg %lg");
            gxs[ip][m]->SetTitle((plab[ip] + ";#theta_{CM} [deg];d#sigma/d#Omega [mb/sr]").c_str());
        }
        both(TString::Format("  %s\n", peaks[ip].c_str()));
        for(int i = 0; i < gxs[ip][0]->GetN(); i++)
        {
            double x = gxs[ip][0]->GetPointX(i);
            auto y = [&](int m)
            {
                for(int j = 0; j < gxs[ip][m]->GetN(); j++)
                    if(std::abs(gxs[ip][m]->GetPointX(j) - x) < 1e-3)
                        return std::make_pair(gxs[ip][m]->GetPointY(j), gxs[ip][m]->GetErrorY(j));
                return std::make_pair(-1., 0.);
            };
            auto a = y(0), b = y(1), c = y(2);
            both(TString::Format("    %4.0f : %6.2f +- %4.2f | %6.2f +- %4.2f | %6.2f +- %4.2f | %5.3f\n", x, a.first, a.second, b.first,
                                 b.second, c.first, c.second, a.first > 0 ? c.first / a.first : -1));
        }
    }

    // ---- figures
    {
        auto* c = new TCanvas("c15ex", "", 1400, 600);
        c->Divide(2, 1);
        c->cd(1);
        auto* lg = new TLegend(0.45, 0.7, 0.89, 0.89);
        for(int m : {0, 2, 1})
        {
            hEx[m]->SetLineColor(col[m]);
            hEx[m]->SetLineWidth(2);
            if(m == 0)
                hEx[m]->SetFillColorAlpha(kGray, 0.4);
            hEx[m]->Draw(m == 0 ? "hist" : "hist same");
            lg->AddEntry(hEx[m], lab[m], m == 0 ? "f" : "l");
        }
        lg->Draw();
        c->cd(2);
        // events only in one of the two selections
        auto* hO = new TH1D("hOnlyO", ";E_{x}(^{8}Li) [MeV];counts / 100 keV", 130, -3, 10);
        auto* hT = (TH1D*)hO->Clone("hOnlyT");
        for(auto& [k, e] : ev[0])
            if(!ev[2].count(k))
                hO->Fill(e.ex);
        for(auto& [k, e] : ev[2])
            if(!ev[0].count(k))
                hT->Fill(e.ex);
        hO->SetLineColor(kGray + 2);
        hO->SetFillColorAlpha(kGray, 0.4);
        hT->SetLineColor(kRed + 1);
        hT->SetLineWidth(2);
        hO->SetMaximum(1.2 * std::max(hO->GetMaximum(), hT->GetMaximum()));
        hO->Draw("hist");
        hT->Draw("hist same");
        auto* lg2 = new TLegend(0.45, 0.75, 0.89, 0.89);
        lg2->AddEntry(hO, TString::Format("solo corte oficial (%.0f)", hO->GetEntries()), "f");
        lg2->AddEntry(hT, TString::Format("solo cortes TL_{vis} (%.0f)", hT->GetEntries()), "l");
        lg2->Draw();
        c->SaveAs("./Outputs/step15_ex.png");
    }
    {
        auto* c = new TCanvas("c15xs", "", 1500, 500);
        c->Divide(3, 1);
        for(int ip = 0; ip < 3; ip++)
        {
            c->cd(ip + 1);
            gPad->SetGrid();
            double ymax = 0;
            for(int m = 0; m < 3; m++)
                for(int i = 0; i < gxs[ip][m]->GetN(); i++)
                    ymax = std::max(ymax, gxs[ip][m]->GetPointY(i) + gxs[ip][m]->GetErrorY(i));
            auto* lg = new TLegend(0.35, 0.72, 0.89, 0.89);
            for(int m = 0; m < 3; m++)
            {
                auto* g = gxs[ip][m];
                // small horizontal shift to see the three sets
                for(int i = 0; i < g->GetN(); i++)
                    g->SetPointX(i, g->GetPointX(i) + 0.25 * (m - 1));
                g->SetMarkerStyle(m == 2 ? 20 : (m == 0 ? 24 : 25));
                g->SetMarkerColor(col[m]);
                g->SetLineColor(col[m]);
                g->SetLineWidth(2);
                if(m == 0)
                {
                    g->SetMinimum(0);
                    g->SetMaximum(1.35 * ymax);
                    g->Draw("ap");
                }
                else
                    g->Draw("p same");
                lg->AddEntry(g, lab[m], "pe");
            }
            lg->Draw();
        }
        c->SaveAs("./Outputs/step15_xs.png");
    }
}
