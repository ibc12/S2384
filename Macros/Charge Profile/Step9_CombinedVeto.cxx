// =============================================================================
// Step9_CombinedVeto.cxx
// -----------------------------------------------------------------------------
// Combination of the two independent handles against the elastic-d contamination
// of the L1 proton cut:
//   HEAVY : elastic veto of Step7b (elTag: heavy angle + heavy charge + coplanarity
//           + elastic light kinematics)
//   LIGHT : per-pad-column gain z_lgP of Step8 (z ~ 0 proton, ~ 1 deuteron), cut at
//           the global threshold keeping 90 % of the clean protons (-1.5 < Ex < 4)
// Since the two use disjoint information (heavy track vs light charge), each one is
// used to measure the other on the REAL leaked deuterons:
//   - kappa = fraction of heavy-tagged p-cut events (≈ pure leaked elastic d) that pass
//             the light cut  -> light-cut efficiency on leaked deuterons
//   - the heavy-based contamination estimate of Step7b, C = (Ntag - P N)/(eff - P),
//     is repeated after the light cut
// Input : ./Outputs/step8_features.root (Feat) + step8_calib.root (Z), ./Outputs/step7b.root (Veto)
// Output: ./Outputs/step9_combined.txt, ./Outputs/step9_Ex_combined.png
// Usage : root -l -b -q Step9_CombinedVeto.cxx
// =============================================================================
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>

void Step9_CombinedVeto(double effP = 0.90)
{
    gStyle->SetOptStat(0);
    const std::vector<double> edges {0, 20, 40, 50, 60, 75};
    const int nC = edges.size() - 1;
    auto cls = [&](double e)
    {
        for(int k = 0; k < nC; k++)
            if(e >= edges[k] && e < edges[k + 1])
                return k;
        return -1;
    };
    // ---- heavy veto per (run, entry)
    TFile fv("./Outputs/step7b.root");
    auto* tv = fv.Get<TTree>("Veto");
    int run, entry;
    bool elTag;
    float r2;
    tv->SetBranchAddress("run", &run);
    tv->SetBranchAddress("entry", &entry);
    tv->SetBranchAddress("elTag", &elTag);
    tv->SetBranchAddress("r2", &r2);
    std::map<std::pair<int, int>, std::pair<bool, float>> veto;
    for(Long64_t i = 0; i < tv->GetEntries(); i++)
    {
        tv->GetEntry(i);
        veto[{run, entry}] = {elTag, r2};
    }
    // ---- light features
    TFile ff("./Outputs/step8_features.root");
    auto* tf = ff.Get<TTree>("Feat");
    TFile fc("./Outputs/step8_calib.root");
    tf->AddFriend(fc.Get<TTree>("Z"));
    int frun, fentry;
    bool inP;
    double eps, exTL, zg;
    tf->SetBranchAddress("run", &frun);
    tf->SetBranchAddress("entry", &fentry);
    tf->SetBranchAddress("inP", &inP);
    tf->SetBranchAddress("eps", &eps);
    tf->SetBranchAddress("exTL", &exTL);
    tf->SetBranchAddress("z_lgP", &zg);
    struct Ev
    {
        int c;
        double ex, z;
        bool tag, r2small;
    };
    std::vector<Ev> ev;
    std::vector<double> zTrain;
    int nMiss = 0;
    for(Long64_t i = 0; i < tf->GetEntries(); i++)
    {
        tf->GetEntry(i);
        if(!inP)
            continue;
        auto it = veto.find({frun, fentry});
        if(it == veto.end())
        {
            nMiss++;
            continue;
        }
        Ev e {cls(eps), exTL, zg, it->second.first, it->second.second < 30};
        if(e.c < 0)
            continue;
        ev.push_back(e);
        if(exTL > -1.5 && exTL < 4.0)
            zTrain.push_back(zg);
    }
    std::sort(zTrain.begin(), zTrain.end());
    double zCut = zTrain[std::min(zTrain.size() - 1, (size_t)(effP * zTrain.size()))];
    std::cout << "p-cut events: " << ev.size() << " (not matched: " << nMiss << "), light cut z_gain < " << zCut << '\n';

    // heavy-veto efficiencies from Step7b (r2<30): eff on elastic d, P on genuine unbound (d,p)
    const double effEl[5] {0.926, 0.909, 0.913, 0.910, 0.892};
    const double Pdp[5] {0.061, 0.057, 0.089, 0.065, 0.128};

    std::ofstream txt("./Outputs/step9_combined.txt");
    txt << "# Light cut z_gain < " << zCut << " (" << effP * 100 << " % of clean p)\n"
        << "# eps | kappa = light-cut eff. on heavy-tagged leaked d | bound p kept by light cut | window N: pcut -> "
           "heavy -> light -> both | elastic C before -> after light | residual contamination: heavy only, light only "
           "(C*kappa), both (C*kappa*(1-eff))\n";
    std::vector<TH1D*> hB(nC), hH(nC), hL(nC), hHL(nC);
    for(int k = 0; k < nC; k++)
    {
        auto mk = [&](const char* n) { auto* h = new TH1D(Form("%s%d", n, k), Form("%.0f#circ #leq #varepsilon < %.0f#circ;E_{x}(^{8}Li) [MeV];Counts / 100 keV", edges[k], edges[k + 1]), 130, -3, 10); h->SetDirectory(nullptr); return h; };
        hB[k] = mk("hB");
        hH[k] = mk("hH");
        hL[k] = mk("hL");
        hHL[k] = mk("hHL");
    }
    std::cout << " eps | kappa | eff bound (light) | window: pcut  heavy  light  both | C -> C(light) | resid heavy / light / both\n";
    for(int k = 0; k < nC; k++)
    {
        double nTag = 0, nTagL = 0, nBd = 0, nBdL = 0, w = 0, wH = 0, wL = 0, wHL = 0, wTagL = 0;
        for(auto& e : ev)
        {
            if(e.c != k)
                continue;
            bool lp = e.z < zCut;
            hB[k]->Fill(e.ex);
            if(!e.tag)
                hH[k]->Fill(e.ex);
            if(lp)
                hL[k]->Fill(e.ex);
            if(!e.tag && lp)
                hHL[k]->Fill(e.ex);
            if(e.tag)
            {
                nTag++;
                nTagL += lp;
            }
            if(e.ex > -1.5 && e.ex < 2.6)
            {
                nBd++;
                nBdL += lp;
            }
            if(std::abs(e.ex - 5.75) < 0.4)
            {
                w++;
                wH += !e.tag;
                wL += lp;
                wHL += (!e.tag && lp);
                wTagL += (e.tag && lp);
            }
        }
        double kappa = nTagL / std::max(1., nTag);
        double C = std::max(0., ((w - wH) - Pdp[k] * w) / (effEl[k] - Pdp[k]));
        double CL = std::max(0., (wTagL - Pdp[k] * wL) / (effEl[k] - Pdp[k]));
        auto line = Form("%2.0f-%2.0f | %4.2f (%3.0f/%3.0f) | %4.2f | %4.0f %4.0f %4.0f %4.0f | %5.1f -> %5.1f | %5.1f / %5.1f / %4.1f",
                         edges[k], edges[k + 1], kappa, nTagL, nTag, nBdL / std::max(1., nBd), w, wH, wL, wHL, C, CL,
                         C * (1 - effEl[k]), C * kappa, C * kappa * (1 - effEl[k]));
        std::cout << line << '\n';
        txt << line << '\n';
    }
    auto* c = new TCanvas("c9", "", 1600, 500);
    c->Divide(3, 1);
    int show[3] {2, 3, 4};
    for(int i = 0; i < 3; i++)
    {
        c->cd(i + 1);
        int k = show[i];
        hB[k]->SetLineColor(kGray + 2);
        hH[k]->SetLineColor(kBlue + 1);
        hL[k]->SetLineColor(kGreen + 2);
        hHL[k]->SetLineColor(kRed + 1);
        for(auto* h : {hB[k], hH[k], hL[k], hHL[k]})
            h->SetLineWidth(2);
        hB[k]->GetXaxis()->SetRangeUser(-1, 9);
        hB[k]->Draw("hist");
        hH[k]->Draw("hist same");
        hL[k]->Draw("hist same");
        hHL[k]->Draw("hist same");
        if(i == 0)
        {
            auto* l = new TLegend(0.12, 0.6, 0.55, 0.88);
            l->SetBorderSize(0);
            l->SetFillStyle(0);
            l->AddEntry(hB[k], "corte p", "l");
            l->AddEntry(hH[k], "+ veto pesada", "l");
            l->AddEntry(hL[k], "+ corte ganancia ligera", "l");
            l->AddEntry(hHL[k], "ambos", "l");
            l->Draw();
        }
    }
    c->SaveAs("./Outputs/step9_Ex_combined.png");
}
