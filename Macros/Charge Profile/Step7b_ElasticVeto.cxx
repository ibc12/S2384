// =============================================================================
// Step7b_ElasticVeto.cxx
// -----------------------------------------------------------------------------
// Elastic-deuteron veto for the L1 proton cut, built from the HEAVY recoil
// (no f2-f3 telescope needed: the heavy species is never identified).
//
// Elastic 7Li(d,d) events are tagged by three heavy-recoil observables, which do not
// depend on the light charge (i.e. they are not degraded for inclined tracks):
//   1. dThEl = thetaHeavy(meas) - thetaHeavy(pred. with d momentum)        ~ 0 for elastic
//   2. hQn   = heavy Qave / <heavy Qave of elastic events of the same run>  ~ 1 for elastic
//      (the elastic 7Li carries ~48 MeV = 6.9 AMeV; the 8Li of (d,p), or the 7Li of
//       8Li* -> 7Li + n, moves slower -> larger dE/dx -> hQn ~ 1.1 - 1.3)
//   3. dPhi  = phiHeavy - phiLight - 180                                     ~ 0 (coplanarity)
// plus the light-only kinematic condition |Ex(7Li, d hypothesis)| < 3 sigma (= the
// contamination locus Ex(8Li, p hypothesis) ~ 5.75 MeV).
//   r2 = sum_i ((x_i - mu_i(eps)) / sigma_i(eps))^2,  mu/sigma from the d-cut elastic sample
//   elastic tag:  |ExDd - muE| < 3 sigmaE  &&  r2 < r2Cut
//
// Efficiencies (no MC truth):
//   - veto efficiency on elastic d   : d-cut events (pure elastic at |ExDd|<0.6)
//   - loss of genuine (d,p) protons  : p-cut events in the unbound side band
//                                      Ex(8Li) in [3.0,4.9] MeV (same heavy kinematics as
//                                      real 8Li* at 5-6 MeV, no elastic contamination)
//   - residual contamination         : counts in the 5.75 MeV peak before/after
//
// Input : ./Outputs/step7_hk.root (Step7_HeavyKinematics)
// Output: ./Outputs/step7b_*.png, ./Outputs/step7b_veto.txt, ./Outputs/step7b.root
// Usage : root -l -b -q Step7b_ElasticVeto.cxx
// =============================================================================
#include "TCanvas.h"
#include "TEllipse.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>

namespace
{
const std::vector<double> kEpsEdges {0, 20, 40, 50, 60, 75};
int EpsClass(double e)
{
    for(size_t i = 0; i + 1 < kEpsEdges.size(); i++)
        if(e >= kEpsEdges[i] && e < kEpsEdges[i + 1])
            return i;
    return -1;
}
// two-step gaussian fit of the core
std::pair<double, double> CoreFit(TH1D& h)
{
    double m = h.GetBinCenter(h.GetMaximumBin());
    double r = 0.5 * h.GetRMS();
    TF1 g("g", "gaus", m - 1.5 * r, m + 1.5 * r);
    h.Fit(&g, "QRN");
    for(int it = 0; it < 2; it++)
    {
        g.SetRange(g.GetParameter(1) - 1.5 * g.GetParameter(2), g.GetParameter(1) + 1.5 * g.GetParameter(2));
        h.Fit(&g, "QRN");
    }
    return {g.GetParameter(1), std::abs(g.GetParameter(2))};
}
} // namespace

void Step7b_ElasticVeto(double r2Cut = 30) // chosen from the scan (ROC) printed/plotted below
{
    gStyle->SetOptStat(0);
    TFile fin("./Outputs/step7_hk.root");
    auto* t = fin.Get<TTree>("HK");
    int run, entry, okH;
    bool inP, inD;
    float eps, ExDp, ExDd, dThEl, dPhi, hQave;
    t->SetBranchAddress("run", &run);
    t->SetBranchAddress("entry", &entry);
    t->SetBranchAddress("okH", &okH);
    t->SetBranchAddress("inP", &inP);
    t->SetBranchAddress("inD", &inD);
    t->SetBranchAddress("eps", &eps);
    t->SetBranchAddress("ExDp", &ExDp);
    t->SetBranchAddress("ExDd", &ExDd);
    t->SetBranchAddress("dThEl", &dThEl);
    t->SetBranchAddress("dPhi", &dPhi);
    t->SetBranchAddress("hQave", &hQave);
    const Long64_t N = t->GetEntries();

    // -------------------------------------------- 1) heavy Qave reference per run (elastic d)
    std::map<int, std::vector<double>> qRun;
    for(Long64_t i = 0; i < N; i++)
    {
        t->GetEntry(i);
        if(inD && std::abs(ExDd) < 1)
            qRun[run].push_back(hQave);
    }
    std::map<int, double> ref;
    for(auto& [r, v] : qRun)
        if(v.size() >= 50)
        {
            std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
            ref[r] = v[v.size() / 2];
        }
    std::cout << "Runs with a heavy-Qave reference: " << ref.size() << '\n';
    auto hQn = [&](int r, double q) { return ref.count(r) ? q / ref[r] : -1.; };

    // -------------------------------------------- 1b) empirical angular systematics
    // The elastic sample shows that the measured heavy angle is biased when the heavy goes
    // towards +Z (light towards -Z): dThEl and dPhi depend on phiLight (up to ~1.4 deg / ~10 deg)
    // while Ex(d hypothesis), built only from the light, does not. We correct both with the
    // median of the elastic sample in bins of phiLight (detector effect -> applies to all events).
    const int nPhiB = 36;
    std::vector<std::vector<double>> vT(nPhiB), vP(nPhiB);
    float phL;
    t->SetBranchAddress("phL", &phL);
    auto phiBin = [&](double ph) { return std::clamp(int((ph + 180.) / 360. * nPhiB), 0, nPhiB - 1); };
    for(Long64_t i = 0; i < N; i++)
    {
        t->GetEntry(i);
        if(inD && std::abs(ExDd) < 0.6)
        {
            vT[phiBin(phL)].push_back(dThEl);
            vP[phiBin(phL)].push_back(dPhi);
        }
    }
    auto median = [](std::vector<double>& v)
    {
        if(v.size() < 20)
            return 0.;
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    std::vector<double> corrT(nPhiB), corrP(nPhiB);
    TH1D hCorrT("hCorrT", "Elastic d;#phi_{light} [#circ];median #Delta#theta^{el}_{heavy} [#circ]", nPhiB, -180, 180);
    TH1D hCorrP("hCorrP", "Elastic d;#phi_{light} [#circ];median #Delta#phi [#circ]", nPhiB, -180, 180);
    std::vector<bool> okB(nPhiB);
    for(int b = 0; b < nPhiB; b++)
        okB[b] = vT[b].size() >= 20;
    // bins without statistics (phiLight ~ 0, 180: tracks along z, rare) take the nearest filled bin
    for(int b = 0; b < nPhiB; b++)
        if(!okB[b])
            for(int d = 1; d < nPhiB; d++)
            {
                int bb = (b + d) % nPhiB, bm = (b - d + nPhiB) % nPhiB;
                if(okB[bb] || okB[bm])
                {
                    vT[b] = okB[bb] ? vT[bb] : vT[bm];
                    vP[b] = okB[bb] ? vP[bb] : vP[bm];
                    break;
                }
            }
    for(int b = 0; b < nPhiB; b++)
    {
        corrT[b] = median(vT[b]);
        corrP[b] = median(vP[b]);
        hCorrT.SetBinContent(b + 1, corrT[b]);
        hCorrP.SetBinContent(b + 1, corrP[b]);
    }
    // corrected variables (used everywhere below)
    auto getEntry = [&](Long64_t i)
    {
        t->GetEntry(i);
        dThEl -= corrT[phiBin(phL)];
        dPhi -= corrP[phiBin(phL)];
    };

    // -------------------------------------------- 2) elastic reference per eps class
    const int nC = kEpsEdges.size() - 1;
    std::vector<TH1D> hE, hT, hQ, hP;
    for(int c = 0; c < nC; c++)
    {
        hE.emplace_back(Form("hE%d", c), "", 300, -3, 3);
        hT.emplace_back(Form("hT%d", c), "", 300, -5, 5);
        hQ.emplace_back(Form("hQ%d", c), "", 300, 0.4, 1.6);
        hP.emplace_back(Form("hP%d", c), "", 240, -60, 60);
    }
    for(Long64_t i = 0; i < N; i++)
    {
        getEntry(i);
        int c = EpsClass(eps);
        if(!inD || c < 0 || !ref.count(run))
            continue;
        hE[c].Fill(ExDd);
        if(std::abs(ExDd) < 1)
        {
            hT[c].Fill(dThEl);
            hQ[c].Fill(hQn(run, hQave));
            hP[c].Fill(dPhi);
        }
    }
    std::vector<double> muE(nC), sE(nC), muT(nC), sT(nC), muQ(nC), sQ(nC), muP(nC), sP(nC);
    std::ofstream txt("./Outputs/step7b_veto.txt");
    txt << "# Elastic reference (d-cut, |ExDd|<1), gaussian core per eps class\n"
        << "# eps | ExDd mu sig | dThEl mu sig [deg] | hQn mu sig | dPhi mu sig [deg]\n";
    for(int c = 0; c < nC; c++)
    {
        std::tie(muE[c], sE[c]) = CoreFit(hE[c]);
        std::tie(muT[c], sT[c]) = CoreFit(hT[c]);
        std::tie(muQ[c], sQ[c]) = CoreFit(hQ[c]);
        std::tie(muP[c], sP[c]) = CoreFit(hP[c]);
        txt << Form("%2.0f-%2.0f | %6.3f %5.3f | %6.3f %5.3f | %6.3f %5.3f | %6.2f %5.2f\n", kEpsEdges[c],
                    kEpsEdges[c + 1], muE[c], sE[c], muT[c], sT[c], muQ[c], sQ[c], muP[c], sP[c]);
    }

    // -------------------------------------------- 3) tag + output tree
    TFile fout("./Outputs/step7b.root", "recreate");
    TTree out("Veto", "elastic veto");
    float r2, hqn;
    bool exWin, elTag;
    int run2, entry2;
    float eps2, ExDp2, ExDd2;
    bool inP2, inD2;
    out.Branch("run", &run2);
    out.Branch("entry", &entry2); // (run, entry) = MergerData fRun, fEntry -> usable as a friend/lookup in PostAnalysis
    out.Branch("inP", &inP2);
    out.Branch("inD", &inD2);
    out.Branch("eps", &eps2);
    out.Branch("ExDp", &ExDp2);
    out.Branch("ExDd", &ExDd2);
    out.Branch("hQn", &hqn);
    out.Branch("r2", &r2);
    out.Branch("exWin", &exWin);
    out.Branch("elTag", &elTag);
    // histos
    std::vector<TH1D> hExB, hExA, hExR;
    for(int c = 0; c < nC; c++)
    {
        hExB.emplace_back(Form("hExB%d", c), Form("%.0f#circ #leq #varepsilon < %.0f#circ;E_{x}(^{8}Li) [MeV];Counts / 100 keV", kEpsEdges[c], kEpsEdges[c + 1]), 130, -3, 10);
        hExA.emplace_back(Form("hExA%d", c), "", 130, -3, 10);
        hExR.emplace_back(Form("hExR%d", c), "", 130, -3, 10);
    }
    TH1D hExBall("hExBall", "All #varepsilon;E_{x}(^{8}Li) [MeV];Counts / 100 keV", 130, -3, 10);
    TH1D hExAall("hExAall", "", 130, -3, 10), hExRall("hExRall", "", 130, -3, 10);
    TH2D hTQ_el("hTQ_el", "Elastic d (d cut);#Delta#theta_{heavy}^{el} [#circ];Q_{heavy} / Q_{heavy}^{el}(run)", 100, -5, 5, 100, 0.6, 1.8);
    TH2D hTQ_bd("hTQ_bd", "(d,p) bound states (p cut, E_{x}<2.6);#Delta#theta_{heavy}^{el} [#circ];Q_{heavy} / Q_{heavy}^{el}(run)", 100, -5, 5, 100, 0.6, 1.8);
    TH2D hTQ_sb("hTQ_sb", "(d,p) unbound side band (p cut, 3<E_{x}<4.9);#Delta#theta_{heavy}^{el} [#circ];Q_{heavy} / Q_{heavy}^{el}(run)", 100, -5, 5, 100, 0.6, 1.8);
    TH2D hTQ_w("hTQ_w", "p cut, |E_{x}-5.75|<0.4 (contamination window);#Delta#theta_{heavy}^{el} [#circ];Q_{heavy} / Q_{heavy}^{el}(run)", 100, -5, 5, 100, 0.6, 1.8);
    TH2D hR2Ex("hR2Ex", "p cut;E_{x}(^{8}Li) [MeV];r^{2} (elastic likeness)", 130, -3, 10, 100, 0, 50);
    TH2D hThEx("hThEx", "p cut;E_{x}(^{8}Li) [MeV];#Delta#theta_{heavy}^{el} [#circ]", 130, -3, 10, 100, -5, 5);
    TH2D hQEx("hQEx", "p cut;E_{x}(^{8}Li) [MeV];Q_{heavy} / Q_{heavy}^{el}(run)", 130, -3, 10, 100, 0.6, 1.8);
    // counters per class
    std::vector<double> nElW(nC), nElT(nC), nSB(nC), nSBT(nC), nBd(nC), nBdT(nC), nWin(nC), nWinT(nC), nP(nC), nPT(nC);
    for(Long64_t i = 0; i < N; i++)
    {
        getEntry(i);
        int c = EpsClass(eps);
        run2 = run;
        entry2 = entry;
        inP2 = inP;
        inD2 = inD;
        eps2 = eps;
        ExDp2 = ExDp;
        ExDd2 = ExDd;
        hqn = hQn(run, hQave);
        r2 = 999;
        exWin = false;
        elTag = false;
        if(c >= 0 && hqn > 0 && okH)
        {
            r2 = std::pow((dThEl - muT[c]) / sT[c], 2) + std::pow((hqn - muQ[c]) / sQ[c], 2) +
                 std::pow((dPhi - muP[c]) / sP[c], 2);
            exWin = std::abs(ExDd - muE[c]) < 3 * sE[c];
            elTag = exWin && r2 < r2Cut;
        }
        out.Fill();
        if(c < 0)
            continue;
        if(inD && exWin)
        {
            nElW[c]++;
            nElT[c] += elTag;
        }
        if(!inP)
            continue;
        nP[c]++;
        nPT[c] += elTag;
        hExB[c].Fill(ExDp);
        hExBall.Fill(ExDp);
        (elTag ? hExR[c] : hExA[c]).Fill(ExDp);
        (elTag ? hExRall : hExAall).Fill(ExDp);
        if(ExDp > 3.0 && ExDp < 4.9)
        {
            nSB[c]++;
            nSBT[c] += (r2 < r2Cut); // probability that a genuine unbound (d,p) looks elastic
            hTQ_sb.Fill(dThEl, hqn);
        }
        if(ExDp < 2.6)
        {
            nBd[c]++;
            nBdT[c] += elTag;
            hTQ_bd.Fill(dThEl, hqn);
        }
        if(std::abs(ExDp - 5.75) < 0.4)
        {
            nWin[c]++;
            nWinT[c] += elTag;
            hTQ_w.Fill(dThEl, hqn);
        }
        hR2Ex.Fill(ExDp, std::min(r2, 49.9f));
        hThEx.Fill(ExDp, dThEl);
        hQEx.Fill(ExDp, hqn);
    }
    for(Long64_t i = 0; i < N; i++)
    {
        getEntry(i);
        if(inD && std::abs(ExDd) < 1 && ref.count(run))
            hTQ_el.Fill(dThEl, hQn(run, hQave));
    }

    // -------------------------------------------- 4) table
    txt << "\n# Veto with r2 < " << r2Cut << " and |ExDd-mu| < 3 sigma\n"
        << "# eps | eff(veto) on elastic d-cut | P(r2<cut) for (d,p) side band 3-4.9 MeV | bound states (Ex<2.6) "
           "vetoed | p-cut window |Ex-5.75|<0.4: N before -> after | p cut: N before -> after\n";
    std::cout << "\n eps   | eps_veto(el d) | P_acc(d,p unbound) | bound vetoed | window before->after | p cut before->after\n";
    for(int c = 0; c < nC; c++)
    {
        auto line = Form("%2.0f-%2.0f | %5.3f (N=%5.0f) | %5.3f (N=%4.0f) | %3.0f / %4.0f | %4.0f -> %4.0f | %5.0f -> %5.0f",
                         kEpsEdges[c], kEpsEdges[c + 1], nElT[c] / std::max(1., nElW[c]), nElW[c],
                         nSBT[c] / std::max(1., nSB[c]), nSB[c], nBdT[c], nBd[c], nWin[c], nWin[c] - nWinT[c], nP[c],
                         nP[c] - nPT[c]);
        txt << line << '\n';
        std::cout << line << '\n';
    }

    // contamination estimate in the 5.75 window: N_tag = eff*C + P*S, N = C + S
    txt << "\n# Contamination in the window |Ex-5.75|<0.4 (p cut): C = (Ntag - P N)/(eff - P), residual = C (1-eff)\n"
        << "# eps | N | C (fraction) | real 8Li S | residual contamination after veto (fraction of window after)\n";
    std::cout << "\n eps | window N | contamination C (frac) | genuine S | residual after veto\n";
    for(int c = 0; c < nC; c++)
    {
        double eff = nElT[c] / std::max(1., nElW[c]);
        double P = nSBT[c] / std::max(1., nSB[c]);
        double C = std::max(0., (nWinT[c] - P * nWin[c]) / (eff - P));
        double S = nWin[c] - C;
        double res = C * (1 - eff);
        double after = nWin[c] - nWinT[c];
        auto line = Form("%2.0f-%2.0f | %4.0f | %5.1f (%4.2f) | %5.1f | %5.1f (%4.2f)", kEpsEdges[c], kEpsEdges[c + 1],
                         nWin[c], C, C / std::max(1., nWin[c]), S, res, res / std::max(1., after));
        txt << line << '\n';
        std::cout << line << '\n';
    }

    // ROC scan of the r2 cut
    std::vector<double> cuts {5, 8, 11.3, 15, 20, 30, 40, 50, 80, 150};
    std::vector<double> effS(cuts.size()), accS(cuts.size());
    {
        std::vector<double> nEl(cuts.size()), nSb(cuts.size());
        double dEl = 0, dSb = 0;
        for(Long64_t i = 0; i < N; i++)
        {
            getEntry(i);
            int c = EpsClass(eps);
            double h = hQn(run, hQave);
            if(c < 0 || h < 0)
                continue;
            double rr = std::pow((dThEl - muT[c]) / sT[c], 2) + std::pow((h - muQ[c]) / sQ[c], 2) +
                        std::pow((dPhi - muP[c]) / sP[c], 2);
            bool el = inD && std::abs(ExDd - muE[c]) < 3 * sE[c];
            bool sb = inP && ExDp > 3.0 && ExDp < 4.9;
            dEl += el;
            dSb += sb;
            for(size_t k = 0; k < cuts.size(); k++)
            {
                nEl[k] += el && rr < cuts[k];
                nSb[k] += sb && rr < cuts[k];
            }
        }
        txt << "\n# ROC: r2 cut | veto efficiency on elastic d | fraction of genuine unbound (d,p) vetoed\n";
        for(size_t k = 0; k < cuts.size(); k++)
        {
            effS[k] = nEl[k] / dEl;
            accS[k] = nSb[k] / dSb;
            txt << Form("%6.1f | %5.3f | %5.3f\n", cuts[k], effS[k], accS[k]);
        }
    }

    // -------------------------------------------- 5) figures
    // (a) correlations vs Ex
    auto* c1 = new TCanvas("c1", "", 1500, 450);
    c1->Divide(3, 1);
    c1->cd(1);
    hThEx.Draw("colz");
    c1->cd(2);
    hQEx.Draw("colz");
    c1->cd(3);
    hR2Ex.Draw("colz");
    TLine lc(-3, r2Cut, 10, r2Cut);
    lc.SetLineColor(kRed);
    lc.SetLineStyle(2);
    lc.SetLineWidth(2);
    lc.Draw();
    c1->SaveAs("./Outputs/step7b_heavy_vs_Ex.png");

    auto* c0 = new TCanvas("c0", "", 1500, 500);
    c0->Divide(3, 1);
    for(int k = 1; k <= 3; k++)
    {
        c0->cd(k);
        gPad->SetLeftMargin(0.16);
        gPad->SetBottomMargin(0.14);
    }
    c0->cd(1);
    hCorrT.SetLineWidth(2);
    hCorrT.Draw("hist");
    c0->cd(2);
    hCorrP.SetLineWidth(2);
    hCorrP.Draw("hist");
    c0->cd(3);
    auto* gRoc = new TGraph(cuts.size(), accS.data(), effS.data());
    gRoc->SetTitle("Barrido del corte en r^{2};fracci#acute{o}n de (d,p) no ligados vetados;eficiencia del veto en (d,d)");
    gRoc->SetMarkerStyle(20);
    gRoc->SetLineWidth(2);
    gRoc->Draw("APL");
    for(size_t k = 0; k < cuts.size(); k++)
    {
        auto* l = new TLatex(accS[k] + 0.01, effS[k] - 0.012, Form("%.0f", cuts[k]));
        l->SetTextSize(0.035);
        l->Draw();
    }
    c0->SaveAs("./Outputs/step7b_heavy_angle_bias.png");

    // (b) 2D templates
    auto* c2 = new TCanvas("c2", "", 1300, 1000);
    c2->Divide(2, 2);
    TH2D* hs[4] = {&hTQ_el, &hTQ_bd, &hTQ_sb, &hTQ_w};
    for(int i = 0; i < 4; i++)
    {
        c2->cd(i + 1);
        hs[i]->Draw("colz");
        // 2-sigma ellipse of the elastic reference (eps 20-40 values)
        auto* el = new TEllipse(muT[1], muQ[1], 2 * sT[1], 2 * sQ[1]);
        el->SetFillStyle(0);
        el->SetLineColor(kRed);
        el->SetLineWidth(2);
        el->Draw();
    }
    c2->SaveAs("./Outputs/step7b_templates.png");

    // (c) Ex spectra before / after per eps class
    auto* c3 = new TCanvas("c3", "", 1600, 900);
    c3->Divide(3, 2);
    for(int c = 0; c <= nC; c++)
    {
        c3->cd(c + 1);
        TH1D* b = c < nC ? &hExB[c] : &hExBall;
        TH1D* a = c < nC ? &hExA[c] : &hExAall;
        TH1D* r = c < nC ? &hExR[c] : &hExRall;
        b->SetLineColor(kGray + 2);
        b->SetLineWidth(2);
        a->SetLineColor(kBlue + 1);
        a->SetLineWidth(2);
        r->SetLineColor(kRed + 1);
        r->SetFillColorAlpha(kRed, 0.25);
        b->SetMaximum(1.12 * b->GetMaximum());
        b->Draw("hist");
        r->Draw("hist same");
        a->Draw("hist same");
        if(c == 0)
        {
            auto* leg = new TLegend(0.45, 0.62, 0.89, 0.88);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->AddEntry(b, "corte p (antes)", "l");
            leg->AddEntry(a, "tras veto elastico", "l");
            leg->AddEntry(r, "etiquetados como (d,d)", "f");
            leg->Draw();
        }
    }
    c3->SaveAs("./Outputs/step7b_Ex_before_after.png");

    fout.cd();
    out.Write();
    for(auto* h : hs)
        h->Write();
    hCorrT.Write();
    hCorrP.Write();
    hExBall.Write();
    hExAall.Write();
    hExRall.Write();
    for(int c = 0; c < nC; c++)
    {
        hExB[c].Write();
        hExA[c].Write();
        hExR[c].Write();
    }
    std::cout << "Saved ./Outputs/step7b.root, step7b_*.png, step7b_veto.txt\n";
}
