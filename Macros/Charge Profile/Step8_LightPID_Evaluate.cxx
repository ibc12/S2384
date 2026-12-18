// =============================================================================
// Step8_LightPID_Evaluate.cxx
// -----------------------------------------------------------------------------
// Figures of merit of the light-only PID methods on the L1 p-cut events,
// per eps class [0,20) [20,40) [40,50) [50,60) [60,75):
//   effGS  : fraction of p-cut events with -1.5 < Ex < 2.6 MeV kept (8Li bound states)
//   effLo  : same for 3.0 < Ex < 4.6 MeV (control: no d there)
//   effHi  : same for 6.6 < Ex < 9.0 MeV (control, mostly p; small d tail)
//   nD     : d counts in the 5.75 MeV structure from a template fit in [3,9] MeV
//            (template = Ex(p hyp.) of elastic d of the d cut, same eps class) + pol2
//   exc    : counts in [5.3,6.2] minus sidebands [4.6,5.1]+[6.4,6.9] (x 0.9)
//   dKeep  : fraction of the elastic d OUTSIDE the p cut (d cut + between cuts)
//            that would pass the selection (if the cut were applied without the p cut)
// The working point of every method is a GLOBAL threshold giving 90% (and 95%)
// efficiency on the clean-p sample (-1.5 < Ex < 4.0, all eps); the per-class
// efficiencies are then measured, not imposed. TMVA scores are out-of-fold.
// Methods: P cut only, z_lQE (standard Q/E_vis, eps-calibrated), z_lQcE (GET deficit
// corrected), z_lgP (per-column gain, median over non-saturated columns),
// zMax = max(z_lgP, z_lQcE), TMVA FIS_Q, BDT_Q, BDT_QS, BDT_QSPC, BDT_S.
// Outputs: ./Outputs/step8_summary.txt, ./Outputs/step8_Ex_before_after.png,
//          ./Outputs/step8_rejection_vs_eff.png, ./Outputs/step8_eval.root
// Usage  : root -l -b -q 'Step8_LightPID_Evaluate.cxx+O'
// =============================================================================
#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TTree.h"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

#include "Step8_LightPID_Common.h"

namespace
{
struct Ev
{
    int cls;
    bool inP, inD;
    double exTL, exDD;
};
struct Method
{
    std::string name, label;
    std::vector<double> score; // larger = more proton-like
};
} // namespace

void Step8_LightPID_Evaluate()
{
    gStyle->SetOptStat(0);
    TFile ff("./Outputs/step8_features.root");
    auto* tf = (TTree*)ff.Get("Feat");
    TFile fc("./Outputs/step8_calib.root");
    TFile fs("./Outputs/step8_scores.root");
    tf->AddFriend((TTree*)fc.Get("Z"));
    tf->AddFriend((TTree*)fs.Get("Scores"));

    std::vector<Method> methods {{"none", "p cut only", {}},
                                 {"z_lQE", "z(Q_{tot}/E_{vis})", {}},
                                 {"z_lQcE", "z(Q_{corr}/E_{vis})", {}},
                                 {"z_lgP", "z(col. gain)", {}},
                                 {"zMax", "max(z_{gain}, z_{Qcorr})", {}},
                                 {"FIS_Q", "Fisher charge", {}},
                                 {"BDT_Q", "BDT charge", {}},
                                 {"BDT_QS", "BDT charge+shape", {}},
                                 {"BDT_QSPC", "BDT charge+shape+PCfit", {}},
                                 {"BDT_S", "BDT shape only", {}}};
    std::map<std::string, double> br;
    for(auto& m : methods)
        if(m.name != "none")
            tf->SetBranchAddress(m.name.c_str(), &br[m.name]);
    double eps, exTL, exDD;
    bool inP, inD;
    tf->SetBranchAddress("eps", &eps);
    tf->SetBranchAddress("exTL", &exTL);
    tf->SetBranchAddress("exDD", &exDD);
    tf->SetBranchAddress("inP", &inP);
    tf->SetBranchAddress("inD", &inD);
    std::vector<Ev> evs;
    for(Long64_t i = 0; i < tf->GetEntries(); i++)
    {
        tf->GetEntry(i);
        evs.push_back({S8::EpsClass(eps), inP, inD, exTL, exDD});
        for(auto& m : methods)
        {
            if(m.name == "none")
                m.score.push_back(1);
            else if(m.name[0] == 'z')
                m.score.push_back(-br[m.name]); // z ~ 0 p, ~ 1 d
            else
                m.score.push_back(br[m.name]);
        }
    }
    const int nC = S8::NClasses();

    // threshold giving a global efficiency eff on the clean-p training sample
    // (cls = -1: all eps classes together -> global threshold; cls = k: only that class)
    auto threshold = [&](const Method& m, double eff, int cls = -1)
    {
        if(m.name == "none")
            return -1e9;
        std::vector<double> s;
        for(size_t i = 0; i < evs.size(); i++)
            if(evs[i].cls >= 0 && (cls < 0 || evs[i].cls == cls) && S8::IsTrainP(evs[i].inP, evs[i].exTL))
                s.push_back(m.score[i]);
        std::sort(s.begin(), s.end());
        return s[std::min(s.size() - 1, (size_t)((1 - eff) * s.size()))];
    };

    // d template per class (elastic d of the d cut, Ex with p hypothesis)
    std::vector<TH1D*> tpl(nC);
    for(int k = 0; k < nC; k++)
    {
        tpl[k] = new TH1D(TString::Format("tpl%d", k), "", 60, 3, 9);
        tpl[k]->SetDirectory(nullptr);
    }
    for(auto& e : evs)
        if(e.cls >= 0 && S8::IsDcut(e.inD, e.exDD))
            tpl[e.cls]->Fill(e.exTL);

    // FOM for one method + threshold
    // thr: one threshold per eps class
    auto evaluate = [&](const Method& m, std::vector<double> thr, std::vector<TH1D*>* hOut = nullptr)
    {
        std::vector<S8::FOM> fom(nC);
        std::vector<double> dAll(nC, 0), dKeep(nC, 0);
        std::vector<TH1D*> h(nC);
        for(int k = 0; k < nC; k++)
        {
            h[k] = new TH1D(TString::Format("hEx_%s_%d_%.3f", m.name.c_str(), k, thr[k]), "", 60, 3, 9);
            h[k]->SetDirectory(nullptr);
        }
        for(size_t i = 0; i < evs.size(); i++)
        {
            auto& e = evs[i];
            if(e.cls < 0)
                continue;
            bool pass = m.score[i] >= thr[e.cls];
            if(S8::IsDnotP(e.inP, e.exDD))
            {
                dAll[e.cls]++;
                dKeep[e.cls] += pass;
            }
            if(!e.inP || !pass)
                continue;
            auto& f = fom[e.cls];
            double x = e.exTL;
            f.nGS += (x > -1.5 && x < 2.6);
            f.nSBlo += (x > 3.0 && x < 4.6);
            f.nSBhi += (x > 6.6 && x < 9.0);
            f.nWin += (x > 5.3 && x < 6.2);
            f.excess -= 0.9 * ((x > 4.6 && x < 5.1) || (x > 6.4 && x < 6.9));
            h[e.cls]->Fill(x);
        }
        for(int k = 0; k < nC; k++)
        {
            auto& f = fom[k];
            double sb = -f.excess / 0.9;
            f.excess += f.nWin;
            f.eExcess = std::sqrt(f.nWin + 0.81 * sb);
            S8::TemplateFit(h[k], tpl[k], f.aTpl, f.eTpl);
            dKeep[k] = dAll[k] > 0 ? dKeep[k] / dAll[k] : 0;
        }
        if(hOut)
            *hOut = h;
        else
            for(auto* x : h)
                delete x;
        return std::make_pair(fom, dKeep);
    };

    // ---------------------------------------------------------------- summary table
    std::ofstream txt("./Outputs/step8_summary.txt");
    std::ostringstream os;
    auto all = [&](double x) { return std::vector<double>(nC, x); };
    auto ref = evaluate(methods[0], all(-1e9)).first;
    os << "Step8 light-only PID: figures of merit per eps class (L1 p-cut events)\n"
       << "effGS/effLo/effHi: fraction kept of p-cut events with Ex in [-1.5,2.6] / [3.0,4.6] / [6.6,9.0] MeV\n"
       << "nD: d counts in the 5.75 MeV structure (template fit [3,9] MeV, +-err); exc: [5.3,6.2] minus sidebands\n"
       << "dKeep: fraction of elastic d outside the p cut passing the selection\n"
       << "Working point: global threshold -> 90% or 95% of clean p (-1.5<Ex<4.0) kept, all eps together\n\n";
    os << "Reference (p cut only):\n";
    for(int k = 0; k < nC; k++)
        os << TString::Format("  eps [%2.0f,%2.0f): NGS=%4.0f  N[3,4.6]=%4.0f  N[6.6,9]=%4.0f  Nwin=%4.0f  nD=%6.1f+-%5.1f  exc=%6.1f+-%5.1f\n",
                              S8::kEpsEdges[k], S8::kEpsEdges[k + 1], ref[k].nGS, ref[k].nSBlo, ref[k].nSBhi, ref[k].nWin,
                              ref[k].aTpl, ref[k].eTpl, ref[k].excess, ref[k].eExcess)
                  .Data();
    std::map<std::string, std::vector<TH1D*>> hSel;
    for(double wp : {0.90, 0.95})
    {
        os << "\n==== Working point: " << wp * 100 << "% clean-p efficiency (global) ====\n";
        os << std::left << std::setw(10) << "method" << " | eps class: effGS  effLo  effHi   nD(+-)      exc(+-)   dKeep\n";
        for(auto& m : methods)
        {
            if(m.name == "none")
                continue;
            auto thr = all(threshold(m, wp));
            std::vector<TH1D*> hh;
            auto [fom, dk] = evaluate(m, thr, &hh);
            if(wp == 0.90)
                hSel[m.name] = hh;
            else
                for(auto* x : hh)
                    delete x;
            for(int k = 0; k < nC; k++)
            {
                auto eff = [](double a, double b) { return b > 0 ? a / b : 0.; };
                os << std::left << std::setw(10) << (k == 0 ? m.name : "")
                   << TString::Format(" | [%2.0f,%2.0f): %5.2f  %5.2f  %5.2f  %6.1f(%4.1f) %6.1f(%4.1f)  %6.4f\n",
                                      S8::kEpsEdges[k], S8::kEpsEdges[k + 1], eff(fom[k].nGS, ref[k].nGS),
                                      eff(fom[k].nSBlo, ref[k].nSBlo), eff(fom[k].nSBhi, ref[k].nSBhi), fom[k].aTpl,
                                      fom[k].eTpl, fom[k].excess, fom[k].eExcess, dk[k])
                          .Data();
            }
        }
    }
    // per-class thresholds (90% of the clean p of EACH eps class): for the best simple methods
    os << "\n==== Per-class thresholds: 90% clean-p (-1.5<Ex<4.0) efficiency in each eps class ====\n";
    os << std::left << std::setw(10) << "method" << " | eps class: effGS  effLo  effHi   nD(+-)      exc(+-)   dKeep\n";
    for(auto& m : methods)
    {
        if(m.name != "z_lgP" && m.name != "zMax" && m.name != "BDT_Q" && m.name != "BDT_QS")
            continue;
        std::vector<double> thr(nC);
        for(int k = 0; k < nC; k++)
            thr[k] = threshold(m, 0.90, k);
        auto [fom, dk] = evaluate(m, thr);
        for(int k = 0; k < nC; k++)
        {
            auto eff = [](double a, double b) { return b > 0 ? a / b : 0.; };
            os << std::left << std::setw(10) << (k == 0 ? m.name : "")
               << TString::Format(" | [%2.0f,%2.0f): %5.2f  %5.2f  %5.2f  %6.1f(%4.1f) %6.1f(%4.1f)  %6.4f\n",
                                  S8::kEpsEdges[k], S8::kEpsEdges[k + 1], eff(fom[k].nGS, ref[k].nGS),
                                  eff(fom[k].nSBlo, ref[k].nSBlo), eff(fom[k].nSBhi, ref[k].nSBhi), fom[k].aTpl, fom[k].eTpl,
                                  fom[k].excess, fom[k].eExcess, dk[k])
                      .Data();
        }
    }
    txt << os.str();
    txt.close();
    std::cout << os.str();

    // ---------------------------------------------------------------- Ex spectra before / after
    std::vector<TH1D*> hRef;
    evaluate(methods[0], all(-1e9), &hRef);
    auto* c1 = new TCanvas("c1", "Ex", 1800, 700);
    c1->Divide(5, 1);
    std::vector<std::pair<std::string, int>> show {{"z_lQE", kAzure + 2}, {"z_lgP", kGreen + 2}, {"BDT_QS", kRed + 1}};
    for(int k = 0; k < nC; k++)
    {
        c1->cd(k + 1);
        hRef[k]->SetTitle(TString::Format("p cut, %g#circ#leq#varepsilon<%g#circ;E_{x}(^{8}Li) [MeV];Counts / 100 keV",
                                          S8::kEpsEdges[k], S8::kEpsEdges[k + 1]));
        hRef[k]->SetLineColor(kBlack);
        hRef[k]->SetLineWidth(2);
        hRef[k]->SetMinimum(0);
        hRef[k]->Draw("hist");
        auto* leg = new TLegend(0.12, 0.65, 0.6, 0.89);
        leg->SetTextSize(0.035);
        leg->AddEntry(hRef[k], "p cut only", "l");
        for(auto& [n, col] : show)
        {
            auto* h = hSel[n][k];
            h->SetLineColor(col);
            h->SetLineWidth(2);
            h->Draw("hist same");
            leg->AddEntry(h, (n + " (90% p)").c_str(), "l");
        }
        leg->Draw();
    }
    c1->SaveAs("./Outputs/step8_Ex_before_after.png");

    // ---------------------------------------------------------------- residual d vs p efficiency (scan)
    auto* c2 = new TCanvas("c2", "scan", 1800, 700);
    c2->Divide(5, 1);
    std::vector<std::pair<std::string, int>> scanM {
        {"z_lQE", kAzure + 2}, {"z_lQcE", kCyan + 2}, {"z_lgP", kGreen + 2}, {"zMax", kOrange + 7},
        {"BDT_Q", kMagenta + 1}, {"BDT_QS", kRed + 1},  {"BDT_S", kGray + 2}};
    TFile fo("./Outputs/step8_eval.root", "recreate");
    std::vector<std::vector<TGraph*>> gs(nC);
    std::vector<TLegend*> legs(nC, nullptr);
    for(auto& [n, col] : scanM)
    {
        std::string nm = n;
        auto it = std::find_if(methods.begin(), methods.end(), [&](const Method& m) { return m.name == nm; });
        std::vector<TGraph*> g(nC);
        for(int k = 0; k < nC; k++)
        {
            g[k] = new TGraph();
            g[k]->SetName(TString::Format("scan_%s_%d", n.c_str(), k));
            g[k]->SetLineColor(col);
            g[k]->SetMarkerColor(col);
            g[k]->SetLineWidth(2);
            g[k]->SetMarkerStyle(20);
            g[k]->SetMarkerSize(0.6);
        }
        for(double wp : {0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.93, 0.95, 0.97, 0.99})
        {
            auto [fom, dk] = evaluate(*it, all(threshold(*it, wp)));
            for(int k = 0; k < nC; k++)
                if(ref[k].nGS > 0 && ref[k].aTpl > 0)
                    // x: efficiency on p-cut events 3 < Ex < 4.6 + bound states (more stats at high eps)
                    g[k]->AddPoint((fom[k].nGS + fom[k].nSBlo) / (ref[k].nGS + ref[k].nSBlo), fom[k].aTpl / ref[k].aTpl);
        }
        for(int k = 0; k < nC; k++)
        {
            c2->cd(k + 1);
            if(!legs[k])
            {
                gPad->DrawFrame(0.4, 0, 1.02, 1.1,
                                TString::Format("%g#circ#leq#varepsilon<%g#circ;p efficiency (E_{x}<4.6, p cut);d in "
                                                "5.75 peak / before",
                                                S8::kEpsEdges[k], S8::kEpsEdges[k + 1]));
                legs[k] = new TLegend(0.15, 0.55, 0.6, 0.89);
                legs[k]->SetTextSize(0.035);
            }
            g[k]->Draw("lp");
            legs[k]->AddEntry(g[k], n.c_str(), "lp");
            g[k]->Write();
        }
    }
    for(int k = 0; k < nC; k++)
    {
        c2->cd(k + 1);
        legs[k]->Draw();
    }
    c2->SaveAs("./Outputs/step8_rejection_vs_eff.png");
    fo.Close();
}
