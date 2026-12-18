// =============================================================================
// Step8_LightPID_Overtraining.cxx
// -----------------------------------------------------------------------------
// Overtraining check of the Step8 TMVA models: for every variant and fold,
// compares the classifier output of the TMVA training and test samples
// (Kolmogorov-Smirnov probability, signal and background, event weights used)
// and the signal efficiency / background acceptance at the training-sample cut
// that keeps 90% of the signal.
// Output: ./Outputs/step8_overtraining.png and printout (appended to
//         ./Outputs/step8_overtraining.txt)
// Usage : root -l -b -q 'Step8_LightPID_Overtraining.cxx+O'
// =============================================================================
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TKey.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TTree.h"

#include <fstream>
#include <algorithm>
#include <iostream>

namespace
{
// TMVA nests the dataset directory (named after the DataLoader path): find the tree recursively
TTree* FindTree(TDirectory* d, const char* name)
{
    if(auto* t = dynamic_cast<TTree*>(d->Get(name)))
        return t;
    for(auto* k : *d->GetListOfKeys())
    {
        auto* key = (TKey*)k;
        if(std::string(key->GetClassName()) == "TDirectoryFile")
            if(auto* t = FindTree((TDirectory*)key->ReadObj(), name))
                return t;
    }
    return nullptr;
}
} // namespace

void Step8_LightPID_Overtraining()
{
    gStyle->SetOptStat(0);
    std::vector<std::string> variants {"BDT_Q", "FIS_Q", "BDT_QS", "BDT_QSPC", "BDT_S"};
    std::ofstream txt("./Outputs/step8_overtraining.txt");
    auto* c = new TCanvas("c", "overtraining", 2000, 800);
    c->Divide(5, 2);
    int pad = 1;
    for(auto& v : variants)
        for(int fold = 0; fold < 2; fold++)
        {
            TFile f(TString::Format("./Outputs/step8_tmva_%s_fold%d.root", v.c_str(), fold));
            auto* tr = FindTree(&f, "TrainTree");
            auto* te = FindTree(&f, "TestTree");
            if(!tr || !te)
                continue;
            // histogram range from the actual score range (avoid under/overflow)
            double lo = std::min(tr->GetMinimum(v.c_str()), te->GetMinimum(v.c_str()));
            double hi = std::max(tr->GetMaximum(v.c_str()), te->GetMaximum(v.c_str()));
            double mg = 0.01 * (hi - lo);
            lo -= mg;
            hi += mg;
            TH1D* h[4];
            f.cd(); // histograms must live in the current directory for TTree::Project
            const char* nm[4] {"trS", "trB", "teS", "teB"};
            for(int i = 0; i < 4; i++)
            {
                h[i] = new TH1D(TString::Format("%s_%s_%d", nm[i], v.c_str(), fold), "", 50, lo, hi);
                h[i]->Sumw2();
                auto* t = i < 2 ? tr : te;
                t->Project(h[i]->GetName(), v.c_str(), TString::Format("weight*(className==\"%s\")", i % 2 == 0 ? "Signal" : "Background"));
                h[i]->SetDirectory(nullptr);
                h[i]->Scale(1. / h[i]->Integral());
            }
            double ksS = h[0]->KolmogorovTest(h[2]), ksB = h[1]->KolmogorovTest(h[3]);
            // cut at 90% (weighted) signal efficiency in the training sample, computed unbinned
            auto collect = [&](TTree* t, bool sig)
            {
                std::vector<std::pair<double, double>> sw;
                t->Draw(TString::Format("%s:weight", v.c_str()),
                        TString::Format("className==\"%s\"", sig ? "Signal" : "Background"), "goff");
                for(Long64_t k = 0; k < t->GetSelectedRows(); k++)
                    sw.push_back({t->GetV1()[k], t->GetV2()[k]});
                return sw;
            };
            auto trS = collect(tr, true), trB = collect(tr, false), teS = collect(te, true), teB = collect(te, false);
            std::sort(trS.begin(), trS.end());
            double wTot = 0, acc = 0, cut = trS.front().first;
            for(auto& x : trS)
                wTot += x.second;
            for(auto it = trS.rbegin(); it != trS.rend(); ++it)
            {
                acc += it->second;
                if(acc >= 0.90 * wTot)
                {
                    cut = it->first;
                    break;
                }
            }
            auto frac = [cut](const std::vector<std::pair<double, double>>& sw)
            {
                double a = 0, b = 0;
                for(auto& x : sw)
                {
                    b += x.second;
                    if(x.first >= cut)
                        a += x.second;
                }
                return b > 0 ? a / b : 0.;
            };
            TString line = TString::Format("%-9s fold %d: KS(S) = %.3f  KS(B) = %.3f | at cut %.3f: effS train %.3f test %.3f, "
                                           "accB train %.4f test %.4f",
                                           v.c_str(), fold, ksS, ksB, cut, frac(trS), frac(teS), frac(trB), frac(teB));
            std::cout << line << '\n';
            txt << line << '\n';
            c->cd(pad++);
            gPad->SetLogy();
            h[0]->SetTitle(TString::Format("%s fold %d;score;norm.", v.c_str(), fold));
            h[0]->SetLineColor(kRed + 1);
            h[1]->SetLineColor(kBlue + 1);
            h[2]->SetMarkerColor(kRed + 1);
            h[3]->SetMarkerColor(kBlue + 1);
            h[2]->SetMarkerStyle(20);
            h[3]->SetMarkerStyle(20);
            h[0]->SetMinimum(1e-4);
            h[0]->Draw("hist");
            h[1]->Draw("hist same");
            h[2]->Draw("p same");
            h[3]->Draw("p same");
            auto* l = new TLegend(0.15, 0.7, 0.6, 0.89);
            l->SetTextSize(0.04);
            l->AddEntry(h[0], "p train", "l");
            l->AddEntry(h[2], "p test", "p");
            l->AddEntry(h[1], "d train", "l");
            l->AddEntry(h[3], "d test", "p");
            l->Draw();
        }
    c->SaveAs("./Outputs/step8_overtraining.png");
}
