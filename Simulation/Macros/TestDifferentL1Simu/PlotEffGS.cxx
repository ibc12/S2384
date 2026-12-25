// g.s. efficiency (theta CM) in one pad: original do_simuL1, original + |eps| < 60 deg and official 2D PID cut
// Usage: root -l PlotEffGS.cxx
#include "TCanvas.h"
#include "TEfficiency.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "TStyle.h"

#include <string>
#include <vector>

TEfficiency* GetEff(const std::string& file, const std::string& name)
{
    auto* f {TFile::Open(file.c_str())};
    if(!f || f->IsZombie())
        return nullptr;
    auto* e {f->Get<TEfficiency>("effCM")};
    if(!e)
        return nullptr;
    e = (TEfficiency*)e->Clone(name.c_str());
    e->SetDirectory(nullptr);
    f->Close();
    return e;
}

void PlotEffGS()
{
    gStyle->SetOptStat(0);
    struct Item
    {
        std::string file, name, label;
        int color, marker;
    };
    std::vector<Item> items {
        {"./Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_0_pPS_0_L1.root", "effOrig", "Original (do_simuL1)", kBlack, 20},
        {"./Outputs/variants/v_eps60_Ex_0.root", "effEps60", "Original + |#varepsilon| < 60#circ", kAzure + 1, 21},
        {"./Outputs/variants/v_pidRawTL2D_Ex_0.root", "effPID2D", "Corte PID 2D (RawTL_{vis}, Q_{tot})", kRed + 1,
         22},
    };

    auto* c {new TCanvas("cEffGS", "g.s. efficiency", 900, 650)};
    c->SetGrid();
    auto* leg {new TLegend(0.55, 0.72, 0.88, 0.88)};
    leg->SetBorderSize(0);
    bool first {true};
    for(auto& it : items)
    {
        auto* e {GetEff(it.file, it.name)};
        if(!e)
        {
            std::cout << "Missing " << it.file << '\n';
            continue;
        }
        e->SetLineColor(it.color);
        e->SetMarkerColor(it.color);
        e->SetMarkerStyle(it.marker);
        e->SetMarkerSize(0.6);
        e->SetTitle("g.s. 7Li(d,p) L1;#theta_{CM} [#circ];#epsilon");
        e->Draw(first ? "ap" : "p same");
        if(first)
        {
            gPad->Update();
            auto* g {e->GetPaintedGraph()};
            g->GetXaxis()->SetLimits(0, 22);
            g->SetMinimum(0);
            g->SetMaximum(0.6);
            gPad->Update();
        }
        first = false;
        leg->AddEntry(e, it.label.c_str(), "lp");
    }
    // range used in Fits/7Li_dp_testL1/Ang_lDependent.cxx for g0
    auto* box {new TBox(7, 0, 15.5, 0.6)};
    box->SetFillColorAlpha(kGray, 0.25);
    box->Draw();
    leg->AddEntry(box, "Rango Ang L1 (7-15.5#circ)", "f");
    leg->Draw();
    c->SaveAs("./Outputs/analysis/eff_gs_orig_eps60_pid2D.png");
    c->SaveAs("./Outputs/analysis/eff_gs_orig_eps60_pid2D.root");
}
