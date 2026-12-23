// PID of the L1 events in TLvis (x) vs Qtot (y), to draw the proton cuts by hand.
//
// Usage (interactive ROOT, from Macros/Charge Profile):
//   root -l TLvis_DrawPID.cxx            -> all |eps|                  (bin = -1)
//   root -l 'TLvis_DrawPID.cxx(2)'       -> |eps| class 2 (TLvis::kEpsEdges in TLvisCuts.h: 0-20-40-50-60-75)
//   root -l 'TLvis_DrawPID.cxx(-2)'      -> overview of every class with their saved cuts (no drawing)
// Then, in the canvas: View -> Toolbar -> "Graphical Cut" (scissors), click the points of the
// polygon and double click to close it. Save it with
//   SaveCut()      (all |eps|)    or    SaveCut(2)   (class 2)
// It is written as TCutG "CUTG" in ./Cuts/TLvis/tlvis_p_all.root or tlvis_p_eps<i>.root
// (readable by ActRoot::CutsManager). If a cut already exists it is drawn on top.
// After the cuts: TLvis_MakeTree.cxx("all") or ("eps"), then Fit_lDependent_TLvis / Ang_lDependent_TLvis.
#include "TCanvas.h"
#include "TCutG.h"
#include "TFile.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

#include <iostream>

#include "ActMergerData.h"
#include "ActModularData.h"

#include "ROOT/RDataFrame.hxx"

#include "../../PrettyStyle.C"
#include "TLvisCuts.h"

TH2D* BuildPID(int bin, const std::vector<TLvis::Info>& info)
{
    TString t = bin < 0 ? TString("L1, all |#varepsilon|")
                        : TString::Format("L1, %.0f #leq |#varepsilon| < %.0f#circ", TLvis::kEpsEdges[bin], TLvis::kEpsEdges[bin + 1]);
    auto* h = new TH2D(TString::Format("hPID_TLvis_%d", bin), t + ";TL_{vis} [mm];Q_{total} [au]", 500, 0, 250, 400, 0, 4e5);
    for(const auto& in : info)
        if(in.TLvis >= 0 && (bin < 0 || TLvis::EpsBin(in.eps) == bin))
            h->Fill(in.TLvis, in.Qtot);
    return h;
}

void DrawLabel(int bin) // PrettyStyle hides the titles
{
    auto* l = new TLatex(0.2, 0.85, bin < 0 ? "all eps"
                                              : TString::Format("%.0f-%.0f deg", TLvis::kEpsEdges[bin],
                                                                TLvis::kEpsEdges[bin + 1])
                                                    .Data());
    l->SetNDC();
    l->SetTextSize(0.05);
    l->Draw();
}

void TLvis_DrawPID(int bin = -1)
{
    PrettyStyle(false, true);
    gStyle->SetPadRightMargin(0.13);
    // L1 events of the current PostAnalysis preprocess (filtered), as Pipe1 selects them
    static std::vector<TLvis::Info> info; // kept between calls in the same session
    if(info.empty())
    {
        auto aux = TLvis::ReadInfo();
        ROOT::RDataFrame df {"PreProcessed_Tree", "../../PostAnalysis/Outputs/tree_preprocess_F_7Li.root"};
        df.Foreach(
            [&](ActRoot::MergerData& m, ActRoot::ModularData& mod)
            {
                if((mod.Get("GATCONF") == 8) && (m.fLightIdx != -1))
                    info.push_back(TLvis::MakeInfo(aux, m.fRun, m.fEntry, m.fLight.fTL, m.fLight.fRawTL, m.fLight.fQtotal));
            },
            {"MergerData", "ModularData"});
    }
    std::cout << "L1 events: " << info.size() << '\n';
    if(bin >= TLvis::NEps())
    {
        std::cout << "bin must be -1 (all), -2 (overview) or 0.." << TLvis::NEps() - 1 << '\n';
        return;
    }
    if(bin == -2) // overview
    {
        auto* c = new TCanvas("cTLvisAll", "TLvis PID per |eps| class", 1500, 900);
        c->DivideSquare(TLvis::NEps() + 1);
        for(int i = -1; i < TLvis::NEps(); i++)
        {
            c->cd(i + 2);
            gPad->SetLogz();
            BuildPID(i, info)->Draw("colz");
            DrawLabel(i);
            if(auto* cut = TLvis::ReadCut(TLvis::CutFile(i)))
            {
                cut->SetLineColor(kRed);
                cut->SetLineWidth(2);
                cut->Draw("same");
            }
        }
        return;
    }
    auto* c = new TCanvas(TString::Format("cTLvis_%d", bin), "TLvis PID", 1000, 800);
    c->SetLogz();
    BuildPID(bin, info)->Draw("colz");
    DrawLabel(bin);
    if(auto* cut = TLvis::ReadCut(TLvis::CutFile(bin)))
    {
        cut->SetLineColor(kRed);
        cut->SetLineWidth(2);
        cut->Draw("same");
        std::cout << "Existing cut drawn: " << TLvis::CutFile(bin) << '\n';
    }
    c->ToggleToolBar();
    std::cout << "Draw the cut (Graphical Cut, scissors) and then:  SaveCut(" << (bin < 0 ? "" : TString::Format("%d", bin))
              << ")\n";
}

void SaveCut(int bin = -1)
{
    auto* cut = (TCutG*)gROOT->GetListOfSpecials()->FindObject("CUTG");
    if(!cut)
    {
        std::cout << "SaveCut(): no CUTG found. Draw it first with the Graphical Cut tool\n";
        return;
    }
    gSystem->mkdir(TLvis::kCutDir, true);
    auto file = TLvis::CutFile(bin);
    auto* out = (TCutG*)cut->Clone("CUTG");
    out->SetVarX("TLvis");
    out->SetVarY("Qtot");
    TFile f(file, "recreate");
    out->Write("CUTG");
    f.Close();
    std::cout << "Saved " << file << " (" << out->GetN() << " points)\n";
    // remove it from the specials so the next drawn cut is a new one
    gROOT->GetListOfSpecials()->Remove(cut);
}
