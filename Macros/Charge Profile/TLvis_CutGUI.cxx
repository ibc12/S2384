// Interactive window to draw the TLvis proton cuts (no commands needed).
//   root -l TLvis_CutGUI.cxx
// One pad per selection: all |eps| + one per |eps| class (TLvis::kEpsEdges in TLvisCuts.h).
// In any pad: toolbar -> "Graphical Cut" (scissors), click the polygon points and DOUBLE CLICK to close it.
// The cut is saved automatically (every 0.5 s the pads are checked) in
//   ./Cuts/TLvis/tlvis_p_all.root  or  tlvis_p_eps<i>.root   (TCutG "CUTG")
// and redrawn in red. Drawing a new one in the same pad overwrites it. Zoom a pad with the mouse on the axes.
// Closing the window ends ROOT.
#include "TApplication.h"
#include "TCanvas.h"
#include "TCutG.h"
#include "TFile.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TList.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTimer.h"

#include <iostream>
#include <vector>

#include "TLvis_DrawPID.cxx"

TCanvas* gCutCanvas {};

void TLvisCheckCuts()
{
    if(!gCutCanvas || !gROOT->GetListOfCanvases()->FindObject(gCutCanvas))
        return;
    for(int bin = -1; bin < TLvis::NEps(); bin++)
    {
        auto* pad = gCutCanvas->GetPad(bin + 2);
        if(!pad)
            continue;
        auto* cut = (TCutG*)pad->GetListOfPrimitives()->FindObject("CUTG");
        if(!cut || cut->GetN() < 4)
            continue;
        // must be closed (the tool closes it on double click)
        int n = cut->GetN();
        if(cut->GetX()[0] != cut->GetX()[n - 1] || cut->GetY()[0] != cut->GetY()[n - 1])
            continue;
        // save
        gSystem->mkdir(TLvis::kCutDir, true);
        auto* out = (TCutG*)cut->Clone("CUTG");
        out->SetVarX("TLvis");
        out->SetVarY("Qtot");
        {
            TFile f(TLvis::CutFile(bin), "recreate");
            out->Write("CUTG");
        }
        std::cout << "Saved " << TLvis::CutFile(bin) << " (" << n << " points)" << std::endl;
        // replace the drawn tool cut by the saved one (red) and remove previous saved drawing
        pad->GetListOfPrimitives()->Remove(cut);
        gROOT->GetListOfSpecials()->Remove(cut);
        if(auto* old = pad->GetListOfPrimitives()->FindObject("savedCut"))
            pad->GetListOfPrimitives()->Remove(old);
        out->SetName("savedCut");
        out->SetLineColor(kRed);
        out->SetLineWidth(2);
        pad->cd();
        out->Draw("same");
        pad->Modified();
        pad->Update();
    }
}

void TLvis_CutGUI()
{
    TLvis_DrawPID(-2); // builds the canvas "cTLvisAll" with all pads and existing cuts
    gCutCanvas = (TCanvas*)gROOT->GetListOfCanvases()->FindObject("cTLvisAll");
    if(!gCutCanvas)
        return;
    gCutCanvas->SetWindowSize(1800, 1050);
    gCutCanvas->SetTitle("TLvis PID: Graphical Cut + double click -> saved automatically");
    // existing cuts: rename so they are not taken as new ones
    for(int bin = -1; bin < TLvis::NEps(); bin++)
        if(auto* pad = gCutCanvas->GetPad(bin + 2))
            for(auto* o : *pad->GetListOfPrimitives())
                if(o->InheritsFrom(TCutG::Class()))
                    ((TCutG*)o)->SetName("savedCut");
    if(!gCutCanvas->GetShowToolBar())
        gCutCanvas->ToggleToolBar();
    gCutCanvas->Update();
    auto* timer = new TTimer("TLvisCheckCuts()", 500);
    timer->TurnOn();
    gCutCanvas->Connect("Closed()", "TApplication", gApplication, "Terminate()");
    std::cout << "\nDraw the cuts with the scissors (Graphical Cut) and double click: they are saved automatically.\n"
              << "Close the window when you are done.\n";
}
