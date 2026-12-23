// Step1b_PIDNoCuts.cxx: Fig. 4 of the report (L1 PID, RawTL vs Qtotal, in eps intervals)
// WITHOUT the PostAnalysis p/d cuts, same style and binning as Step1. Needs Outputs/step1.root (Step1).
#include "TCanvas.h"
#include "TFile.h"
#include "TH2D.h"
#include "TStyle.h"

#include "../../PrettyStyle.C"

void Step1b_PIDNoCuts()
{
    PrettyStyle(false, true);
    gStyle->SetPadRightMargin(0.13);
    TFile f("./Outputs/step1.root");
    auto* c4 = new TCanvas("c4", "PID", 1500, 1000);
    c4->Divide(3, 2);
    const char* n[5] {"hPIDall", "hPID0", "hPID1", "hPID2", "hPID3"};
    for(int i = 0; i < 5; i++)
    {
        c4->cd(i + 1);
        gPad->SetLogz();
        f.Get<TH2D>(n[i])->DrawClone("colz");
    }
    c4->SaveAs("./Outputs/step1_PID_vs_eps_nocuts.png");
}
