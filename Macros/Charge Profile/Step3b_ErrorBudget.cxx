// =============================================================================
// Step3b_ErrorBudget.cxx
// -----------------------------------------------------------------------------
// Why does a better range not improve the L1 Ex resolution?
// For each proton of the "core" selection we compute numerically
//    dEx/dR      [keV/mm]  and   dEx/dtheta [keV/deg]
// and compare:
//    - the event-by-event spread between range estimators, rms(R_1/2 - TL),
//      which bounds the range uncertainty (both estimators carry it)
//    - the angular uncertainty required to explain the observed sigma_gs
// Input : ./Outputs/step2_fits.root
// Output: ./Outputs/step3b_error_budget.png, printout
// =============================================================================
#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TTree.h"

#include <iostream>

#include "../../PrettyStyle.C"
#include "ChargeProfileUtils.h"

void Step3b_ErrorBudget()
{
    PrettyStyle(false, true);
    TFile fin("./Outputs/step2_fits.root");
    auto* t = (TTree*)fin.Get("Fits");
    double TL, RHalf, theta, rpx, eps, chi2, chi2D, exTL, R;
    bool ok, inP;
    t->SetBranchAddress("TL", &TL);
    t->SetBranchAddress("RHalf_AR", &RHalf);
    t->SetBranchAddress("R_AR", &R);
    t->SetBranchAddress("theta", &theta);
    t->SetBranchAddress("rpx", &rpx);
    t->SetBranchAddress("eps", &eps);
    t->SetBranchAddress("chi2_AR", &chi2);
    t->SetBranchAddress("chi2D_AR", &chi2D);
    t->SetBranchAddress("ok_AR", &ok);
    t->SetBranchAddress("inP", &inP);
    t->SetBranchAddress("exTL", &exTL);
    CP::ExCalculator exc;
    auto* hdR = new TH1D("hdR", "Core p;R_{1/2} - TL [mm];Counts", 100, -6, 6);
    auto* hdEx = new TH1D("hdEx", "Core p;E_{x}(R_{1/2}) - E_{x}(TL) [keV];Counts", 100, -150, 150);
    auto* hSR = new TH2D("hSR", "Core p, g.s. region;#theta_{lab} [#circ];dE_{x}/dR [keV/mm]", 60, 90, 180, 100, 0, 100);
    auto* hST = new TH2D("hST", "Core p, g.s. region;#theta_{lab} [#circ];|dE_{x}/d#theta| [keV/#circ]", 60, 90, 180, 100, 0,
                         300);
    double sR = 0, sT = 0;
    int n = 0;
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        if(!(inP && ok && eps < 20 && chi2 < 0.06 && chi2 < chi2D))
            continue;
        hdR->Fill(RHalf - TL);
        hdEx->Fill(1e3 * (exc.Ex(RHalf, theta, rpx) - exTL));
        if(std::abs(exTL) > 0.4) // g.s. region only for the derivatives
            continue;
        double dR = 1e3 * (exc.Ex(TL + 0.5, theta, rpx) - exc.Ex(TL - 0.5, theta, rpx));
        double dT = 1e3 * (exc.Ex(TL, theta + 0.5, rpx) - exc.Ex(TL, theta - 0.5, rpx));
        hSR->Fill(theta, std::abs(dR));
        hST->Fill(theta, std::abs(dT));
        sR += std::abs(dR);
        sT += std::abs(dT);
        n++;
    }
    sR /= n;
    sT /= n;
    double rmsR = hdR->GetRMS();
    std::cout << "Core events: " << hdR->GetEntries() << "  (g.s. region: " << n << ")\n";
    std::cout << "rms(R_1/2 - TL)                 = " << rmsR << " mm\n";
    std::cout << "rms(Ex(R_1/2) - Ex(TL))          = " << hdEx->GetRMS() << " keV\n";
    std::cout << "<|dEx/dR|>  (g.s.)               = " << sR << " keV/mm\n";
    std::cout << "<|dEx/dtheta|> (g.s.)            = " << sT << " keV/deg\n";
    std::cout << "Range contribution if sigma_R = 1 mm : " << sR << " keV\n";
    std::cout << "sigma_theta needed for 120 keV alone : " << 120. / sT << " deg\n";

    auto* c = new TCanvas("c", "budget", 1500, 900);
    c->Divide(2, 2);
    c->cd(1);
    hdR->Draw();
    c->cd(2);
    hdEx->Draw();
    c->cd(3);
    hSR->Draw("colz");
    c->cd(4);
    hST->Draw("colz");
    c->SaveAs("./Outputs/step3b_error_budget.png");
}
