// =============================================================================
// Step16_SigmaEps.cxx
// -----------------------------------------------------------------------------
// Does fixing the sigma of the SRIM (x) Gauss fit to a function sigma(eps) help
//   (a) the p/d separation by profile shape, and
//   (b) the resolution of g0 / g1 in Ex(R_half) ?
// Pad-column (PC) profile only. Three variants:
//   free : sigma free (as Step2/Step14)
//   fixC : common sigma(eps) = median sigma_p of the P-truth (both hypotheses)
//   fixS : per-species sigma_h(eps) = median sigma_p of P-truth (p hyp.),
//          median sigma_d of D-truth (d hyp.)
// sigma(eps) tables: medians of the free fits in step14_data.root, 5 deg bins of |eps|
// (only good fits chi2 < 0.06), linearly interpolated.
// part 0: refit all L1 -> ./Outputs/step16_data.root
// part 1: analysis    -> ./Outputs/step16_summary.txt, step16_*.png
// =============================================================================
#include "ActMergerData.h"

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TTree.h"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>

#include "ChargeProfileUtils.h"

namespace S16
{
const int nB = 15; // 5 deg bins of |eps| (0..75)
double tabP[nB], tabD[nB];
double Interp(const double* tab, double eps)
{
    double x = eps / 5. - 0.5;
    if(x <= 0)
        return tab[0];
    int i = std::min(nB - 2, int(x));
    double f = std::min(1., x - i);
    return tab[i] * (1 - f) + tab[i + 1] * f;
}
double Median(std::vector<double> v)
{
    if(v.empty())
        return -1;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}
void BuildTables()
{
    TFile f("./Outputs/step14_data.root");
    auto* t = f.Get<TTree>("D");
    bool pT, dT;
    double eps, sp, sd, cp, cd;
    t->SetBranchAddress("pT", &pT);
    t->SetBranchAddress("dT", &dT);
    t->SetBranchAddress("eps", &eps);
    t->SetBranchAddress("sig_PC_p", &sp);
    t->SetBranchAddress("sig_PC_d", &sd);
    t->SetBranchAddress("chi2_PC_p", &cp);
    t->SetBranchAddress("chi2_PC_d", &cd);
    std::vector<double> vp[nB], vd[nB];
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        int b = std::min(nB - 1, int(eps / 5));
        if(pT && cp < 0.06)
            vp[b].push_back(sp);
        if(dT && cd < 0.06)
            vd[b].push_back(sd);
    }
    for(int b = 0; b < nB; b++)
    {
        tabP[b] = vp[b].size() >= 20 ? Median(vp[b]) : tabP[b - 1];
        tabD[b] = vd[b].size() >= 20 ? Median(vd[b]) : tabD[b - 1];
    }
}

// 3 gauss + linear, as Step3_ExComparison
struct PeakFit
{
    double mu[3] {}, emu[3] {}, sg[3] {}, esg[3] {};
    bool ok {};
};
PeakFit FitPeaks(TH1D* h)
{
    PeakFit r;
    TF1 f(TString::Format("f_%s", h->GetName()),
          "[0]*TMath::Gaus(x,[1],[2])+[3]*TMath::Gaus(x,[4],[5])+[6]*TMath::Gaus(x,[7],[8])+[9]+[10]*x", -1.3, 3.0);
    double hmax = h->GetMaximum();
    f.SetParameters(hmax, -0.1, 0.2, hmax * 0.5, 0.9, 0.2, hmax * 0.7, 2.15, 0.2, 0, 0);
    f.SetParLimits(1, -0.6, 0.4);
    f.SetParLimits(4, 0.6, 1.4);
    f.SetParLimits(7, 1.8, 2.6);
    for(int k : {2, 5, 8})
        f.SetParLimits(k, 0.05, 0.6);
    for(int k : {0, 3, 6})
        f.SetParLimits(k, 0, 10 * hmax + 10);
    auto res = h->Fit(&f, "QRLS0");
    r.ok = res.Get() && res->IsValid();
    for(int k = 0; k < 3; k++)
    {
        r.mu[k] = f.GetParameter(1 + 3 * k);
        r.emu[k] = f.GetParError(1 + 3 * k);
        r.sg[k] = f.GetParameter(2 + 3 * k);
        r.esg[k] = f.GetParError(2 + 3 * k);
    }
    return r;
}
} // namespace S16

void Step16_SigmaEps(int part = -1)
{
    using namespace S16;
    BuildTables();
    const int nM = 3;
    const char* mN[nM] {"free", "fixC", "fixS"};
    const char* mL[nM] {"#sigma libre", "#sigma(#varepsilon) com#acute{u}n", "#sigma_{h}(#varepsilon) por especie"};

    // ======================================================== part 0: refit
    if(part <= 0)
    {
        // truth tags from Step14
        std::map<std::pair<int, int>, std::pair<bool, bool>> tag;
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
                tag[{run, entry}] = {pT, dT};
            }
        }
        CP::ExCalculator exc("7Li", "d", "p", "1H");
        ActPhysics::SRIM srimD;
        srimD.ReadTable("d", CP::kSRIMDir + "2H_900mb_CF4_95-5.txt");
        CP::BraggModel modP(exc.GetSRIM(), "p");
        CP::BraggModel modD(&srimD, "d");

        TFile fin(CP::kSkimFile);
        auto* t = (TTree*)fin.Get("L1");
        ActRoot::MergerData* m = nullptr;
        std::vector<float>*vx = 0, *vy = 0, *vz = 0, *vq = 0, *lp = 0, *ld = 0;
        std::vector<bool>* vs = 0;
        bool inP, inD;
        t->SetBranchAddress("MergerData", &m);
        t->SetBranchAddress("vx", &vx);
        t->SetBranchAddress("vy", &vy);
        t->SetBranchAddress("vz", &vz);
        t->SetBranchAddress("vq", &vq);
        t->SetBranchAddress("vsat", &vs);
        t->SetBranchAddress("linePoint", &lp);
        t->SetBranchAddress("lineDir", &ld);
        t->SetBranchAddress("inP", &inP);
        t->SetBranchAddress("inD", &inD);

        TFile fo("./Outputs/step16_data.root", "recreate");
        TTree out("S", "PC fits with free / fixed sigma(eps)");
        int run, entry;
        bool bP, bD, pT, dT;
        double eps, theta, rpx, TL, exTL;
        double sP[nM], sD[nM], cP[nM], cD[nM], AP[nM], AD[nM], RP[nM], RHP[nM], exR[nM], exRH[nM];
        bool okP[nM], okD[nM];
        out.Branch("run", &run);
        out.Branch("entry", &entry);
        out.Branch("inP", &bP);
        out.Branch("inD", &bD);
        out.Branch("pT", &pT);
        out.Branch("dT", &dT);
        out.Branch("eps", &eps);
        out.Branch("theta", &theta);
        out.Branch("rpx", &rpx);
        out.Branch("TL", &TL);
        out.Branch("exTL", &exTL);
        for(int k = 0; k < nM; k++)
        {
            out.Branch(Form("okP_%s", mN[k]), &okP[k]);
            out.Branch(Form("okD_%s", mN[k]), &okD[k]);
            out.Branch(Form("sigP_%s", mN[k]), &sP[k]);
            out.Branch(Form("sigD_%s", mN[k]), &sD[k]);
            out.Branch(Form("chi2P_%s", mN[k]), &cP[k]);
            out.Branch(Form("chi2D_%s", mN[k]), &cD[k]);
            out.Branch(Form("AP_%s", mN[k]), &AP[k]);
            out.Branch(Form("AD_%s", mN[k]), &AD[k]);
            out.Branch(Form("RP_%s", mN[k]), &RP[k]);
            out.Branch(Form("RHalfP_%s", mN[k]), &RHP[k]);
            out.Branch(Form("exR_%s", mN[k]), &exR[k]);
            out.Branch(Form("exRHalf_%s", mN[k]), &exRH[k]);
        }
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            if(vx->size() < 5)
                continue;
            auto tr = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld);
            run = m->fRun;
            entry = m->fEntry;
            bP = inP;
            bD = inD;
            auto it = tag.find({run, entry});
            pT = it != tag.end() && it->second.first;
            dT = it != tag.end() && it->second.second;
            eps = tr.eps;
            theta = m->fThetaLight;
            rpx = m->fRP.X();
            TL = m->fLight.fTL;
            exTL = exc.Ex(TL, theta, rpx);
            auto h = CP::PadColumnProfile(tr, 1.0, nullptr);
            double sp = Interp(tabP, eps), sd = Interp(tabD, eps);
            CP::FitResult rp[nM], rd[nM];
            rp[0] = CP::FitProfile(h, modP, TL);
            rd[0] = CP::FitProfile(h, modD, TL);
            rp[1] = CP::FitProfile(h, modP, TL, 15., false, sp);
            rd[1] = CP::FitProfile(h, modD, TL, 15., false, sp);
            rp[2] = rp[1];
            rd[2] = CP::FitProfile(h, modD, TL, 15., false, sd);
            for(int k = 0; k < nM; k++)
            {
                okP[k] = rp[k].ok;
                okD[k] = rd[k].ok;
                sP[k] = rp[k].sigma;
                sD[k] = rd[k].sigma;
                cP[k] = rp[k].chi2n;
                cD[k] = rd[k].chi2n;
                AP[k] = rp[k].A;
                AD[k] = rd[k].A;
                RP[k] = rp[k].R;
                RHP[k] = rp[k].rHalf;
                exR[k] = rp[k].A > 0 ? exc.Ex(rp[k].R, theta, rpx) : -999;
                exRH[k] = rp[k].A > 0 ? exc.Ex(rp[k].rHalf, theta, rpx) : -999;
            }
            out.Fill();
            if(i % 5000 == 0)
                std::cout << "  " << i << " / " << t->GetEntries() << '\n';
        }
        fo.cd();
        out.Write();
        fo.Close();
    }
    if(part == 0)
        return;

    // ======================================================== part 1: analysis
    std::ofstream txt("./Outputs/step16_summary.txt");
    auto both = [&](const std::string& s)
    {
        std::cout << s;
        txt << s;
    };
    both("# sigma(eps) tables [mm] (median of free PC fits, chi2<0.06): |eps| | sigma_p (P-truth) | sigma_d (D-truth)\n");
    for(int b = 0; b < nB; b++)
        both(Form("#  %2d-%2d | %.2f | %.2f\n", 5 * b, 5 * b + 5, tabP[b], tabD[b]));

    TFile f("./Outputs/step16_data.root");
    auto* t = f.Get<TTree>("S");
    bool inP, pT, dT;
    double eps;
    double cP[nM], cD[nM], exRH[nM], exR[nM];
    bool okP[nM], okD[nM];
    double exTL;
    t->SetBranchAddress("inP", &inP);
    t->SetBranchAddress("pT", &pT);
    t->SetBranchAddress("dT", &dT);
    t->SetBranchAddress("eps", &eps);
    t->SetBranchAddress("exTL", &exTL);
    for(int k = 0; k < nM; k++)
    {
        t->SetBranchAddress(Form("chi2P_%s", mN[k]), &cP[k]);
        t->SetBranchAddress(Form("chi2D_%s", mN[k]), &cD[k]);
        t->SetBranchAddress(Form("okP_%s", mN[k]), &okP[k]);
        t->SetBranchAddress(Form("okD_%s", mN[k]), &okD[k]);
        t->SetBranchAddress(Form("exRHalf_%s", mN[k]), &exRH[k]);
        t->SetBranchAddress(Form("exR_%s", mN[k]), &exR[k]);
    }
    // ---- (a) shape PID: Delta = (chi2_d - chi2_p)/(chi2_d + chi2_p) ; >0 -> proton-like
    const int nE = 5;
    const double eE[nE + 1] {0, 15, 30, 45, 60, 75};
    std::vector<double> vP[nM][nE], vD[nM][nE];
    // ---- (b) Ex histograms for S0 (inP), S1 (inP, eps<20), S3 (inP, 20-40)
    const int nS = 3;
    const char* sN[nS] {"S0: corte p", "S1: corte p, #varepsilon<20#circ", "S3: corte p, 20-40#circ"};
    const char* sT[nS] {"S0 corte p", "S1 eps<20", "S3 20-40"};
    const int nEst = 2 * nM + 1; // exTL, exRHalf x3, exR x3
    std::vector<std::string> estN {"exTL"};
    for(int k = 0; k < nM; k++)
        estN.push_back(Form("exRHalf_%s", mN[k]));
    for(int k = 0; k < nM; k++)
        estN.push_back(Form("exR_%s", mN[k]));
    TH1D* hx[nS][nEst];
    for(int s = 0; s < nS; s++)
        for(int e = 0; e < nEst; e++)
        {
            hx[s][e] = new TH1D(Form("hx_%d_%d", s, e), Form("%s;E_{x} [MeV];Counts / 100 keV", sN[s]), 110, -2, 9);
            hx[s][e]->SetDirectory(nullptr);
        }
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        int be = -1;
        for(int b = 0; b < nE; b++)
            if(eps >= eE[b] && eps < eE[b + 1])
                be = b;
        if(be >= 0 && (pT || dT))
            for(int k = 0; k < nM; k++)
            {
                double dl = (cP[k] >= 0 && cD[k] >= 0 && cP[k] + cD[k] > 0) ? (cD[k] - cP[k]) / (cD[k] + cP[k]) : -1;
                (pT ? vP[k][be] : vD[k][be]).push_back(dl);
            }
        if(!inP)
            continue;
        bool sel[nS] {true, eps < 20, eps >= 20 && eps < 40};
        for(int s = 0; s < nS; s++)
        {
            if(!sel[s])
                continue;
            hx[s][0]->Fill(exTL);
            for(int k = 0; k < nM; k++)
            {
                hx[s][1 + k]->Fill(exRH[k]);
                hx[s][1 + nM + k]->Fill(exR[k]);
            }
        }
    }
    both("\n# (a) PID by shape, PC profile. Delta = (chi2_d - chi2_p)/(chi2_d + chi2_p).\n"
         "#     eff_p = fraction of P-truth with Delta > 0.2 ; acc_d = fraction of D-truth with Delta > 0.2\n"
         "#     acc_d@80 / acc_d@90 = D-truth accepted when the cut keeps 80 / 90 % of P-truth ; AUC\n");
    TGraph* gAUC[nM];
    TGraph* gA90[nM];
    for(int k = 0; k < nM; k++)
    {
        gAUC[k] = new TGraph;
        gA90[k] = new TGraph;
        both(Form("-- %s\n   |eps|   N_P   N_D | eff_p  acc_d (Delta>0.2) | acc_d@80%%p  acc_d@90%%p |  AUC\n", mN[k]));
        for(int b = 0; b < nE; b++)
        {
            auto P = vP[k][b], D = vD[k][b];
            if(P.size() < 20 || D.size() < 20)
                continue;
            std::sort(P.begin(), P.end());
            std::sort(D.begin(), D.end());
            auto frac = [](const std::vector<double>& v, double c)
            { return double(v.end() - std::upper_bound(v.begin(), v.end(), c)) / v.size(); };
            double c80 = P[int(0.20 * (P.size() - 1))], c90 = P[int(0.10 * (P.size() - 1))];
            // AUC = P(Delta_P > Delta_D)
            double auc = 0;
            for(double x : P)
                auc += double(std::lower_bound(D.begin(), D.end(), x) - D.begin()) / D.size();
            auc /= P.size();
            both(Form("   %2.0f-%2.0f %5zu %5zu |  %.3f  %.3f              |  %.3f       %.3f      | %.3f\n", eE[b],
                      eE[b + 1], P.size(), D.size(), frac(P, 0.2), frac(D, 0.2), frac(D, c80), frac(D, c90), auc));
            gAUC[k]->AddPoint(0.5 * (eE[b] + eE[b + 1]) + (k - 1) * 0.8, auc);
            gA90[k]->AddPoint(0.5 * (eE[b] + eE[b + 1]) + (k - 1) * 0.8, 100 * frac(D, c90));
        }
    }
    both("\n# (b) Ex peaks, 3 gauss + linear on [-1.3, 3] MeV (as Step3), 100 keV bins. mu / sigma in keV\n"
         "#  selection     | estimator        |    N |  g.s. mu  sigma        | 0.98 mu  sigma\n");
    PeakFit pf[nS][nEst];
    for(int s = 0; s < nS; s++)
        for(int e = 0; e < nEst; e++)
        {
            pf[s][e] = FitPeaks(hx[s][e]);
            auto& r = pf[s][e];
            both(Form("  %-14s | %-16s | %4.0f | %+5.0f  %4.0f +- %2.0f   | %4.0f  %4.0f +- %2.0f %s\n", sT[s], estN[e].c_str(),
                      hx[s][e]->GetEntries(), 1e3 * r.mu[0], 1e3 * r.sg[0], 1e3 * r.esg[0], 1e3 * r.mu[1], 1e3 * r.sg[1],
                      1e3 * r.esg[1], r.ok ? "" : "(fit not valid)"));
        }

    // ---- figures
    gStyle->SetOptStat(0);
    const int col[nM] {kGray + 2, kAzure + 1, kOrange + 7};
    const int mk[nM] {20, 21, 33};
    // sigma tables
    {
        auto* c = new TCanvas("c16a", "sigma(eps)", 1500, 450);
        c->Divide(3, 1);
        c->cd(1);
        auto* gp = new TGraph;
        auto* gd = new TGraph;
        for(int b = 0; b < nB; b++)
        {
            gp->AddPoint(5 * b + 2.5, tabP[b]);
            gd->AddPoint(5 * b + 2.5, tabD[b]);
        }
        gp->SetTitle("#sigma(#varepsilon) usada (mediana de ajustes libres);|#varepsilon| [#circ];#sigma [mm]");
        gp->SetMarkerStyle(20);
        gp->SetMarkerColor(kAzure + 1);
        gp->SetLineColor(kAzure + 1);
        gd->SetMarkerStyle(21);
        gd->SetMarkerColor(kRed + 1);
        gd->SetLineColor(kRed + 1);
        gp->SetMinimum(0);
        gp->SetMaximum(5.5);
        gp->Draw("APL");
        gd->Draw("PL same");
        auto* l = new TLegend(0.15, 0.68, 0.6, 0.88);
        l->AddEntry(gp, "#sigma_{p}: P-truth, hip. p", "pl");
        l->AddEntry(gd, "#sigma_{d}: D-truth, hip. d", "pl");
        l->Draw();
        c->cd(2);
        auto* fr = gPad->DrawFrame(0, 0.5, 75, 1.01, "Separaci#acute{o}n p/d por forma;|#varepsilon| [#circ];AUC");
        (void)fr;
        auto* l2 = new TLegend(0.15, 0.15, 0.6, 0.38);
        for(int k = 0; k < nM; k++)
        {
            gAUC[k]->SetMarkerStyle(mk[k]);
            gAUC[k]->SetMarkerSize(1.4);
            gAUC[k]->SetMarkerColor(col[k]);
            gAUC[k]->SetLineColor(col[k]);
            gAUC[k]->Draw("PL");
            l2->AddEntry(gAUC[k], mL[k], "pl");
        }
        l2->Draw();
        c->cd(3);
        gPad->DrawFrame(0, 0, 75, 100, "D-truth aceptados con 90 % de efic. p;|#varepsilon| [#circ];acc_{d} [%]");
        for(int k = 0; k < nM; k++)
        {
            gA90[k]->SetMarkerStyle(mk[k]);
            gA90[k]->SetMarkerSize(1.4);
            gA90[k]->SetMarkerColor(col[k]);
            gA90[k]->SetLineColor(col[k]);
            gA90[k]->Draw("PL");
        }
        c->SaveAs("./Outputs/step16_pid.png");
    }
    // Ex spectra (R_half)
    {
        auto* c = new TCanvas("c16b", "Ex", 1500, 450);
        c->Divide(3, 1);
        for(int s = 0; s < nS; s++)
        {
            c->cd(s + 1);
            auto* l = new TLegend(0.50, 0.74, 0.89, 0.88);
            l->SetTextSize(0.04);
            const char* lab[2] {"R_{1/2}, #sigma libre", "R_{1/2}, #sigma(#varepsilon) fija"};
            for(int k = 0; k < 2; k++) // fixC and fixS share the same p fit
            {
                auto* h = hx[s][1 + k];
                h->SetLineColor(k ? kOrange + 7 : kGray + 2);
                h->SetLineWidth(k ? 2 : 3);
                h->SetLineStyle(k ? 2 : 1);
                h->GetXaxis()->SetRangeUser(-1.5, 4);
                h->Draw(k ? "hist same" : "hist");
                l->AddEntry(h, lab[k], "l");
            }
            l->Draw();
        }
        c->SaveAs("./Outputs/step16_ex.png");
    }
}
