// =============================================================================
// Step19_11Li.cxx
// -----------------------------------------------------------------------------
// p / d / t identification with the charge profile (method of Step14, Sec. 12) applied
// to the 11Li run (L1 trigger, filtered preprocess tree -> Step0_SkimL1(true,"11Li")).
//
// part 0: every L1 profile (ActRoot "AR" and pad-column "PC") is fitted with the SRIM
//         curves of p, d and t (A, R, sigma free). Light/heavy kinematics are stored:
//         Ex for 11Li(d,d)11Li, 11Li(d,p)12Li and 11Li(d,t)10Li with the range of
//         PostAnalysis (TL) and the heavy-angle residual for elastics.
//         -> Outputs/step19_data.root
// part 1: calibration on the 11Li elastic deuterons (D-truth: d cut + Ex(d,d) on the
//         g.s. + heavy angle and coplanarity compatible with elastic), odd entries;
//         gain per run x f(signed eps), sigma_lnA and c per signed-eps bin.
//         Classification SHAPE / AMPL / COMB on the even entries, composition of the
//         PostAnalysis p / d / t cuts per |eps|, Z = 2 branch, Ex spectra.
//         -> Outputs/step19_summary.txt, Outputs/step19_*.png
// Usage: root -l -b -q 'Step19_11Li.cxx+O(0)'   then   root -l -b -q 'Step19_11Li.cxx+O(1)'
// =============================================================================
#include "ActMergerData.h"
#include "ActParticle.h"

#include "TCanvas.h"
#include "TCutG.h"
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
#include <fstream>
#include <iostream>
#include <map>

#include "ChargeProfileUtils.h"

namespace S19
{
const int nH = 3, nK = 2;
const char* hN[nH] {"p", "d", "t"};
const char* kN[nK] {"AR", "PC"};
const char* kSkim11 {"./Outputs/L1_skim_11Li_F.root"};

struct Fits
{
    bool ok[nK][nH];
    double bw[nK];
    double chi2[nK][nH], A[nK][nH], R[nK][nH], sig[nK][nH], rh[nK][nH];
};
void Branches(TTree& t, Fits& f)
{
    for(int k = 0; k < nK; k++)
        t.Branch(Form("bw_%s", kN[k]), &f.bw[k]);
    for(int k = 0; k < nK; k++)
        for(int h = 0; h < nH; h++)
        {
            auto n = Form("%s_%s", kN[k], hN[h]);
            t.Branch(Form("ok_%s", n), &f.ok[k][h]);
            t.Branch(Form("chi2_%s", n), &f.chi2[k][h]);
            t.Branch(Form("A_%s", n), &f.A[k][h]);
            t.Branch(Form("R_%s", n), &f.R[k][h]);
            t.Branch(Form("sig_%s", n), &f.sig[k][h]);
            t.Branch(Form("RHalf_%s", n), &f.rh[k][h]);
        }
}
void SetAddr(TTree& t, Fits& f)
{
    for(int k = 0; k < nK; k++)
        t.SetBranchAddress(Form("bw_%s", kN[k]), &f.bw[k]);
    for(int k = 0; k < nK; k++)
        for(int h = 0; h < nH; h++)
        {
            auto n = Form("%s_%s", kN[k], hN[h]);
            t.SetBranchAddress(Form("ok_%s", n), &f.ok[k][h]);
            t.SetBranchAddress(Form("chi2_%s", n), &f.chi2[k][h]);
            t.SetBranchAddress(Form("A_%s", n), &f.A[k][h]);
            t.SetBranchAddress(Form("R_%s", n), &f.R[k][h]);
            t.SetBranchAddress(Form("sig_%s", n), &f.sig[k][h]);
            t.SetBranchAddress(Form("RHalf_%s", n), &f.rh[k][h]);
        }
}
void FitAll(const CP::Track& tr, double Rinit, std::vector<CP::BraggModel*>& mods, Fits& f)
{
    auto hAR = CP::ActRootProfile(tr);
    auto hPC = CP::PadColumnProfile(tr, 1.0, nullptr);
    TH1D* hs[nK] {&hAR, &hPC};
    for(int k = 0; k < nK; k++)
        for(int h = 0; h < nH; h++)
        {
            auto r = CP::FitProfile(*hs[k], *mods[h], Rinit);
            f.bw[k] = hs[k]->GetBinWidth(1);
            f.ok[k][h] = r.ok;
            f.chi2[k][h] = r.chi2n;
            f.A[k][h] = r.A / f.bw[k]; // charge per MeV
            f.R[k][h] = r.R;
            f.sig[k][h] = r.sigma;
            f.rh[k][h] = r.rHalf;
        }
}
double Mom(double T, double m) { return std::sqrt(T * T + 2 * T * m); }
double ThetaRecoil(double pBeam, double pL, double thL)
{
    return std::atan2(pL * std::sin(thL), pBeam - pL * std::cos(thL)) * TMath::RadToDeg();
}
double Wrap(double a)
{
    while(a >= 180)
        a -= 360;
    while(a < -180)
        a += 360;
    return a;
}
double Median(std::vector<double> v)
{
    if(v.empty())
        return 0;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}
double RRms(std::vector<double> v) // half of the 16-84 % range
{
    if(v.size() < 5)
        return 1.;
    std::sort(v.begin(), v.end());
    return 0.5 * (v[(size_t)(0.84 * v.size())] - v[(size_t)(0.16 * v.size())]);
}
} // namespace S19

void Step19_11Li(int part = 0, long maxEv = -1)
{
    using namespace S19;
    gStyle->SetOptStat(0);
    ActPhysics::SRIM srim;
    srim.ReadTable("p", CP::kSRIMDir + "1H_900mb_CF4_95-5.txt");
    srim.ReadTable("d", CP::kSRIMDir + "2H_900mb_CF4_95-5.txt");
    srim.ReadTable("t", CP::kSRIMDir + "3H_900mb_CF4_95-5.txt");
    std::vector<CP::BraggModel*> mods;
    for(int h = 0; h < nH; h++)
        mods.push_back(new CP::BraggModel(&srim, hN[h]));
    CP::ExCalculator exP("11Li", "d", "p", "1H"), exD("11Li", "d", "d", "2H"), exT("11Li", "d", "t", "3H");
    CP::ExCalculator* exH[nH] {&exP, &exD, &exT};

    // ======================================================== part 0: fits
    if(part == 0)
    {
        ActPhysics::SRIM srimB;
        srimB.ReadTable("11Li", CP::kSRIMDir + "11Li_900mb_CF4_95-5.txt");
        srimB.ReadTable("mylar", CP::kSRIMDir + "11Li_Mylar.txt");
        const double mB = ActPhysics::Particle("11Li").GetMass();
        const double mD = ActPhysics::Particle("d").GetMass();
        double E0 = 7.558 * ActPhysics::Particle("11Li").GetAMU();
        E0 = srimB.Slow("mylar", E0, 0.0168);
        E0 = srimB.Slow("11Li", E0, 60);

        TFile fin(kSkim11);
        auto* t = (TTree*)fin.Get("L1");
        ActRoot::MergerData* m = nullptr;
        std::vector<float>*vx = 0, *vy = 0, *vz = 0, *vzf = 0, *vq = 0, *lp = 0, *ld = 0, *hDir = 0;
        std::vector<bool>* vs = 0;
        bool inP, inD, inT;
        t->SetBranchAddress("MergerData", &m);
        t->SetBranchAddress("vx", &vx);
        t->SetBranchAddress("vy", &vy);
        t->SetBranchAddress("vz", &vz);
        t->SetBranchAddress("vzf", &vzf);
        t->SetBranchAddress("vq", &vq);
        t->SetBranchAddress("vsat", &vs);
        t->SetBranchAddress("linePoint", &lp);
        t->SetBranchAddress("lineDir", &ld);
        t->SetBranchAddress("heavyDir", &hDir);
        t->SetBranchAddress("inP", &inP);
        t->SetBranchAddress("inD", &inD);
        t->SetBranchAddress("inT", &inT);
        TFile fo("./Outputs/step19_data.root", "recreate");
        TTree out("D", "11Li L1: p/d/t fits and kinematics");
        int run, entry, okH;
        bool bP, bD, bT;
        double eps, seps, TL, rawTL, Qtot, theta, phi, rpx, thH, dThEl, dPhi, hQave, ExDd, ExDp, ExDt;
        Fits f;
        out.Branch("run", &run);
        out.Branch("entry", &entry);
        out.Branch("inP", &bP);
        out.Branch("inD", &bD);
        out.Branch("inT", &bT);
        out.Branch("okH", &okH);
        for(auto [n, v] : std::vector<std::pair<const char*, double*>> {
                {"eps", &eps},     {"seps", &seps},   {"TL", &TL},     {"rawTL", &rawTL}, {"Qtot", &Qtot},
                {"theta", &theta}, {"phi", &phi},     {"rpx", &rpx},   {"thH", &thH},     {"dThEl", &dThEl},
                {"dPhi", &dPhi},   {"hQave", &hQave}, {"ExDd", &ExDd}, {"ExDp", &ExDp},   {"ExDt", &ExDt}})
            out.Branch(n, v);
        Branches(out, f);
        Long64_t n = t->GetEntries();
        if(maxEv > 0)
            n = std::min<Long64_t>(n, maxEv);
        for(Long64_t i = 0; i < n; i++)
        {
            t->GetEntry(i);
            if(vx->size() < 5)
                continue;
            auto tr = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld);
            run = m->fRun;
            entry = m->fEntry;
            bP = inP;
            bD = inD;
            bT = inT;
            eps = tr.eps;
            seps = tr.u.Z() > 0 ? eps : -eps;
            TL = m->fLight.fTL;
            rawTL = m->fLight.fRawTL;
            Qtot = m->fLight.fQtotal;
            theta = m->fThetaLight;
            phi = m->fPhiLight;
            rpx = m->fRP.X();
            okH = (m->fHeavyIdx >= 0 && hDir && hDir->size() == 3 && (hDir->at(0) != 0 || hDir->at(1) != 0)) ? 1 : 0;
            thH = m->fThetaHeavy;
            hQave = m->fHeavy.fQave;
            double eb = srimB.Slow("11Li", E0, rpx);
            double Ed = exD.EVertex(TL);
            dThEl = thH - ThetaRecoil(Mom(eb, mB), Mom(Ed, mD), theta * TMath::DegToRad());
            dPhi = Wrap(m->fPhiHeavy - phi - 180);
            ExDd = exD.Ex(TL, theta, rpx);
            ExDp = exP.Ex(TL, theta, rpx);
            ExDt = exT.Ex(TL, theta, rpx);
            FitAll(tr, TL, mods, f);
            out.Fill();
            if(i % 10000 == 0)
                std::cout << "  " << i << " / " << n << std::endl;
        }
        fo.cd();
        out.Write();
        std::cout << "Saved ./Outputs/step19_data.root  N = " << out.GetEntries() << '\n';
        return;
    }
}
