// =============================================================================
// Step7_HeavyKinematics.cxx
// -----------------------------------------------------------------------------
// Does the heavy recoil help to tag the elastic-deuteron contamination of the
// L1 proton cut, without knowing the heavy species (no f2-f3 telescope)?
//
// Key point: the DIRECTION of the heavy recoil follows from momentum conservation
//   p_heavy = p_beam - p_light
// whatever its mass or excitation energy. Only the light-particle hypothesis
// matters, through |p_light| = f(TL) given by SRIM:
//   - (d,d) elastic : p_light = p_d(TL)  -> 7Li g.s., sharp correlation
//   - (d,p)         : p_light = p_p(TL)  -> 8Li (bound: sharp; unbound 8Li* -> 7Li + n:
//                                           the 7Li direction is smeared by the n emission)
// For each L1 event we compute
//   dThEl = thetaHeavy(meas) - thetaHeavy(pred, d elastic)
//   dThDp = thetaHeavy(meas) - thetaHeavy(pred, d,p)
//   dPhi  = phiHeavy - phiLight - 180 (coplanarity, wrapped to [-180,180))
//   ExDp  = Ex(8Li) with the p hypothesis, ExDd = Ex(7Li) with the d hypothesis
// Output: ./Outputs/step7_hk.root (tree "HK", one entry per skim event)
//         ./Outputs/step7_*.png
// Usage : root -l -b -q 'Step7_HeavyKinematics.cxx+O'
// =============================================================================
#include "ActMergerData.h"
#include "ActParticle.h"

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TTree.h"

#include <cmath>
#include <iostream>
#include <vector>

#include "ChargeProfileUtils.h"

namespace
{
double Mom(double T, double m) { return std::sqrt(T * T + 2 * T * m); }
// heavy polar angle (deg, w.r.t. beam) from momentum conservation
double ThetaRecoil(double pBeam, double pL, double thL)
{
    double px = pBeam - pL * std::cos(thL);
    double pt = pL * std::sin(thL);
    return std::atan2(pt, px) * TMath::RadToDeg();
}
double Wrap(double a)
{
    while(a >= 180)
        a -= 360;
    while(a < -180)
        a += 360;
    return a;
}
} // namespace

void Step7_HeavyKinematics()
{
    gStyle->SetOptStat(0);
    CP::ExCalculator exP("7Li", "d", "p", "1H");
    CP::ExCalculator exD("7Li", "d", "d", "2H");
    ActPhysics::SRIM srimB;
    srimB.ReadTable("7Li", CP::kSRIMDir + "7Li_900mb_CF4_95-5.txt");
    srimB.ReadTable("mylar", CP::kSRIMDir + "7Li_Mylar.txt");
    double E0 = 7.558 * ActPhysics::Particle("7Li").GetAMU();
    E0 = srimB.Slow("mylar", E0, 0.0168);
    E0 = srimB.Slow("7Li", E0, 60);
    const double mB = ActPhysics::Particle("7Li").GetMass();
    const double mP = ActPhysics::Particle("p").GetMass();
    const double mD = ActPhysics::Particle("d").GetMass();

    TFile fin(CP::kSkimFile);
    auto* t = fin.Get<TTree>("L1");
    ActRoot::MergerData* m = nullptr;
    std::vector<float>*hDir = nullptr, *lDir = nullptr;
    std::vector<float>* hq = nullptr;
    bool inP, inD;
    t->SetBranchAddress("MergerData", &m);
    t->SetBranchAddress("heavyDir", &hDir);
    t->SetBranchAddress("lineDir", &lDir);
    t->SetBranchAddress("hq", &hq);
    t->SetBranchAddress("inP", &inP);
    t->SetBranchAddress("inD", &inD);

    TFile fout("./Outputs/step7_hk.root", "recreate");
    TTree out("HK", "heavy kinematics");
    int run, entry, okH;
    float eps, thL, phL, thH, phH, TL, rawTL, Qtot, rpx, ExDp, ExDd, thPredEl, thPredDp, dThEl, dThDp, dPhi, hQave,
        hTL, hNvox, EBeam, Ep, Ed;
    bool bP, bD;
    out.Branch("run", &run);
    out.Branch("entry", &entry);
    out.Branch("inP", &bP);
    out.Branch("inD", &bD);
    out.Branch("okH", &okH);
    for(auto [n, v] : std::vector<std::pair<const char*, float*>> {
            {"eps", &eps},       {"thL", &thL},           {"phL", &phL},     {"thH", &thH},     {"phH", &phH},
            {"TL", &TL},         {"rawTL", &rawTL},       {"Qtot", &Qtot},   {"rpx", &rpx},     {"ExDp", &ExDp},
            {"ExDd", &ExDd},     {"thPredEl", &thPredEl}, {"thPredDp", &thPredDp}, {"dThEl", &dThEl},
            {"dThDp", &dThDp},   {"dPhi", &dPhi},         {"hQave", &hQave}, {"hTL", &hTL},     {"hNvox", &hNvox},
            {"EBeam", &EBeam},   {"Ep", &Ep},             {"Ed", &Ed}})
        out.Branch(n, v);

    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        run = m->fRun;
        entry = m->fEntry;
        bP = inP;
        bD = inD;
        // inclination of the light (pad units -> mm)
        ROOT::Math::XYZVector u(lDir->at(0) * CP::kPad, lDir->at(1) * CP::kPad, lDir->at(2) * CP::kDriftFactor);
        u = u.Unit();
        eps = std::asin(std::min(1.0, std::abs(u.Z()))) * TMath::RadToDeg();
        thL = m->fThetaLight;
        phL = m->fPhiLight;
        TL = m->fLight.fTL;
        rawTL = m->fLight.fRawTL;
        Qtot = m->fLight.fQtotal;
        rpx = m->fRP.X();
        okH = (m->fHeavyIdx >= 0 && hDir && hDir->size() == 3 && (hDir->at(0) != 0 || hDir->at(1) != 0)) ? 1 : 0;
        thH = m->fThetaHeavy;
        phH = m->fPhiHeavy;
        hQave = m->fHeavy.fQave;
        hTL = m->fHeavy.fTL;
        hNvox = hq ? hq->size() : 0;
        EBeam = srimB.Slow("7Li", E0, rpx);
        Ep = exP.EVertex(TL);
        Ed = exD.EVertex(TL);
        ExDp = exP.Ex(TL, thL, rpx);
        ExDd = exD.Ex(TL, thL, rpx);
        double pb = Mom(EBeam, mB);
        double th = thL * TMath::DegToRad();
        thPredEl = ThetaRecoil(pb, Mom(Ed, mD), th);
        thPredDp = ThetaRecoil(pb, Mom(Ep, mP), th);
        dThEl = thH - thPredEl;
        dThDp = thH - thPredDp;
        dPhi = Wrap(phH - phL - 180);
        out.Fill();
    }
    fout.cd();
    out.Write();
    std::cout << "Saved ./Outputs/step7_hk.root  N = " << out.GetEntries() << '\n';
}
