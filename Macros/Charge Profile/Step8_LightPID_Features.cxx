// =============================================================================
// Step8_LightPID_Features.cxx
// -----------------------------------------------------------------------------
// Light-particle-only PID features for ALL L1 events of the skim (not only those
// inside the PostAnalysis p / d graphical cuts, so that the d leaking between the
// cuts is also available).
//
// Physics idea (see report): the GET "one peak per pad" readout makes the pad
// amplitude depend on the drift-time spread of the charge under the pad
// (ballistic deficit) -> an eps-dependent MULTIPLICATIVE factor, the same for all
// pads of a straight track, plus saturation (clipping) of the largest pads. So:
//   * charge-scale features are measured per pad COLUMN against the SRIM
//     expectation for a proton of the same range (Q_col / dE_p,col), using the
//     median over non-saturated columns (robust to saturation / sawtooth),
//     and the eps dependence is left to the classifier (or calibrated with protons);
//   * shape / width features are ratios -> the deficit factor cancels.
//
// Features (all from the light cluster voxels + RP + fitted line):
//   eps        inclination wrt pad plane [deg]
//   lQE        log(Qtotal / E_vis,p),  E_vis,p = E_p(TL - sFirst)     (standard)
//   lQcE       same with the GET-deficit corrected pad sum (CP::GETResponse)
//   lgP        log(median over non-sat columns, r in [8,80] mm, of Q_col/dE_p,col)
//   lgPmean    log(truncated mean (drop 25% highest/lowest) of the same ratios)
//   lgPfar     log(median of Q_col/dE_p,col for r > 25 mm)   (plateau only)
//   lgPnear    log(median of Q_col/dE_p,col for r in [5,25] mm)
//              (lgPfar / lgPnear fall back to lgP when the window is empty)
//   slopeP     d log(Q_col/dE_p,col) / d log r  (non-sat columns, r in [5,80])
//   lBragg     log( Q(r<12 mm) / Q(12<r<36 mm) )  from columns (shape, deficit-free)
//   width      voxels per pad column (charge sharing -> grows with dE/dx)
//   wRMS       charge-weighted transverse RMS in the pad plane [mm]
//   fSat       fraction of saturated voxels;  fQSat: charge fraction in sat voxels
//   lqMax      log(max non-saturated voxel charge)
//   lqMed      log(median voxel charge)
//   lQperMM    log(Qtotal / visible length)
//   lPC chi2   step2 pad-column fit: log(chi2_p/chi2_d), sig_PC (if available)
// Kinematic quantities (NOT used as classifier inputs, only for evaluation):
//   TL, theta, rpx, exTL (Ex 8Li, p hypothesis), exDD (Ex 7Li, d hypothesis)
// Output: ./Outputs/step8_features.root  (tree "Feat")
// Usage : root -l -b -q 'Step8_LightPID_Features.cxx+O'
// =============================================================================
#include "ActMergerData.h"

#include "TFile.h"
#include "TTree.h"

#include <algorithm>
#include <iostream>
#include <map>
#include <numeric>

#include "ChargeProfileUtils.h"

namespace
{
double Median(std::vector<double> v)
{
    if(v.empty())
        return -1;
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}
double TruncMean(std::vector<double> v, double frac = 0.25)
{
    if(v.empty())
        return -1;
    std::sort(v.begin(), v.end());
    size_t lo = (size_t)(frac * v.size()), hi = v.size() - lo;
    if(hi <= lo)
        return Median(v);
    return std::accumulate(v.begin() + lo, v.begin() + hi, 0.) / (hi - lo);
}
double SafeLog(double x) { return x > 0 ? std::log(x) : -10; }
} // namespace

void Step8_LightPID_Features()
{
    TFile fin(CP::kSkimFile);
    auto* t = (TTree*)fin.Get("L1");
    ActRoot::MergerData* m = nullptr;
    std::vector<float>*vx = 0, *vy = 0, *vz = 0, *vq = 0, *lp = 0, *ld = 0;
    std::vector<bool>* vs = 0;
    bool inP, inD;
    // heavy-recoil / beam branches are switched off: only light-particle info is used
    // (from MergerData only the RP, the light angles, TL and Qtotal are used)
    for(auto b : {"hx", "hy", "hz", "hq", "heavyPoint", "heavyDir", "beamPoint", "beamDir"})
        t->SetBranchStatus(b, false);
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

    // pad-column fit results of Step2 (only for inP || inD events)
    struct PCFit
    {
        double chi2, chi2D, sig;
        bool ok;
    };
    std::map<std::pair<int, int>, PCFit> pcMap;
    {
        TFile f2("./Outputs/step2_fits.root");
        auto* t2 = (TTree*)f2.Get("Fits");
        int r, e;
        double c, cd, sg;
        bool ok;
        t2->SetBranchAddress("run", &r);
        t2->SetBranchAddress("entry", &e);
        t2->SetBranchAddress("chi2_PC", &c);
        t2->SetBranchAddress("chi2D_PC", &cd);
        t2->SetBranchAddress("sig_PC", &sg);
        t2->SetBranchAddress("ok_PC", &ok);
        for(Long64_t i = 0; i < t2->GetEntries(); i++)
        {
            t2->GetEntry(i);
            pcMap[{r, e}] = {c, cd, sg, ok};
        }
    }

    CP::ExCalculator excP("7Li", "d", "p", "1H");
    CP::ExCalculator excD("7Li", "d", "d", "2H"); // elastic: Ex(7Li) ~ 0 for (d,d)
    auto* srim = excP.GetSRIM();
    CP::GETResponse get;
    auto Ep = [&](double r) { return r > 0 ? std::max(0., srim->EvalEnergy("p", r)) : 0.; };

    TFile fout("./Outputs/step8_features.root", "recreate");
    auto* out = new TTree("Feat", "Light-only PID features, all L1 events");
    int run, entry, nVox, nCols, nSat;
    bool isP, isD, hasPC;
    double eps, theta, TL, rpx, Qtot, sFirst, exTL, exDD;
    double lQE, lQcE, lgP, lgPmean, lgPfar, lgPnear, slopeP, lBragg, width, wRMS, fSat, fQSat, lqMax, lqMed, lQperMM;
    double lChi2R, sigPC;
    out->Branch("run", &run);
    out->Branch("entry", &entry);
    out->Branch("inP", &isP);
    out->Branch("inD", &isD);
    out->Branch("hasPC", &hasPC);
    out->Branch("nVox", &nVox);
    out->Branch("nCols", &nCols);
    out->Branch("nSat", &nSat);
    out->Branch("eps", &eps);
    out->Branch("theta", &theta);
    out->Branch("TL", &TL);
    out->Branch("rpx", &rpx);
    out->Branch("Qtot", &Qtot);
    out->Branch("sFirst", &sFirst);
    out->Branch("exTL", &exTL);
    out->Branch("exDD", &exDD);
    out->Branch("lQE", &lQE);
    out->Branch("lQcE", &lQcE);
    out->Branch("lgP", &lgP);
    out->Branch("lgPmean", &lgPmean);
    out->Branch("lgPfar", &lgPfar);
    out->Branch("lgPnear", &lgPnear);
    out->Branch("slopeP", &slopeP);
    out->Branch("lBragg", &lBragg);
    out->Branch("width", &width);
    out->Branch("wRMS", &wRMS);
    out->Branch("fSat", &fSat);
    out->Branch("fQSat", &fQSat);
    out->Branch("lqMax", &lqMax);
    out->Branch("lqMed", &lqMed);
    out->Branch("lQperMM", &lQperMM);
    out->Branch("lChi2R", &lChi2R);
    out->Branch("sigPC", &sigPC);

    Long64_t nDone = 0;
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        if(vx->size() < 5)
            continue;
        auto tr = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld);
        run = m->fRun;
        entry = m->fEntry;
        isP = inP;
        isD = inD;
        nVox = vx->size();
        eps = tr.eps;
        theta = m->fThetaLight;
        TL = m->fLight.fTL;
        rpx = m->fRP.X();
        Qtot = m->fLight.fQtotal;
        exTL = excP.Ex(TL, theta, rpx);
        exDD = excD.Ex(TL, theta, rpx);

        // ---- voxel-level quantities
        const auto& u = tr.u;
        double uxy2 = u.X() * u.X() + u.Y() * u.Y();
        sFirst = 1e9;
        nSat = 0;
        double qSat = 0, qSum = 0, qMaxNS = 0;
        std::vector<double> qs;
        // dominant pad axis for the column grouping
        bool useX = std::abs(u.X()) >= std::abs(u.Y());
        double ua = useX ? u.X() : u.Y();
        double a0 = useX ? tr.rpOnLine.X() : tr.rpOnLine.Y();
        struct Col
        {
            double q {};
            bool sat {false};
            int n {};
        };
        std::map<int, Col> cols;
        // transverse (in-plane) unit vector
        double nxy = std::sqrt(uxy2);
        double tx = nxy > 0 ? -u.Y() / nxy : 1, ty = nxy > 0 ? u.X() / nxy : 0;
        double sw = 0, sw2 = 0, swd = 0;
        for(size_t k = 0; k < tr.pos.size(); k++)
        {
            const auto& p = tr.pos[k];
            double s = uxy2 > 1e-6 ? ((p.X() - tr.rpOnLine.X()) * u.X() + (p.Y() - tr.rpOnLine.Y()) * u.Y()) / uxy2
                                   : (p - tr.rpOnLine).Dot(u);
            sFirst = std::min(sFirst, s);
            double q = tr.q[k];
            qSum += q;
            qs.push_back(q);
            if(tr.sat[k])
            {
                nSat++;
                qSat += q;
            }
            else
                qMaxNS = std::max(qMaxNS, q);
            int c = (int)std::floor((useX ? p.X() : p.Y()) / CP::kPad);
            auto& col = cols[c];
            col.q += q;
            col.sat = col.sat || tr.sat[k];
            col.n++;
            double dperp = (p.X() - tr.rpOnLine.X()) * tx + (p.Y() - tr.rpOnLine.Y()) * ty;
            sw += q;
            swd += q * dperp;
            sw2 += q * dperp * dperp;
        }
        nCols = cols.size();
        width = nCols > 0 ? double(nVox) / nCols : 0;
        double mu = sw > 0 ? swd / sw : 0;
        wRMS = sw > 0 ? std::sqrt(std::max(0., sw2 / sw - mu * mu)) : 0;
        fSat = double(nSat) / nVox;
        fQSat = qSum > 0 ? qSat / qSum : 0;
        lqMax = SafeLog(qMaxNS);
        lqMed = SafeLog(Median(qs));
        double Lvis = std::max(1., TL - std::max(0., sFirst));
        lQperMM = SafeLog(Qtot / Lvis);
        double Evis = Ep(TL - std::max(0., sFirst));
        lQE = Evis > 0.3 ? SafeLog(Qtot / Evis) : -10;
        // GET-deficit corrected sum (same as Step2 Qcorr)
        double L = std::min(CP::PadChord(u), 60.);
        double dT = L * std::abs(u.Z()) / CP::kVDrift;
        lQcE = Evis > 0.3 ? SafeLog(qSum / get.Deficit(dT) / Evis) : -10;

        // ---- column gains wrt proton SRIM expectation (R = TL)
        std::vector<double> g, gFar, gNear, lr, lgv;
        double qNear = 0, qMid = 0;
        for(auto& [c, col] : cols)
        {
            // s-interval of the track inside the pad strip [c*pad, (c+1)*pad] of the dominant axis
            if(std::abs(ua) < 1e-6)
                continue;
            double s1 = (c * CP::kPad - a0) / ua, s2 = ((c + 1) * CP::kPad - a0) / ua;
            double sLo = std::min(s1, s2), sHi = std::max(s1, s2);
            double rLo = TL - sHi, rHi = TL - sLo; // residual ranges
            double rMid = 0.5 * (rLo + rHi);
            // Bragg-shape sums (all columns, incl. saturated)
            if(rMid < 12)
                qNear += col.q;
            else if(rMid < 36)
                qMid += col.q;
            if(col.sat || sLo < sFirst + 1)
                continue;
            double dE = Ep(std::max(0., rHi)) - Ep(std::max(0., rLo));
            if(dE <= 1e-3)
                continue;
            double ratio = col.q / dE;
            if(rMid > 8 && rMid < 80)
                g.push_back(ratio);
            if(rMid > 25)
                gFar.push_back(ratio);
            else if(rMid > 5)
                gNear.push_back(ratio);
            if(rMid > 5 && rMid < 80)
            {
                lr.push_back(std::log(rMid));
                lgv.push_back(std::log(ratio));
            }
        }
        lgP = SafeLog(Median(g));
        lgPmean = SafeLog(TruncMean(g));
        lgPfar = SafeLog(Median(gFar));
        lgPnear = SafeLog(Median(gNear));
        // no column in that residual-range window (short track / all saturated):
        // fall back to lgP, so that a "missing" flag cannot encode the track length
        if(gFar.empty())
            lgPfar = lgP;
        if(gNear.empty())
            lgPnear = lgP;
        slopeP = 0;
        if(lr.size() >= 4)
        {
            double mx = std::accumulate(lr.begin(), lr.end(), 0.) / lr.size();
            double my = std::accumulate(lgv.begin(), lgv.end(), 0.) / lgv.size();
            double sxy = 0, sxx = 0;
            for(size_t k = 0; k < lr.size(); k++)
            {
                sxy += (lr[k] - mx) * (lgv[k] - my);
                sxx += (lr[k] - mx) * (lr[k] - mx);
            }
            slopeP = sxx > 0 ? sxy / sxx : 0;
        }
        lBragg = (qNear > 0 && qMid > 0) ? std::log(qNear / qMid) : -10;

        auto it = pcMap.find({run, entry});
        hasPC = it != pcMap.end() && it->second.ok && it->second.chi2 > 0 && it->second.chi2D > 0;
        lChi2R = hasPC ? std::log(it->second.chi2 / it->second.chi2D) : 0;
        sigPC = hasPC ? it->second.sig : -1;
        out->Fill();
        if(++nDone % 10000 == 0)
            std::cout << "  processed " << nDone << '\n';
    }
    std::cout << "Saved " << nDone << " events to ./Outputs/step8_features.root\n";
    fout.cd();
    out->Write();
    fout.Close();
}
