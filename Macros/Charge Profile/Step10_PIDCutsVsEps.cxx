// =============================================================================
// Step10_PIDCutsVsEps.cxx
// -----------------------------------------------------------------------------
// Can an inclination-dependent L1 PID cut remove the elastic-deuteron contamination
// of the proton cut?  (systematic charge loss vs eps: saturation + GET shaping)
//
// PID plane: Qtot vs range, with three range estimators (+1 alternative):
//   k=0 RawTL      : ActRoot track length BEFORE conversion to mm (first->last voxel,
//                    x,y in pad units, z in time-bin units)  -> axis of the official cut
//   k=1 TL         : RP -> last voxel, mm (pipeline range)
//   k=2 R1/2 (AR)  : half-max point of the SRIM fit to the ActRoot charge profile
//   k=3 R1/2 (PC)  : idem with the pad-column profile (Step4)
//
// TRUTH samples that do NOT use the light charge (so they can calibrate a charge cut):
//   D-truth : heavy elastic tag of Step7b (elTag: heavy angle/charge/coplanarity +
//             elastic light kinematics)
//   P-truth : Ex(d,p) in (-1.5, 4.5) MeV (bound + low continuum: an elastic d lands
//             at 5.75 under the p hypothesis, so this window is d-free by kinematics)
//             and heavy not elastic-like (r2 > 30)
//
// Method (per estimator):
//   1) ln Q vs ln X ridges in fine eps bins: d ridge = pol2 through slice medians of the
//      D-truth; p ridge = d ridge - sep, sep = c0(eps) + c1 (lnX - 4.3) from the P-truth
//   2) ridge parameters are interpolated linearly in eps (continuous eps dependence)
//   3) linearised PID  u = (lnQ - lnQp(X,eps)) / sep(X,eps)   ->  p = 0, d = 1, t ~ 1.6
//   4) cut  u in [mu_p - 4 sigma_p, u_hi(eps)], u_hi = mu_p + 1.2816 sigma_p (90 % of p)
//   Variants: "global" (one eps bin, eps-independent cut) and "eps" (eps-dependent).
//   Step 11 additions (k = 6-8): RawTL converted to mm (same first/last voxels as ActRoot),
//   the same with the fine z of the voxels, and RawTL in raw units with the fine z
//   (from Step11a_LengthsAndDrift); figure step10_rawTL_mm.png.
//   Compared with the official graphical cut (inP, RawTL axis).
// Evaluation per eps class (0-20, 20-40, 40-50, 50-60, 60-75):
//   eff_p (P-truth), eff_d (D-truth), counts in the Ex(d,p) window [4.8, 6.3] MeV,
//   elastic contamination C = (Ntag - P N)/(effEl - P) with the heavy-veto constants of
//   Step7b/Step9, and the residual after also applying the heavy veto.
// Input : ./Outputs/step2_fits_all.root (Step2_FitProfiles(false,true)), ./Outputs/step7b.root
// Output: ./Outputs/step10.root, step10_summary.txt and step10_*.png
// Usage : root -l -b -q 'Step10_PIDCutsVsEps.cxx+O'
// =============================================================================
#include "TCanvas.h"
#include "TCutG.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TKey.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TStyle.h"
#include "TTree.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>

namespace S10
{
const int kNK = 9;
// "vis" = measured from the FIRST VOXEL of the light cluster (X - sFirst), i.e. the same
// visible part of the track whose charge is Qtot (RawTL is also visible, but in raw units)
const char* kKey[kNK] {"rawTL", "TL", "TLvis", "RHalf_AR", "RHalfVis_AR", "RHalfVis_PC", "rawTLmm", "rawTLmmF", "rawTLF"};
const char* kLab[kNK] {"RawTL", "TL", "TL_{vis}", "R_{1/2} (AR)", "R_{1/2,vis} (AR)", "R_{1/2,vis} (PC)",
                       "RawTL_{mm}", "RawTL_{mm} (fine z)", "RawTL (fine z)"};
const char* kLabTxt[kNK] {"RawTL", "TL", "TLvis", "R1/2(AR)", "R1/2vis(AR)", "R1/2vis(PC)", "RawTLmm", "RawTLmmF", "RawTLF"};
const int kCol[kNK] {kRed + 1, kBlue + 1, kAzure + 8, kGreen + 2, kSpring - 6, kOrange + 7, kViolet + 1, kMagenta + 2, kGray + 2};
// estimators shown in the v3 figures (6-8 were added in Step 11 and are compared there)
const int kNKfig = 6;
// fiducial PID region = RawTL extent of the official proton cut (applied to every selection)
const double kFidLo = 16.9, kFidHi = 80.0;
const double kX0 = 4.3; // pivot of the sep slope in lnX (lnX in mm units ~ 74 mm)

// evaluation classes (same as Steps 6-9)
const std::vector<double> kCls {0, 20, 40, 50, 60, 75};
// heavy-veto constants per class (Step7b / Step9)
const double kEffEl[5] {0.926, 0.909, 0.913, 0.910, 0.892};
const double kPdp[5] {0.061, 0.057, 0.089, 0.065, 0.128};
const double kWinLo = 4.8, kWinHi = 6.3;

int Cls(double e)
{
    for(int k = 0; k + 1 < (int)kCls.size(); k++)
        if(e >= kCls[k] && e < kCls[k + 1])
            return k;
    return -1;
}

struct Ev
{
    int run, entry;
    double eps, uz, Q, ex;
    double epsS; // signed inclination: + towards the cathode (uz > 0), - towards the pad plane
    double X[kNK];
    bool inP, inD, elTag, fid;
    float r2, ExDp, hQn;
    bool pT() const { return ExDp > -1.5 && ExDp < 4.5 && r2 > 30; }
    bool dT() const { return elTag; }
};

double Median(std::vector<double> v)
{
    if(v.empty())
        return 0;
    size_t n = v.size() / 2;
    std::nth_element(v.begin(), v.begin() + n, v.end());
    return v[n];
}

// robust mean/sigma: iterative clipping at 2.5 sigma starting from median / MAD
std::pair<double, double> Robust(const std::vector<double>& v)
{
    if(v.size() < 5)
        return {0, 1};
    double mu = Median(v);
    std::vector<double> ad;
    for(double x : v)
        ad.push_back(std::abs(x - mu));
    double s = 1.4826 * Median(ad);
    if(s <= 0)
        s = 1e-3;
    for(int it = 0; it < 10; it++)
    {
        double sw = 0, sx = 0, sxx = 0;
        for(double x : v)
            if(std::abs(x - mu) < 2.5 * s)
            {
                sw++;
                sx += x;
                sxx += x * x;
            }
        if(sw < 5)
            break;
        double m = sx / sw;
        double var = sxx / sw - m * m;
        // correction of the truncated-Gaussian variance at 2.5 sigma
        double sNew = std::sqrt(std::max(var, 1e-12)) / 0.9375;
        mu = m;
        s = sNew;
    }
    return {mu, s};
}

// pol2 with linear extrapolation outside [xmin, xmax]
struct Ridge
{
    double p0 {}, p1 {}, p2 {}, xmin {3}, xmax {5};
    double Eval(double x) const
    {
        auto f = [&](double t) { return p0 + p1 * t + p2 * t * t; };
        if(x < xmin)
            return f(xmin) + (p1 + 2 * p2 * xmin) * (x - xmin);
        if(x > xmax)
            return f(xmax) + (p1 + 2 * p2 * xmax) * (x - xmax);
        return f(x);
    }
};

// calibration of one eps bin for one estimator
struct BinCal
{
    double epsC {};      // median eps of the bin
    Ridge d;             // d ridge in (lnX, lnQ)
    double c0 {0.28};    // sep offset at kX0
    double muP {0}, sP {0.1}, muD {1}, sD {0.1}; // u-space core parameters
    int nP {}, nD {};
};

struct Calib
{
    bool sgn {false}; // binning variable: eps (false) or signed eps (true)
    std::vector<BinCal> b;
    double Var(const Ev& e) const { return sgn ? e.epsS : e.eps; }
    double UE(const Ev& e, int k) const { return U(Var(e), e.X[k], e.Q); }
    void CutE(const Ev& e, double& lo, double& hi, double kz) const { Cut(Var(e), lo, hi, kz); }
    double c1 {0}; // sep slope (global)
    // linear interpolation in eps of all parameters
    void At(double eps, double lnX, double& lnQd, double& sep) const
    {
        auto one = [&](const BinCal& c, double& qd, double& sp)
        {
            qd = c.d.Eval(lnX);
            sp = c.c0 + c1 * (lnX - kX0);
        };
        if(b.size() == 1 || eps <= b.front().epsC)
            return one(b.front(), lnQd, sep);
        if(eps >= b.back().epsC)
            return one(b.back(), lnQd, sep);
        for(size_t i = 0; i + 1 < b.size(); i++)
            if(eps >= b[i].epsC && eps < b[i + 1].epsC)
            {
                double w = (eps - b[i].epsC) / (b[i + 1].epsC - b[i].epsC);
                double q1, s1, q2, s2;
                one(b[i], q1, s1);
                one(b[i + 1], q2, s2);
                lnQd = (1 - w) * q1 + w * q2;
                sep = (1 - w) * s1 + w * s2;
                return;
            }
    }
    double U(double eps, double X, double Q) const
    {
        if(X <= 0 || Q <= 0)
            return -99;
        double lnX = std::log(X), qd = 0, sep = 0.3;
        At(eps, lnX, qd, sep);
        if(sep <= 0.02)
            sep = 0.02;
        return (std::log(Q) - (qd - sep)) / sep;
    }
    // u-space cut parameters interpolated in eps
    void Cut(double eps, double& lo, double& hi, double k90 = 1.2816) const
    {
        auto one = [&](const BinCal& c, double& l, double& h)
        {
            l = c.muP - 4 * c.sP;
            h = c.muP + k90 * c.sP;
        };
        if(b.size() == 1 || eps <= b.front().epsC)
            return one(b.front(), lo, hi);
        if(eps >= b.back().epsC)
            return one(b.back(), lo, hi);
        for(size_t i = 0; i + 1 < b.size(); i++)
            if(eps >= b[i].epsC && eps < b[i + 1].epsC)
            {
                double w = (eps - b[i].epsC) / (b[i + 1].epsC - b[i].epsC);
                double l1, h1, l2, h2;
                one(b[i], l1, h1);
                one(b[i + 1], l2, h2);
                lo = (1 - w) * l1 + w * l2;
                hi = (1 - w) * h1 + w * h2;
                return;
            }
    }
};

Ridge FitDRidge(const std::vector<std::pair<double, double>>& pts, TGraphErrors* gOut = nullptr)
{
    // pts: (lnX, lnQ) of the D-truth
    Ridge r;
    const double w = 0.08;
    std::map<int, std::vector<double>> sl;
    for(auto& [x, q] : pts)
        sl[(int)std::floor(x / w)].push_back(q);
    TGraphErrors g;
    double xmin = 1e9, xmax = -1e9;
    for(auto& [i, v] : sl)
    {
        if(v.size() < 15)
            continue;
        auto [mu, s] = Robust(v);
        double xc = (i + 0.5) * w;
        int n = g.GetN();
        g.SetPoint(n, xc, mu);
        g.SetPointError(n, 0, 1.25 * s / std::sqrt((double)v.size()) + 0.003);
        xmin = std::min(xmin, xc);
        xmax = std::max(xmax, xc);
    }
    if(g.GetN() < 3)
    {
        std::cout << "  WARNING: too few slices for the d ridge\n";
        return r;
    }
    TF1 f("fr", g.GetN() >= 5 ? "pol2" : "pol1");
    g.Fit(&f, "QN");
    r.p0 = f.GetParameter(0);
    r.p1 = f.GetParameter(1);
    r.p2 = g.GetN() >= 5 ? f.GetParameter(2) : 0;
    r.xmin = xmin;
    r.xmax = xmax;
    if(gOut)
        *gOut = g;
    return r;
}

// full calibration for one estimator and a set of eps edges
// sgn = true: bins in signed eps; P-truth-poor bins (< kMinP) take the sep offset and the
// u-space proton core of the unsigned calibration "ref" at the same |eps|
const int kMinP = 15;
Calib Calibrate(const std::vector<Ev>& ev, int k, const std::vector<double>& edges, std::ostream& log,
                bool sgn = false, const Calib* ref = nullptr)
{
    Calib cal;
    cal.sgn = sgn;
    int nb = edges.size() - 1;
    cal.b.resize(nb);
    // 1) d ridges per bin
    for(int i = 0; i < nb; i++)
    {
        std::vector<std::pair<double, double>> pts;
        std::vector<double> epsv;
        for(auto& e : ev)
            if(cal.Var(e) >= edges[i] && cal.Var(e) < edges[i + 1] && e.X[k] > 0)
            {
                epsv.push_back(cal.Var(e));
                if(e.dT())
                    pts.push_back({std::log(e.X[k]), std::log(e.Q)});
            }
        cal.b[i].epsC = Median(epsv);
        cal.b[i].d = FitDRidge(pts);
        cal.b[i].nD = pts.size();
    }
    // 2) sep: global slope c1 from all P-truth, then c0 per bin
    //    (residual of the P-truth w.r.t. ITS OWN bin d ridge, no interpolation here)
    auto binOf = [&](double e)
    {
        for(int i = 0; i < nb; i++)
            if(e >= edges[i] && e < edges[i + 1])
                return i;
        return -1;
    };
    std::vector<double> xs, ds;
    for(auto& e : ev)
    {
        int i = binOf(cal.Var(e));
        if(i < 0 || !e.pT() || e.X[k] <= 0)
            continue;
        double lx = std::log(e.X[k]);
        double dlt = cal.b[i].d.Eval(lx) - std::log(e.Q); // > 0 for protons
        if(dlt < 0.05 || dlt > 0.7)                       // pre-clean (d-like / noise)
            continue;
        xs.push_back(lx);
        ds.push_back(dlt);
    }
    // robust straight-line fit dlt = a + c1 (lx - X0): iterate with clipping
    double a = 0.28, c1 = 0, s = 0.1;
    for(int it = 0; it < 8; it++)
    {
        double sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0, srr = 0;
        for(size_t j = 0; j < xs.size(); j++)
        {
            double x = xs[j] - kX0, y = ds[j];
            if(it > 0 && std::abs(y - a - c1 * x) > 2.5 * s)
                continue;
            sw++;
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
        }
        double den = sw * sxx - sx * sx;
        if(sw < 10 || den == 0)
            break;
        c1 = (sw * sxy - sx * sy) / den;
        a = (sy - c1 * sx) / sw;
        double n = 0;
        for(size_t j = 0; j < xs.size(); j++)
        {
            double r = ds[j] - a - c1 * (xs[j] - kX0);
            if(std::abs(r) < 2.5 * s || it == 0)
            {
                srr += r * r;
                n++;
            }
        }
        s = std::sqrt(srr / std::max(n, 1.)) / (it == 0 ? 1 : 0.9375);
    }
    cal.c1 = c1;
    for(int i = 0; i < nb; i++)
    {
        std::vector<double> v;
        for(auto& e : ev)
        {
            if(binOf(cal.Var(e)) != i || !e.pT() || e.X[k] <= 0)
                continue;
            double lx = std::log(e.X[k]);
            double dlt = cal.b[i].d.Eval(lx) - std::log(e.Q) - c1 * (lx - kX0);
            if(dlt > 0.0 && dlt < 0.8)
                v.push_back(dlt);
        }
        cal.b[i].nP = v.size();
        cal.b[i].c0 = v.size() >= 8 ? Robust(v).first : a;
        if(ref && (int)v.size() < kMinP)
        {
            // borrow sep from the unsigned calibration at |eps| (relative to ITS d ridge -> use sep only)
            double qd, sp;
            ref->At(std::abs(cal.b[i].epsC), kX0, qd, sp);
            cal.b[i].c0 = sp - cal.c1 * 0; // sep at the pivot
        }
    }
    // 3) u-space cores (with the interpolated, continuous calibration)
    for(int i = 0; i < nb; i++)
    {
        std::vector<double> up, ud;
        for(auto& e : ev)
        {
            if(binOf(cal.Var(e)) != i || e.X[k] <= 0)
                continue;
            double u = cal.UE(e, k);
            if(e.pT() && u > -2 && u < 0.8)
                up.push_back(u);
            if(e.dT() && u > 0.2 && u < 2)
                ud.push_back(u);
        }
        if(up.size() >= 8)
            std::tie(cal.b[i].muP, cal.b[i].sP) = Robust(up);
        if(ref && (int)up.size() < kMinP)
        {
            // proton core borrowed from the unsigned bin containing |eps|
            const BinCal* bb = &ref->b.front();
            for(auto& x : ref->b)
                if(std::abs(x.epsC - std::abs(cal.b[i].epsC)) < std::abs(bb->epsC - std::abs(cal.b[i].epsC)))
                    bb = &x;
            cal.b[i].muP = bb->muP;
            cal.b[i].sP = bb->sP;
        }
        if(ud.size() >= 8)
            std::tie(cal.b[i].muD, cal.b[i].sD) = Robust(ud);
        log << Form("   %-9s eps %4.0f-%4.0f (med %5.1f): nD %5d nP %4d | d ridge @lnX=4.3: %.3f  "
                    "sep(4.3) %.3f | u: p %.3f+-%.3f  d %.3f+-%.3f  S=%.2f\n",
                    kLabTxt[k], edges[i], edges[i + 1], cal.b[i].epsC, cal.b[i].nD, cal.b[i].nP,
                    cal.b[i].d.Eval(kX0), cal.b[i].c0, cal.b[i].muP, cal.b[i].sP, cal.b[i].muD, cal.b[i].sD,
                    (cal.b[i].muD - cal.b[i].muP) / std::hypot(cal.b[i].sP, cal.b[i].sD));
    }
    log << Form("   %-9s sep slope c1 = %.4f\n", kLabTxt[k], c1);
    return cal;
}

TCutG* ReadCut(const char* file)
{
    auto* f = TFile::Open(file);
    for(auto* k : *f->GetListOfKeys())
    {
        auto* o = ((TKey*)k)->ReadObj();
        if(o->InheritsFrom("TCutG"))
            return (TCutG*)o;
    }
    return nullptr;
}
} // namespace S10

// fold = -1: calibrate and evaluate on all events (default, produces figures)
// fold = 0/1: 2-fold cross-validation: calibrate with entry%2 == fold, evaluate on the other
//             half only (numbers of events are then ~half); writes step10_summary_cv<fold>.txt
void Step10_PIDCutsVsEps(int fold = -1)
{
    using namespace S10;
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kViridis);
    std::ofstream txt(fold < 0 ? "./Outputs/step10_summary.txt" : Form("./Outputs/step10_summary_cv%d.txt", fold));
    auto both = [&](const TString& s)
    {
        std::cout << s;
        txt << s;
    };

    // ------------------------------------------------------------------ load
    std::map<std::pair<int, int>, std::tuple<bool, float, float, float>> veto;
    {
        TFile fv("./Outputs/step7b.root");
        auto* tv = fv.Get<TTree>("Veto");
        int run, entry;
        bool elTag;
        float r2, ExDp, hQn;
        tv->SetBranchAddress("run", &run);
        tv->SetBranchAddress("entry", &entry);
        tv->SetBranchAddress("elTag", &elTag);
        tv->SetBranchAddress("r2", &r2);
        tv->SetBranchAddress("ExDp", &ExDp);
        tv->SetBranchAddress("hQn", &hQn);
        for(Long64_t i = 0; i < tv->GetEntries(); i++)
        {
            tv->GetEntry(i);
            veto[{run, entry}] = {elTag, r2, ExDp, hQn};
        }
    }
    std::vector<Ev> ev;
    {
        TFile ff("./Outputs/step2_fits_all.root");
        auto* t = ff.Get<TTree>("Fits");
        int run, entry;
        bool inP, inD;
        double eps, uz, Q, ex, rawTL, TL, sFirst, rhAR, rhPC;
        t->SetBranchAddress("run", &run);
        t->SetBranchAddress("entry", &entry);
        t->SetBranchAddress("inP", &inP);
        t->SetBranchAddress("inD", &inD);
        t->SetBranchAddress("eps", &eps);
        t->SetBranchAddress("uz", &uz);
        t->SetBranchAddress("Qtot", &Q);
        t->SetBranchAddress("exTL", &ex);
        t->SetBranchAddress("rawTL", &rawTL);
        t->SetBranchAddress("TL", &TL);
        t->SetBranchAddress("sFirst", &sFirst);
        t->SetBranchAddress("RHalf_AR", &rhAR);
        t->SetBranchAddress("RHalf_PC", &rhPC);
        // Step 11a: RawTL in mm (first -> last voxel as ActRoot, coordinates in mm), with the
        // RebinZ-bin z and with the fine z, and RawTL in raw units with the fine z
        std::map<std::pair<int, int>, std::array<float, 3>> l11;
        {
            TFile fl("./Outputs/step11_lengths.root");
            auto* tl = fl.Get<TTree>("L");
            int r, en;
            float a, b, c;
            tl->SetBranchAddress("run", &r);
            tl->SetBranchAddress("entry", &en);
            tl->SetBranchAddress("rawTLmm", &a);
            tl->SetBranchAddress("rawTLmmF", &b);
            tl->SetBranchAddress("rawTLF", &c);
            for(Long64_t i = 0; i < tl->GetEntries(); i++)
            {
                tl->GetEntry(i);
                l11[{r, en}] = {a, b, c};
            }
        }
        int nMiss = 0;
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            auto it = veto.find({run, entry});
            if(it == veto.end())
            {
                nMiss++;
                continue;
            }
            Ev e;
            e.run = run;
            e.entry = entry;
            e.eps = eps;
            e.uz = uz;
            e.epsS = uz >= 0 ? eps : -eps;
            e.Q = Q;
            e.ex = ex;
            e.X[0] = rawTL;
            e.X[1] = TL;
            e.X[2] = TL - sFirst;
            e.X[3] = rhAR;
            e.X[4] = rhAR - sFirst;
            e.X[5] = rhPC - sFirst;
            auto il = l11.find({run, entry});
            for(int j = 0; j < 3; j++)
                e.X[6 + j] = il != l11.end() ? il->second[j] : -1;
            e.fid = rawTL > kFidLo && rawTL < kFidHi;
            e.inP = inP;
            e.inD = inD;
            std::tie(e.elTag, e.r2, e.ExDp, e.hQn) = it->second;
            ev.push_back(e);
        }
        both(Form("Loaded %zu L1 events (%d without veto info)\n", ev.size(), nMiss));
    }
    int nPT = 0, nDT = 0;
    for(auto& e : ev)
    {
        nPT += e.pT();
        nDT += e.dT();
    }
    both(Form("P-truth %d   D-truth %d\n\n", nPT, nDT));

    std::vector<Ev> evEval;
    if(fold >= 0)
    {
        std::vector<Ev> evCal;
        for(auto& e : ev)
            ((e.entry % 2 == fold) ? evCal : evEval).push_back(e);
        both(Form("CROSS-VALIDATION fold %d: calibration %zu events, evaluation %zu events\n", fold, evCal.size(),
                  evEval.size()));
        ev.swap(evCal);
    }
    // ------------------------------------------------------------------ calibrate
    const std::vector<double> fine {0, 10, 20, 30, 40, 45, 50, 55, 60, 65, 75};
    const std::vector<double> glob {0, 90};
    const std::vector<double> fineS {-75, -65, -60, -55, -50, -45, -40, -30, -20, -10, 0,
                                     10,  20,  30,  40,  45,  50,  55,  60,  65,  75};
    Calib calE[kNK], calG[kNK], calS[kNK];
    both("=== Calibration, eps-dependent (fine bins) ===\n");
    for(int k = 0; k < kNK; k++)
        calE[k] = Calibrate(ev, k, fine, txt);
    both("=== Calibration, global (eps-independent) ===\n");
    for(int k = 0; k < kNK; k++)
        calG[k] = Calibrate(ev, k, glob, txt);
    both("=== Calibration, SIGNED eps (+ towards cathode, - towards pad plane) ===\n");
    for(int k = 0; k < kNK; k++)
        calS[k] = Calibrate(ev, k, fineS, txt, true, &calE[k]);
    std::cout << "(calibration tables in step10_summary.txt)\n";

    if(fold >= 0)
        ev.swap(evEval); // from here on: evaluation sample
    // ------------------------------------------------------------------ selections
    // every selection is restricted to the fiducial RawTL range of the official cut
    // s = 0 official graphical cut; for estimator k (s = 1+4k+v):
    //   v=0 global u-cut (90 % p), v=1 |eps|-dependent u-cut (90 % p),
    //   v=2 signed-eps-dependent u-cut (90 % p), v=3 signed-eps u-cut with the SAME proton
    //   efficiency as the official cut in each eps class (iso-efficiency comparison)
    const int nC = kCls.size() - 1;
    const int nV = 4;
    const int nS = 1 + nV * kNK;
    std::vector<TString> sName {"official cut (RawTL)"};
    for(int k = 0; k < kNK; k++)
    {
        sName.push_back(Form("%s global 90%%", kLabTxt[k]));
        sName.push_back(Form("%s |eps| 90%%", kLabTxt[k]));
        sName.push_back(Form("%s signed 90%%", kLabTxt[k]));
        sName.push_back(Form("%s signed iso-eff", kLabTxt[k]));
    }
    const Calib* calV[3] {calG, calE, calS};
    const double k90 = 1.2816;
    std::vector<std::vector<double>> kIso(kNK, std::vector<double>(nC, k90));
    auto passK = [&](const Ev& e, int k, int var, double kz)
    {
        if(!e.fid || e.X[k] <= 0)
            return false;
        const Calib& c = calV[var][k];
        double u = c.UE(e, k), lo, hi;
        c.CutE(e, lo, hi, kz);
        return u > lo && u < hi;
    };
    auto pass = [&](const Ev& e, int s)
    {
        if(s == 0)
            return e.fid && e.inP;
        int k = (s - 1) / nV, v = (s - 1) % nV;
        int c = Cls(e.eps);
        if(v == 3)
            return passK(e, k, 2, c >= 0 ? kIso[k][c] : k90);
        return passK(e, k, v, k90);
    };
    // iso-efficiency thresholds
    {
        std::vector<double> effOff(nC, 0), np(nC, 0);
        for(auto& e : ev)
        {
            int c = Cls(e.eps);
            if(c < 0 || !e.pT() || !e.fid)
                continue;
            np[c]++;
            effOff[c] += e.inP;
        }
        for(int c = 0; c < nC; c++)
            effOff[c] /= std::max(np[c], 1.);
        for(int k = 0; k < kNK; k++)
            for(int c = 0; c < nC; c++)
            {
                for(double kz = -1.5; kz < 5; kz += 0.01)
                {
                    double n = 0;
                    for(auto& e : ev)
                        if(Cls(e.eps) == c && e.pT() && e.fid)
                            n += passK(e, k, 2, kz);
                    if(n / std::max(np[c], 1.) >= effOff[c])
                    {
                        kIso[k][c] = kz;
                        break;
                    }
                }
            }
    }
    // store u for all events (output tree)
    if(fold < 0)
    {
        TFile fo("./Outputs/step10.root", "recreate");
        TTree to("U", "linearised PID");
        int run, entry;
        float eps, ex, uE[kNK], uG[kNK], uS[kNK];
        bool sel[nS], pT, dT, fid;
        to.Branch("run", &run);
        to.Branch("entry", &entry);
        to.Branch("eps", &eps);
        to.Branch("ex", &ex);
        to.Branch("pT", &pT);
        to.Branch("dT", &dT);
        to.Branch("fid", &fid);
        for(int k = 0; k < kNK; k++)
        {
            to.Branch(Form("uE_%s", kKey[k]), &uE[k]);
            to.Branch(Form("uG_%s", kKey[k]), &uG[k]);
            to.Branch(Form("uS_%s", kKey[k]), &uS[k]);
        }
        to.Branch("sel", sel, Form("sel[%d]/O", nS));
        for(auto& e : ev)
        {
            run = e.run;
            entry = e.entry;
            eps = e.eps;
            ex = e.ex;
            pT = e.pT();
            dT = e.dT();
            fid = e.fid;
            for(int k = 0; k < kNK; k++)
            {
                uE[k] = calE[k].U(e.eps, e.X[k], e.Q);
                uG[k] = calG[k].U(e.eps, e.X[k], e.Q);
                uS[k] = calS[k].UE(e, k);
            }
            for(int s = 0; s < nS; s++)
                sel[s] = pass(e, s);
            to.Fill();
        }
        to.Write();
        TNamed names("selections", "");
        TString all;
        for(int s = 0; s < nS; s++)
            all += Form("%d: %s\n", s, sName[s].Data());
        names.SetTitle(all);
        names.Write();
    }

    // ------------------------------------------------------------------ evaluation
    both("\n=== Performance per eps class (fiducial RawTL in [16.9, 80]) ===\n");
    both("eff_p: P-truth kept | eff_d: D-truth (elastic d) accepted | win: events in Ex(d,p) [4.8,6.3] |\n"
         "C: elastic d in the window (heavy-tag estimate) | res+veto: C*(1-effEl) after the heavy veto |\n"
         "bnd: events with -1.5<Ex<4 (signal yield) | kz: u_hi = mu_p + kz sigma_p\n");
    std::vector<std::vector<double>> effP(nS, std::vector<double>(nC)), effD = effP, Cw = effP, Nw = effP, Nb = effP;
    for(int c = 0; c < nC; c++)
    {
        both(Form("--- eps %g-%g ---\n", kCls[c], kCls[c + 1]));
        both(Form("%-26s %6s %7s %5s %6s %6s %8s %5s %5s\n", "selection", "eff_p", "eff_d", "win", "C", "C/win",
                  "res+veto", "bnd", "kz"));
        for(int s = 0; s < nS; s++)
        {
            double np = 0, npk = 0, nd = 0, ndk = 0, w = 0, wt = 0, bnd = 0;
            for(auto& e : ev)
            {
                if(Cls(e.eps) != c || !e.fid)
                    continue;
                bool ok = pass(e, s);
                if(e.pT())
                {
                    np++;
                    npk += ok;
                }
                if(e.dT())
                {
                    nd++;
                    ndk += ok;
                }
                if(!ok)
                    continue;
                if(e.ex > kWinLo && e.ex < kWinHi)
                {
                    w++;
                    wt += e.elTag;
                }
                if(e.ex > -1.5 && e.ex < 4)
                    bnd++;
            }
            double C = std::max(0., (wt - kPdp[c] * w) / (kEffEl[c] - kPdp[c]));
            effP[s][c] = npk / std::max(np, 1.);
            effD[s][c] = ndk / std::max(nd, 1.);
            Cw[s][c] = C;
            Nw[s][c] = w;
            Nb[s][c] = bnd;
            double kz = s == 0 ? 0 : ((s - 1) % nV == 3 ? kIso[(s - 1) / nV][c] : k90);
            both(Form("%-26s %6.3f %7.4f %5.0f %6.1f %6.2f %8.1f %5.0f %5.2f\n", sName[s].Data(), effP[s][c],
                      effD[s][c], w, C, C / std::max(w, 1.), C * (1 - kEffEl[c]), bnd, kz));
        }
    }

    // ------------------------------------------------------------------ ROC (eff_d vs eff_p) per class
    // scan of u_hi (lower bound fixed at mu_p - 4 sigma_p), eps-dependent and global, estimator k
    auto roc = [&](int k, int var, int c)
    {
        auto* g = new TGraph();
        const Calib& cal = calV[var][k];
        std::vector<double> up, ud;
        for(auto& e : ev)
        {
            if(Cls(e.eps) != c || e.X[k] <= 0 || !e.fid)
                continue;
            double u = cal.UE(e, k), lo, hi;
            cal.CutE(e, lo, hi, 1.2816);
            // express u in units of sigma_p relative to mu_p: z = (u - mu_p)/sigma_p, so the
            // threshold scan is a common z for all eps inside the class
            // lo = mu_p - 4 s_p, hi = mu_p + 1.2816 s_p  ->  recover mu_p, s_p at this eps
            double sp = (hi - lo) / (4 + 1.2816);
            double muP = lo + 4 * sp;
            double z = (u - muP) / sp;
            if(u < lo)
                continue; // same lower bound for all thresholds
            if(e.pT())
                up.push_back(z);
            if(e.dT())
                ud.push_back(z);
        }
        int np = 0, nd = 0;
        for(auto& e : ev)
            if(Cls(e.eps) == c && e.X[k] > 0 && e.fid)
            {
                np += e.pT();
                nd += e.dT();
            }
        std::sort(up.begin(), up.end());
        std::sort(ud.begin(), ud.end());
        for(double z = -2; z <= 6; z += 0.05)
        {
            double ep = (std::upper_bound(up.begin(), up.end(), z) - up.begin()) / (double)std::max(np, 1);
            double ed = (std::upper_bound(ud.begin(), ud.end(), z) - ud.begin()) / (double)std::max(nd, 1);
            g->SetPoint(g->GetN(), ep, std::max(ed, 1e-5));
        }
        return g;
    };

    if(fold >= 0)
        return;
    // ------------------------------------------------------------------ export TCutG (RawTL, Qtot)
    // one polygon per signed-eps bin (cut evaluated at the bin median, 90 % p working point),
    // restricted to the fiducial RawTL range. The exact (eps-interpolated) cut is the bit
    // sel[3] of tree U in step10.root (selection names stored there as TNamed "selections").
    {
        TFile fc("./Outputs/step10_cuts_RawTL_signedEps.root", "recreate");
        const Calib& c = calS[0];
        for(size_t i = 0; i < c.b.size(); i++)
        {
            double em = c.b[i].epsC, lo, hi;
            c.Cut(em, lo, hi, k90);
            auto* g = new TCutG(Form("p_epsS_%+03.0f_%+03.0f", fineS[i], fineS[i + 1]), 0);
            g->SetVarX("RawTL");
            g->SetVarY("Qtot");
            std::vector<double> xs;
            for(double x = kFidLo; x <= kFidHi + 1e-9; x += 0.5)
                xs.push_back(x);
            auto qAt = [&](double x, double u)
            {
                double qd, sep;
                c.At(em, std::log(x), qd, sep);
                return std::exp(qd - sep + u * sep);
            };
            for(double x : xs)
                g->SetPoint(g->GetN(), x, qAt(x, hi));
            for(auto it = xs.rbegin(); it != xs.rend(); ++it)
                g->SetPoint(g->GetN(), *it, qAt(*it, lo));
            g->SetPoint(g->GetN(), xs.front(), qAt(xs.front(), hi));
            g->SetTitle(Form("p cut, signed eps in [%g, %g) (median %.1f), u in [%.3f, %.3f]", fineS[i], fineS[i + 1],
                             em, lo, hi));
            g->Write();
        }
        both("TCutG per signed-eps bin -> ./Outputs/step10_cuts_RawTL_signedEps.root\n");
    }
    // ======================================================== FIGURES
    // ---- F1: PID planes with ridges and new cuts (estimators 0..2) per class
    {
        auto* cp = ReadCut("../../PostAnalysis/Cuts/pid_p_l1_7Li.root");
        auto* cd = ReadCut("../../PostAnalysis/Cuts/pid_d_l1_7Li.root");
        TCanvas c1("c1", "", 2500, 2000);
        c1.Divide(5, 4, 0.002, 0.002);
        const int rows[4] {0, 1, 2, 4};
        const double xmaxK[kNK] {75, 175, 175, 175, 175, 175, 175, 175, 75};
        for(int r = 0; r < 4; r++)
            for(int c = 0; c < nC; c++)
            {
                int k = rows[r];
                const double* xmax = xmaxK;
                c1.cd(r * 5 + c + 1);
                gPad->SetLogz();
                gPad->SetRightMargin(0.12);
                gPad->SetLeftMargin(0.13);
                auto* h = new TH2D(Form("pl%d%d", k, c),
                                   Form("%s, #varepsilon %g-%g#circ;%s %s;Q_{tot} (a.u.)", kLab[k], kCls[c], kCls[c + 1],
                                        kLab[k], k == 0 ? "(raw units)" : "(mm)"),
                                   200, 0, xmax[k], 200, 0, 2.2e5);
                for(auto& e : ev)
                    if(Cls(e.eps) == c)
                        h->Fill(e.X[k], e.Q);
                h->GetYaxis()->SetMaxDigits(3);
                h->Draw("col");
                // ridges + eps-dependent cut at the class median eps
                std::vector<double> ee;
                for(auto& e : ev)
                    if(Cls(e.eps) == c)
                        ee.push_back(e.eps);
                double em = Median(ee);
                double lo, hi;
                calE[k].Cut(em, lo, hi);
                auto* gd = new TGraph();
                auto* gp = new TGraph();
                auto* gh = new TGraph();
                auto* gl = new TGraph();
                for(double x = 4; x < xmax[k]; x += 1)
                {
                    double qd, sep;
                    calE[k].At(em, std::log(x), qd, sep);
                    double qp = qd - sep;
                    gd->SetPoint(gd->GetN(), x, std::exp(qd));
                    gp->SetPoint(gp->GetN(), x, std::exp(qp));
                    gh->SetPoint(gh->GetN(), x, std::exp(qp + hi * sep));
                    gl->SetPoint(gl->GetN(), x, std::exp(qp + lo * sep));
                }
                gd->SetLineColor(kMagenta + 1);
                gp->SetLineColor(kRed + 1);
                gd->SetLineStyle(2);
                gp->SetLineStyle(2);
                gh->SetLineColor(kBlack);
                gl->SetLineColor(kBlack);
                gh->SetLineWidth(2);
                gl->SetLineWidth(2);
                for(auto* g : {gd, gp})
                    g->SetLineWidth(2);
                for(auto* g : {gd, gp, gh, gl})
                    g->Draw("l same");
                if(k == 0)
                {
                    cp->SetLineColor(kRed);
                    cp->SetLineWidth(3);
                    cp->SetLineStyle(1);
                    cp->Draw("same");
                    cd->SetLineColor(kOrange + 1);
                    cd->SetLineWidth(2);
                    cd->Draw("same");
                }
            }
        c1.SaveAs("./Outputs/step10_pid_planes.png");
    }

    // ---- F2: systematic shifts vs eps (from the fine-bin calibrations); F2b same vs SIGNED eps
    for(int sg = 0; sg < 2; sg++)
    {
        TCanvas c2(Form("c2_%d", sg), "", 1800, 1300);
        const Calib* CC = sg ? calS : calE;
        const double xlo = sg ? -75 : 0;
        c2.Divide(2, 2);
        // reference X for each estimator: median X of the D-truth with eps<20
        double xref[kNK];
        for(int k = 0; k < kNK; k++)
        {
            std::vector<double> v;
            for(auto& e : ev)
                if(e.dT() && e.eps < 20 && e.X[k] > 0)
                    v.push_back(e.X[k]);
            xref[k] = Median(v);
        }
        TLegend* leg = new TLegend(0.14, 0.14, 0.55, 0.42);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        const char* ttl[4] {"d ridge: Q_{d}(X_{ref},#varepsilon) / Q_{d}(X_{ref},#varepsilon#approx0)",
                            "p ridge: Q_{p}(X_{ref},#varepsilon) / Q_{p}(X_{ref},#varepsilon#approx0)",
                            "separation ln(Q_{d}/Q_{p}) at X_{ref}",
                            "separation power S = (#mu_{d}-#mu_{p})/#sqrt{#sigma_{p}^{2}+#sigma_{d}^{2}}"};
        double ylo[4] {0.6, 0.6, 0.0, 0}, yhi[4] {1.25, 1.25, 0.4, 7};
        for(int pnl = 0; pnl < 4; pnl++)
        {
            c2.cd(pnl + 1);
            gPad->SetGridy();
            auto* fr = gPad->DrawFrame(xlo, ylo[pnl], 75, yhi[pnl],
                                       Form("%s;%s;", ttl[pnl], sg ? "signed #varepsilon (deg)   [- pad plane | + cathode]" : "#varepsilon (deg)"));
            fr->GetXaxis()->SetTitleSize(0.045);
            for(int k = 0; k < kNKfig; k++)
            {
                if(sg && !(k == 0 || k == 2 || k == 5))
                    continue;
                auto* g = new TGraph();
                const auto& B = CC[k].b;
                double lx = std::log(xref[k]);
                // reference = bin closest to eps = 0
                const BinCal* b0 = &B[0];
                for(auto& b : B)
                    if(std::abs(b.epsC) < std::abs(b0->epsC))
                        b0 = &b;
                double qd0 = b0->d.Eval(lx), qp0 = qd0 - (b0->c0 + CC[k].c1 * (lx - kX0));
                for(auto& b : B)
                {
                    double qd = b.d.Eval(lx), sep = b.c0 + CC[k].c1 * (lx - kX0), y = 0;
                    if(pnl == 0)
                        y = std::exp(qd - qd0);
                    if(pnl == 1)
                        y = std::exp(qd - sep - qp0);
                    if(pnl == 2)
                        y = sep;
                    if(pnl == 3)
                        y = (b.muD - b.muP) / std::hypot(b.sP, b.sD);
                    g->SetPoint(g->GetN(), b.epsC, y);
                }
                g->SetMarkerStyle(20 + k);
                g->SetMarkerColor(kCol[k]);
                g->SetLineColor(kCol[k]);
                g->SetLineWidth(2);
                g->Draw("lp same");
                if(pnl == 0)
                    leg->AddEntry(g, Form("%s (X_{ref} = %.0f)", kLab[k], xref[k]), "lp");
            }
            if(pnl == 0)
                leg->Draw();
        }
        c2.SaveAs(sg ? "./Outputs/step10_signed.png" : "./Outputs/step10_ridge_shift.png");
    }

    // ---- F3: u distributions per class (TL, eps-dependent vs global) for the truth samples + p-cut events
    {
        TCanvas c3("c3", "", 2500, 1500);
        c3.Divide(5, 3, 0.002, 0.002);
        for(int row = 0; row < 3; row++)
            for(int c = 0; c < nC; c++)
            {
                c3.cd(row * 5 + c + 1);
                gPad->SetLogy();
                const int kk = row == 0 ? 1 : (row == 1 ? 2 : 0);
                const Calib& cal = calV[row][kk];
                auto* hp = new TH1D(Form("up%d%d", row, c),
                                    Form("u(%s) %s, #varepsilon %g-%g#circ;u  (p = 0, d = 1);norm.", kLab[kk],
                                         row == 0 ? "global" : (row == 1 ? "|#varepsilon|" : "#varepsilon signed"),
                                         kCls[c], kCls[c + 1]),
                                    120, -1.5, 2.5);
                auto* hd = (TH1D*)hp->Clone(Form("ud%d%d", row, c));
                auto* ha = (TH1D*)hp->Clone(Form("ua%d%d", row, c));
                for(auto& e : ev)
                {
                    if(Cls(e.eps) != c)
                        continue;
                    if(!e.fid)
                        continue;
                    double u = cal.UE(e, kk);
                    if(e.pT())
                        hp->Fill(u);
                    if(e.dT())
                        hd->Fill(u);
                    if(e.inP)
                        ha->Fill(u);
                }
                for(auto* h : {hp, hd, ha})
                    if(h->Integral() > 0)
                        h->Scale(1. / h->Integral());
                hp->SetLineColor(kRed + 1);
                hd->SetLineColor(kBlue + 1);
                ha->SetLineColor(kBlack);
                ha->SetLineStyle(2);
                for(auto* h : {hp, hd, ha})
                    h->SetLineWidth(2);
                hp->SetMinimum(1e-4);
                hp->SetMaximum(1);
                hp->Draw("hist");
                hd->Draw("hist same");
                ha->Draw("hist same");
                std::vector<double> ee;
                for(auto& e : ev)
                    if(Cls(e.eps) == c)
                        ee.push_back(e.eps);
                double lo, hi;
                cal.Cut(Median(ee), lo, hi);
                auto* l = new TLine(hi, 1e-4, hi, 1);
                l->SetLineColor(kGreen + 2);
                l->SetLineWidth(2);
                l->Draw();
                if(row == 0 && c == 0)
                {
                    auto* lg = new TLegend(0.5, 0.66, 0.89, 0.89);
                    lg->SetBorderSize(0);
                    lg->SetFillStyle(0);
                    lg->AddEntry(hp, "P-truth", "l");
                    lg->AddEntry(hd, "D-truth (heavy tag)", "l");
                    lg->AddEntry(ha, "official p cut", "l");
                    lg->AddEntry(l, "u_{hi} (90 % p)", "l");
                    lg->Draw();
                }
            }
        c3.SaveAs("./Outputs/step10_u_distributions.png");
    }

    // ---- F4: ROC per class
    {
        TCanvas c4("c4", "", 2500, 560);
        c4.Divide(5, 1, 0.002, 0.002);
        for(int c = 0; c < nC; c++)
        {
            c4.cd(c + 1);
            gPad->SetLogy();
            gPad->SetGrid();
            gPad->DrawFrame(0.5, 1e-4, 1.0, 0.5,
                            Form("#varepsilon %g-%g#circ;eff. on protons (P-truth);d accepted (D-truth)", kCls[c],
                                 kCls[c + 1]));
            TLegend* lg = nullptr;
            if(c == 0)
            {
                lg = new TLegend(0.13, 0.55, 0.6, 0.89);
                lg->SetBorderSize(0);
                lg->SetFillStyle(0);
            }
            const char* vlab[3] {"global", "|#varepsilon|", "#varepsilon signed"};
            for(int k : {0, 1, 2, 5})
                for(int dep = 0; dep < 3; dep++)
                {
                    auto* g = roc(k, dep, c);
                    g->SetLineColor(kCol[k]);
                    g->SetLineWidth(2);
                    g->SetLineStyle(dep == 2 ? 1 : (dep == 1 ? 7 : 3));
                    g->Draw("l same");
                    if(lg)
                        lg->AddEntry(g, Form("%s %s", kLab[k], vlab[dep]), "l");
                }
            auto* m = new TGraph(1);
            m->SetPoint(0, effP[0][c], std::max(effD[0][c], 1.1e-4));
            m->SetMarkerStyle(29);
            m->SetMarkerSize(2.5);
            m->Draw("p same");
            if(lg)
            {
                lg->AddEntry(m, "official cut", "p");
                lg->Draw();
            }
        }
        c4.SaveAs("./Outputs/step10_roc.png");
    }

    // ---- F5: Ex spectra per class: official cut, best eps-dependent cut, + heavy veto
    {
        // best estimator per class = lowest eff_d among eps-dependent cuts
        TCanvas c5("c5", "", 2500, 560);
        c5.Divide(5, 1, 0.002, 0.002);
        for(int c = 0; c < nC; c++)
        {
            c5.cd(c + 1);
            int sB = 3;
            for(int k = 0; k < kNKfig; k++)
                if(effD[3 + nV * k][c] < effD[sB][c])
                    sB = 3 + nV * k;
            auto* h0 = new TH1D(Form("ex0%d", c),
                                Form("#varepsilon %g-%g#circ;E_{x} (MeV);counts / 100 keV", kCls[c], kCls[c + 1]), 120,
                                -2, 10);
            auto* h1 = (TH1D*)h0->Clone(Form("ex1%d", c));
            auto* h2 = (TH1D*)h0->Clone(Form("ex2%d", c));
            for(auto& e : ev)
            {
                if(Cls(e.eps) != c || !e.fid)
                    continue;
                if(pass(e, 0))
                    h0->Fill(e.ex);
                if(pass(e, sB))
                {
                    h1->Fill(e.ex);
                    if(!e.elTag)
                        h2->Fill(e.ex);
                }
            }
            h0->SetLineColor(kGray + 2);
            h0->SetFillColorAlpha(kGray, 0.4);
            h1->SetLineColor(kBlue + 1);
            h2->SetLineColor(kRed + 1);
            h1->SetLineWidth(2);
            h2->SetLineWidth(2);
            h0->Draw("hist");
            h1->Draw("hist same");
            h2->Draw("hist same");
            auto* lg = new TLegend(0.42, 0.68, 0.89, 0.89);
            lg->SetBorderSize(0);
            lg->SetFillStyle(0);
            lg->SetTextSize(0.04);
            lg->AddEntry(h0, "official cut", "f");
            lg->AddEntry(h1, Form("u-cut %s #varepsilon signed", kLab[(sB - 3) / nV]), "l");
            lg->AddEntry(h2, "+ heavy veto", "l");
            lg->Draw();
        }
        c5.SaveAs("./Outputs/step10_Ex.png");
    }

    // ---- F6 (Step 11 request): RawTL in raw units vs RawTL converted to mm (and fine z)
    {
        TCanvas c6("c6", "", 2400, 700);
        c6.Divide(3, 1, 0.002, 0.002);
        const int ks[5] {0, 6, 7, 8, 2};
        // (a) separation power vs eps, |eps| calibration, and the global calibration as a line
        c6.cd(1);
        gPad->SetGridy();
        gPad->SetLeftMargin(0.13);
        gPad->DrawFrame(0, 1.5, 75, 4.2,
                        "separation power S, |#varepsilon|-dependent calibration;#varepsilon (deg);S = "
                        "(#mu_{d}-#mu_{p})/#sqrt{#sigma_{p}^{2}+#sigma_{d}^{2}}");
        auto* lg = new TLegend(0.13, 0.13, 0.75, 0.45);
        lg->SetBorderSize(0);
        lg->SetFillStyle(0);
        for(int j = 0; j < 5; j++)
        {
            int k = ks[j];
            auto* g = new TGraph();
            for(auto& b : calE[k].b)
                g->SetPoint(g->GetN(), b.epsC, (b.muD - b.muP) / std::hypot(b.sP, b.sD));
            g->SetLineColor(kCol[k]);
            g->SetMarkerColor(kCol[k]);
            g->SetMarkerStyle(20 + j);
            g->SetLineWidth(2);
            g->Draw("lp same");
            auto& b0 = calG[k].b[0];
            double S0 = (b0.muD - b0.muP) / std::hypot(b0.sP, b0.sD);
            auto* l = new TLine(0, S0, 75, S0);
            l->SetLineColor(kCol[k]);
            l->SetLineStyle(2);
            l->Draw();
            lg->AddEntry(g, Form("%s  (global calib.: S = %.2f, dashed)", kLab[k], S0), "lp");
        }
        lg->Draw();
        // (b) eff_d per class: global cut vs |eps| cut, RawTL vs RawTL_mm
        c6.cd(2);
        gPad->SetLogy();
        gPad->SetGrid();
        auto* fr = gPad->DrawFrame(-0.5, 2e-3, nC - 0.5, 1,
                                   "elastic d accepted (90 % p working point);#varepsilon class;eff_{d} (D-truth)");
        for(int c = 0; c < nC; c++)
            fr->GetXaxis()->SetBinLabel(fr->GetXaxis()->FindBin(c), Form("%g-%g", kCls[c], kCls[c + 1]));
        fr->GetXaxis()->SetLabelSize(0.05);
        fr->GetXaxis()->LabelsOption("h");
        fr->GetXaxis()->SetTitleOffset(1.2);
        auto* lg2 = new TLegend(0.13, 0.62, 0.7, 0.89);
        lg2->SetBorderSize(0);
        lg2->SetFillStyle(0);
        int jj = 0;
        for(int k : {0, 6})
            for(int v : {0, 1, 2})
            {
                auto* g = new TGraph();
                for(int c = 0; c < nC; c++)
                    g->SetPoint(c, c + (jj - 2.5) * 0.05, std::max(effD[1 + nV * k + v][c], 2.1e-3));
                g->SetLineColor(kCol[k]);
                g->SetMarkerColor(kCol[k]);
                g->SetLineStyle(v == 0 ? 3 : (v == 1 ? 7 : 1));
                g->SetMarkerStyle(v == 0 ? 24 : (v == 1 ? 25 : 20));
                g->SetLineWidth(2);
                g->Draw("lp same");
                lg2->AddEntry(g, Form("%s, %s", kLab[k], v == 0 ? "global" : (v == 1 ? "|#varepsilon|" : "#varepsilon signed")),
                              "lp");
                jj++;
            }
        auto* m0 = new TGraph();
        for(int c = 0; c < nC; c++)
            m0->SetPoint(c, c, effD[0][c]);
        m0->SetMarkerStyle(29);
        m0->SetMarkerSize(2.2);
        m0->Draw("p same");
        lg2->AddEntry(m0, "official cut", "p");
        lg2->Draw();
        // (c) ROC 60-75: RawTL, RawTL_mm, RawTL_mm fine z, |eps| and signed
        c6.cd(3);
        gPad->SetLogy();
        gPad->SetGrid();
        gPad->DrawFrame(0.5, 1e-3, 1.0, 0.5, "#varepsilon 60-75#circ;eff. on protons (P-truth);d accepted (D-truth)");
        auto* lg3 = new TLegend(0.13, 0.55, 0.6, 0.89);
        lg3->SetBorderSize(0);
        lg3->SetFillStyle(0);
        for(int k : {0, 6, 7})
            for(int dep : {1, 2})
            {
                auto* g = roc(k, dep, nC - 1);
                g->SetLineColor(kCol[k]);
                g->SetLineWidth(2);
                g->SetLineStyle(dep == 2 ? 1 : 7);
                g->Draw("l same");
                lg3->AddEntry(g, Form("%s %s", kLab[k], dep == 1 ? "|#varepsilon|" : "#varepsilon signed"), "l");
            }
        auto* m = new TGraph(1);
        m->SetPoint(0, effP[0][nC - 1], effD[0][nC - 1]);
        m->SetMarkerStyle(29);
        m->SetMarkerSize(2.5);
        m->Draw("p same");
        lg3->AddEntry(m, "official cut", "p");
        lg3->Draw();
        c6.SaveAs("./Outputs/step10_rawTL_mm.png");
    }
    both("\nDone: ./Outputs/step10.root, step10_summary.txt, step10_*.png\n");
}
