// =============================================================================
// Step8_LightPID_Common.h
// -----------------------------------------------------------------------------
// Shared definitions for the Step8 light-only PID study:
//   * eps classes used for every figure of merit
//   * training / control samples (all built from light-particle info only)
//   * eps calibration of charge-scale features (proton and deuteron medians)
//   * figure of merit on the Ex spectrum of the p-cut events
// =============================================================================
#ifndef Step8_LightPID_Common_h
#define Step8_LightPID_Common_h

#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TMath.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

namespace S8
{
// eps classes for the figures of merit
const std::vector<double> kEpsEdges {0, 20, 40, 50, 60, 75};
inline int EpsClass(double eps)
{
    for(size_t k = 0; k + 1 < kEpsEdges.size(); k++)
        if(eps >= kEpsEdges[k] && eps < kEpsEdges[k + 1])
            return k;
    return -1;
}
inline int NClasses() { return kEpsEdges.size() - 1; }

// ---------------------------------------------------------------- samples
// Clean protons: p cut and Ex(8Li) below the d-contamination region.
//  - "eff" sample (bound states, figure of merit):  -1.5 < Ex < 2.6
//  - "train/calib" sample (more statistics at high eps): -1.5 < Ex < 4.0
//    (elastic d reconstructed as (d,p) never fall below 4.0 MeV: < 6e-4 of the d cut)
inline bool IsCleanP(bool inP, double ex) { return inP && ex > -1.5 && ex < 2.6; }
inline bool IsTrainP(bool inP, double ex) { return inP && ex > -1.5 && ex < 4.0; }
// Deuterons: elastic kinematics with the d hypothesis (|Ex(7Li)| < 0.6 MeV, ~3 sigma)
//  - inside the d cut  ("B_dcut", biased to high charge at large eps)
//  - outside the p cut ("B_all" = d cut + events between / outside both cuts)
inline bool IsDcut(bool inD, double exDD) { return inD && std::abs(exDD) < 0.6; }
inline bool IsDnotP(bool inP, double exDD) { return !inP && std::abs(exDD) < 0.6; }

// ---------------------------------------------------------------- calibration
// Charge-scale features drop with eps (ballistic deficit). They are normalised as
//   z = (f - muP(eps)) / (muD(eps) - muP(eps))   -> ~0 for p, ~1 for d
// with muP/muD = pol2 fits of the medians of the clean-p / elastic-d samples in 5 deg bins.
struct Calib
{
    std::map<std::string, TF1*> muP, muD;
    double Z(const std::string& f, double val, double eps) const
    {
        double e = std::clamp(eps, 0., 75.);
        double p = muP.at(f)->Eval(e), d = muD.at(f)->Eval(e);
        return (val - p) / (d - p);
    }
};

inline double MedianOf(std::vector<double> v)
{
    if(v.empty())
        return 0;
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// ---------------------------------------------------------------- Ex figure of merit
// For one eps class and one selection:
//   nGS   : p-cut events with -1.5 < Ex < 2.6 (bound states of 8Li)
//   nSBlo : p-cut events with 3.0 < Ex < 4.6   (control: real 8Li strength / continuum)
//   nSBhi : p-cut events with 6.6 < Ex < 9.0
//   nWin  : p-cut events with 5.3 < Ex < 6.2  (d contamination window)
//   excess: nWin - (counts in [4.6,5.1] + [6.4,6.9]) * 0.9/1.0  (sideband subtraction)
//   aTpl  : number of d from a fit in [3,9] MeV of  a * T_d(Ex) + pol2,  T_d = Ex(p hyp.)
//           spectrum of the elastic d of the d cut in the same eps class (normalised)
struct FOM
{
    double nGS {}, nSBlo {}, nSBhi {}, nWin {}, excess {}, eExcess {}, aTpl {}, eTpl {};
};

inline void TemplateFit(TH1D* hData, TH1D* hTpl, double& a, double& ea)
{
    a = 0;
    ea = 0;
    if(hData->Integral() < 5 || hTpl->Integral() <= 0)
        return;
    TH1D* tpl = (TH1D*)hTpl->Clone("tplTmp");
    tpl->SetDirectory(nullptr);
    tpl->Scale(1. / tpl->Integral());
    double bw = hData->GetBinWidth(1);
    auto f = new TF1("fTpl",
                     [tpl, bw](double* x, double* p)
                     {
                         int b = tpl->FindBin(x[0]);
                         double t = (b >= 1 && b <= tpl->GetNbinsX()) ? tpl->GetBinContent(b) : 0;
                         // template normalised to 1 event per tpl-binwidth -> per data bin
                         return p[0] * t * bw / tpl->GetBinWidth(1) + p[1] + p[2] * (x[0] - 6) + p[3] * (x[0] - 6) * (x[0] - 6);
                     },
                     3, 9, 4);
    f->SetParameters(0.1 * hData->Integral(), hData->GetBinContent(hData->FindBin(4.5)), 0, 0);
    f->SetParLimits(0, 0, 10 * hData->Integral() + 10);
    hData->Fit(f, "QLN0R"); // Poisson likelihood
    a = f->GetParameter(0);
    ea = f->GetParError(0);
    delete f;
    delete tpl;
}

} // namespace S8
#endif
