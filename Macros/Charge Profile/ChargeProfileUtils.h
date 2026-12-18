// =============================================================================
// ChargeProfileUtils.h
// -----------------------------------------------------------------------------
// Common tools for the L1 charge-profile study (Macros/Charge Profile)
//
//  * Geometry: conversion pad units -> mm as in ActRoot's MergerDetector
//      voxel  -> ((x+0.5)*pad, (y+0.5)*pad, (z+0.5)*DriftFactor)
//      line   -> (p.x*pad, p.y*pad, p.z*DriftFactor)   (the fit already used +0.5)
//  * Inclination of the track w.r.t. the pad plane: eps = asin(|u_z|)
//      eps = 0  -> parallel to the pad plane  (phi = +-90 deg)
//      eps = 90 -> perpendicular (towards cathode or pad plane, phi = 0 / 180)
//  * Charge profiles:
//      - ActRootProfile(): exact replica of MergerDetector::ComputeQProfile()
//      - PadColumnProfile(): alternative method proposed here (see report)
//  * BraggModel: SRIM dE/dx(residual range) convolved with a gaussian of width
//      sigma along the track, tabulated in sigma -> fast fits with free (A, R, sigma)
//      and the "half-maximum" range R_half of the fitted curve.
//  * GET response: h(t) = exp(-3 t/tau) sin(t/tau) (t/tau)^3 (Giovinazzo et al.,
//      NIM A 840 (2016) 15), tau set so that the peaking time = 1 us. Used to
//      compute the ballistic deficit of the "peak height" for long signals.
//  * ExCalculator: same reconstruction as PostAnalysis/Pipes/Pipe2_Ex.cxx for L1
// =============================================================================
#ifndef ChargeProfileUtils_h
#define ChargeProfileUtils_h

#include "ActKinematics.h"
#include "ActMergerData.h"
#include "ActParticle.h"
#include "ActSRIM.h"

#include "Math/Point3D.h"
#include "Math/Vector3D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TH1D.h"
#include "TMath.h"
#include "TSpline.h"

#include "Fit/Fitter.h"
#include "Math/Functor.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace CP
{
using XYZPoint = ROOT::Math::XYZPoint;
using XYZVector = ROOT::Math::XYZVector;

// ---------------------------------------------------------------- constants
constexpr double kPad {2.0};            // mm
constexpr double kDriftFactor {2.84032}; // mm / (rebinned) z bin  (configs/detector.conf)
constexpr double kVDrift {8.876};        // mm / us
constexpr double kTPeak {1.0};           // us, GET peaking time
constexpr double kTB {0.080};            // us, GET time bucket (before RebinZ=4)
const std::string kSRIMDir {"../../Calibrations/SRIM/"};
// Input data (v2: FILTERED PostAnalysis trees, "_F")
const char* const kSkimFile {"./Outputs/L1_skim_7Li_F.root"};
const char* const kExPipeFile {"../../PostAnalysis/Outputs/tree_ex_F_7Li_d_p.root"};

// ---------------------------------------------------------------- track
struct Track
{
    std::vector<XYZPoint> pos; // voxel centres in mm
    std::vector<double> q;     // voxel charge (peak height)
    std::vector<bool> sat;     // saturation flag
    XYZPoint rp;               // reaction point (mm)
    XYZPoint rpOnLine;         // RP projected on the light line
    XYZVector u;               // unit direction, from RP towards the end of the track
    double eps {};             // inclination w.r.t. pad plane [deg]
    double sLast {};           // projection of the farthest voxel (= TL in ActRoot)
};

inline Track BuildTrack(const ActRoot::MergerData& m, const std::vector<float>& vx, const std::vector<float>& vy,
                        const std::vector<float>& vz, const std::vector<float>& vq, const std::vector<bool>& vsat,
                        const std::vector<float>& lp, const std::vector<float>& ld,
                        const std::vector<float>* vzf = nullptr) // if given: fine z = (z + frac) * DriftFactor
{
    Track t;
    t.rp = XYZPoint(m.fRP.X(), m.fRP.Y(), m.fRP.Z());
    XYZPoint p0(lp[0] * kPad, lp[1] * kPad, lp[2] * kDriftFactor);
    t.u = XYZVector(ld[0] * kPad, ld[1] * kPad, ld[2] * kDriftFactor).Unit();
    XYZVector mean {};
    for(size_t i = 0; i < vx.size(); i++)
    {
        double zc = (vzf && i < vzf->size()) ? (vz[i] + (*vzf)[i]) : (vz[i] + 0.5);
        XYZPoint p((vx[i] + 0.5) * kPad, (vy[i] + 0.5) * kPad, zc * kDriftFactor);
        t.pos.push_back(p);
        t.q.push_back(vq[i]);
        t.sat.push_back(i < vsat.size() ? (bool)vsat[i] : false);
        mean += XYZVector(p) / vx.size();
    }
    // orientation: from RP to the track
    if((XYZPoint(mean) - t.rp).Dot(t.u) < 0)
        t.u = -t.u;
    // RP projected on line
    t.rpOnLine = p0 + t.u * ((t.rp - p0).Dot(t.u));
    t.eps = std::asin(std::min(1.0, std::abs(t.u.Z()))) * TMath::RadToDeg();
    t.sLast = 0;
    for(auto& p : t.pos)
        t.sLast = std::max(t.sLast, (p - t.rpOnLine).Dot(t.u));
    return t;
}

// ---------------------------------------------------------------- profiles
// (1) Replica of ActRoot MergerDetector::ComputeQProfile (3D, ref = RP)
inline TH1D ActRootProfile(const Track& t, const std::string& name = "hActRoot")
{
    // ActRoot computes the step with the direction in PAD units (z in rebinned time bins)
    XYZVector uPad(t.u.X() / kPad, t.u.Y() / kPad, t.u.Z() / kDriftFactor);
    uPad = uPad.Unit();
    double ds = kPad * std::max({std::abs(uPad.X()), std::abs(uPad.Y()), std::abs(uPad.Z())});
    ds = std::max(ds, 0.5 * kPad);
    int nBins = std::max(2, int(std::ceil((265. + 10.) / ds)));
    TH1D h(name.c_str(), "ActRoot profile;s [mm];Q [au]", nBins, -10, 270);
    h.SetDirectory(nullptr);
    const double div = 1. / 3;
    for(size_t i = 0; i < t.pos.size(); i++)
    {
        for(int ix = -1; ix < 2; ix++)
            for(int iy = -1; iy < 2; iy++)
                for(int iz = -1; iz < 2; iz++)
                {
                    XYZPoint b(t.pos[i].X() + ix * div * kPad, t.pos[i].Y() + iy * div * kPad,
                               t.pos[i].Z() + iz * div * kDriftFactor);
                    double s = (b - t.rpOnLine).Dot(t.u);
                    XYZPoint proj = t.rpOnLine + s * t.u;
                    h.Fill((proj - t.rp).R(), t.q[i] / 27.);
                }
    }
    return h;
}

// (2) Alternative: "pad-column" profile.
//   - Uses ONLY the (x,y) of the pad to place the charge along the track (the z of
//     the voxel is the peak time of a shaped signal and is biased / quantised for
//     inclined tracks).
//   - Each pad charge is spread uniformly over the length of track that crosses a
//     pad column, L = pad / max(|ux|,|uy|)  (exact overlap with the bins).
//   - Optionally divides each pad charge by the ballistic-deficit factor D(dT) of
//     the GET peak height, dT = L |u_z| / v_drift  (see BallisticDeficit()).
class GETResponse;
inline TH1D PadColumnProfile(const Track& t, double binW = 1.0, const GETResponse* get = nullptr,
                             const std::string& name = "hPadCol");

// ---------------------------------------------------------------- GET response
class GETResponse
{
    double fTau {};
    std::vector<double> fDT, fD; // tabulated deficit
public:
    explicit GETResponse(double tPeak = kTPeak, double sigmaT = 0.12)
    {
        // peaking time of exp(-3x) sin(x) x^3 in units of tau
        double xBest {}, yBest {-1};
        for(double x = 0.01; x < 5; x += 1e-4)
        {
            double y = std::exp(-3 * x) * std::sin(x) * x * x * x;
            if(y > yBest)
            {
                yBest = y;
                xBest = x;
            }
        }
        fTau = tPeak / xBest;
        // Tabulate deficit D(dT): peak of h (x) [rect(dT) (x) gauss(sigmaT)] normalised to charge, relative to dT->0
        const double dt = 0.005;
        auto h = [&](double tt) { return tt <= 0 ? 0. : std::exp(-3 * tt / fTau) * std::sin(tt / fTau) * std::pow(tt / fTau, 3); };
        std::vector<double> hv;
        for(double tt = 0; tt < 12; tt += dt)
            hv.push_back(h(tt));
        auto peakFor = [&](double dT)
        {
            // current: uniform over dT, smeared with gaussian sigmaT, unit total charge
            int nI = std::max(1, (int)std::round((dT + 8 * sigmaT) / dt));
            std::vector<double> cur(nI, 0.);
            double sum = 0;
            for(int k = 0; k < nI; k++)
            {
                double tt = k * dt - 4 * sigmaT;
                double a = (tt + 0.5 * dt), lo = 0, hi = dT;
                double val;
                if(sigmaT > 0)
                    val = 0.5 * (TMath::Erf((a - lo) / (std::sqrt(2) * sigmaT)) - TMath::Erf((a - hi) / (std::sqrt(2) * sigmaT)));
                else
                    val = (a >= lo && a <= hi) ? 1 : 0;
                if(dT <= 0)
                    val = TMath::Gaus(a, 0, std::max(sigmaT, 1e-3), true) * dt;
                cur[k] = val;
                sum += val;
            }
            for(auto& c : cur)
                c /= sum;
            double best = 0;
            for(size_t n = 0; n < hv.size() + nI; n++)
            {
                double y = 0;
                for(int k = 0; k < nI; k++)
                    if(n >= (size_t)k && n - k < hv.size())
                        y += cur[k] * hv[n - k];
                best = std::max(best, y);
            }
            return best;
        };
        double ref = peakFor(0);
        for(double dT = 0; dT <= 20; dT += (dT < 3 ? 0.02 : 0.2))
        {
            fDT.push_back(dT);
            fD.push_back(peakFor(dT) / ref);
        }
    }
    double Tau() const { return fTau; }
    double Response(double tt) const
    {
        return tt <= 0 ? 0. : std::exp(-3 * tt / fTau) * std::sin(tt / fTau) * std::pow(tt / fTau, 3);
    }
    // peak-height / charge relative to a point-like charge
    double Deficit(double dT) const
    {
        if(dT <= 0)
            return 1;
        if(dT >= fDT.back())
            return fD.back() * fDT.back() / dT;
        auto it = std::upper_bound(fDT.begin(), fDT.end(), dT);
        size_t i = it - fDT.begin();
        double f = (dT - fDT[i - 1]) / (fDT[i] - fDT[i - 1]);
        return fD[i - 1] + f * (fD[i] - fD[i - 1]);
    }
};

inline double PadChord(const XYZVector& u)
{
    double m = std::max(std::abs(u.X()), std::abs(u.Y()));
    return (m < 1e-3) ? 1e3 : kPad / m; // 3D length of track crossing one pad column (through its centre)
}

inline TH1D PadColumnProfile(const Track& t, double binW, const GETResponse* get, const std::string& name)
{
    int nBins = int(std::ceil(280. / binW));
    TH1D h(name.c_str(), "Pad-column profile;s [mm];Q [au]", nBins, -10, -10 + nBins * binW);
    h.SetDirectory(nullptr);
    double L = std::min(PadChord(t.u), 60.);
    double uxy2 = t.u.X() * t.u.X() + t.u.Y() * t.u.Y();
    double dT = L * std::abs(t.u.Z()) / kVDrift;
    double corr = get ? 1. / get->Deficit(dT) : 1.;
    for(size_t i = 0; i < t.pos.size(); i++)
    {
        // s from the (x,y) of the pad only
        double sc;
        if(uxy2 > 1e-6)
            sc = ((t.pos[i].X() - t.rpOnLine.X()) * t.u.X() + (t.pos[i].Y() - t.rpOnLine.Y()) * t.u.Y()) / uxy2;
        else
            sc = (t.pos[i] - t.rpOnLine).Dot(t.u);
        double a = sc - 0.5 * L, b = sc + 0.5 * L;
        double q = t.q[i] * corr;
        // exact overlap with bins
        int b0 = std::max(1, h.FindBin(a)), b1 = std::min(nBins, h.FindBin(b));
        for(int k = b0; k <= b1; k++)
        {
            double lo = std::max(a, h.GetBinLowEdge(k)), hi = std::min(b, h.GetBinLowEdge(k) + binW);
            if(hi > lo)
                h.AddBinContent(k, q * (hi - lo) / L);
        }
    }
    h.Scale(1. / binW); // charge per mm
    return h;
}

// ---------------------------------------------------------------- Bragg model
// g_sigma(u) = int_0^inf S(E(r)) G(r - u; sigma) dr  with u = R - s (distance to the end)
class BraggModel
{
    std::vector<double> fSig;              // sigma grid
    double fUmin {-25}, fUmax {}, fDu {0.1};
    std::vector<std::vector<double>> fG;   // [isig][iu]
    std::vector<double> fUHalf, fUPeak;    // half-maximum (distal) and peak positions vs sigma
    std::vector<double> fGPeak;
public:
    BraggModel(ActPhysics::SRIM* srim, const std::string& key, double rMax = 300)
    {
        fUmax = rMax;
        // stopping power vs residual range r
        const double dr = 0.02;
        std::vector<double> r, S;
        for(double rr = dr / 2; rr < rMax + 30; rr += dr)
        {
            double E = srim->EvalEnergy(key, rr);
            r.push_back(rr);
            S.push_back(E > 0 ? srim->EvalStoppingPower(key, E) : 0);
        }
        for(double s = 0.2; s <= 8.001; s += 0.1)
            fSig.push_back(s);
        int nU = int((fUmax - fUmin) / fDu) + 1;
        for(double sg : fSig)
        {
            std::vector<double> g(nU, 0.);
            for(int iu = 0; iu < nU; iu++)
            {
                double u = fUmin + iu * fDu;
                double sum = 0;
                int k0 = std::max(0, int((u - 6 * sg) / dr)), k1 = std::min((int)r.size() - 1, int((u + 6 * sg) / dr) + 1);
                for(int k = k0; k <= k1; k++)
                    sum += S[k] * std::exp(-0.5 * std::pow((r[k] - u) / sg, 2));
                g[iu] = sum * dr / (std::sqrt(2 * TMath::Pi()) * sg);
            }
            // peak and distal half max
            int ip = std::max_element(g.begin(), g.begin() + int((40 - fUmin) / fDu)) - g.begin();
            double gmax = g[ip];
            double uh = fUmin;
            for(int iu = ip; iu > 0; iu--)
                if(g[iu - 1] < 0.5 * gmax)
                {
                    uh = fUmin + (iu - 1) * fDu + fDu * (0.5 * gmax - g[iu - 1]) / (g[iu] - g[iu - 1]);
                    break;
                }
            fUPeak.push_back(fUmin + ip * fDu);
            fUHalf.push_back(uh);
            fGPeak.push_back(gmax);
            fG.push_back(std::move(g));
        }
    }
    double SigMin() const { return fSig.front(); }
    double SigMax() const { return fSig.back(); }
    // value at distance u from the end, for a given sigma (bilinear interpolation)
    double G(double u, double sg) const
    {
        sg = std::clamp(sg, fSig.front(), fSig.back());
        double fs = (sg - fSig.front()) / 0.1;
        int is = std::min((int)fSig.size() - 2, (int)fs);
        double ws = fs - is;
        if(u <= fUmin || u >= fUmax)
            return 0;
        double fu = (u - fUmin) / fDu;
        int iu = std::min((int)fG[0].size() - 2, (int)fu);
        double wu = fu - iu;
        auto v = [&](int s) { return fG[s][iu] * (1 - wu) + fG[s][iu + 1] * wu; };
        return v(is) * (1 - ws) + v(is + 1) * ws;
    }
    double Interp(const std::vector<double>& vec, double sg) const
    {
        sg = std::clamp(sg, fSig.front(), fSig.back());
        double fs = (sg - fSig.front()) / 0.1;
        int is = std::min((int)fSig.size() - 2, (int)fs);
        double ws = fs - is;
        return vec[is] * (1 - ws) + vec[is + 1] * ws;
    }
    double UHalf(double sg) const { return Interp(fUHalf, sg); } // distance from end to distal half max (<0 -> beyond R)
    double UPeak(double sg) const { return Interp(fUPeak, sg); }
    double GPeak(double sg) const { return Interp(fGPeak, sg); }
    // model value: A * g(R - s; sigma)
    double Eval(double s, double A, double R, double sg) const { return A * G(R - s, sg); }
};

// ---------------------------------------------------------------- fit
struct FitResult
{
    bool ok {false};
    double A {}, R {}, sigma {};
    double eR {}, eSigma {};
    double rHalf {};    // position where the fitted curve falls to half its maximum (distal edge)
    double rPeak {};    // position of the fitted maximum
    double chi2n {};    // sum (d-m)^2 / sum d^2 in fit range (scale-free quality)
    double roughness {};// sum |d_i - d_{i-1}| / (2 max): sawtooth estimator of the DATA profile
    double sMin {}, sMax {};
};

// Roughness ("sawtooth") estimator: total variation normalised to the profile height;
// a clean Bragg curve has TV ~ 2*max (one rise + one fall) -> roughness ~ 1
inline double Roughness(const TH1D& h)
{
    double tv = 0, mx = h.GetMaximum();
    if(mx <= 0)
        return -1;
    for(int i = 2; i <= h.GetNbinsX(); i++)
        tv += std::abs(h.GetBinContent(i) - h.GetBinContent(i - 1));
    return tv / (2 * mx);
}

// Fit A*g(R-s; sigma) to a profile. fitStart: first s used (mm).
inline FitResult FitProfile(const TH1D& h, const BraggModel& model, double Rinit, double fitStart = 15.,
                            bool freeSigma = true, double sigmaFix = 1.5)
{
    FitResult res;
    int ib = h.GetMaximumBin();
    double ymax = h.GetBinContent(ib);
    if(ymax <= 0)
        return res;
    // last bin above 5% of max
    int last = ib;
    for(int i = h.GetNbinsX(); i >= ib; i--)
        if(h.GetBinContent(i) > 0.05 * ymax)
        {
            last = i;
            break;
        }
    double sMax = h.GetBinCenter(last) + 15;
    // first bin above 20% of max (beginning of the visible track, after the L1 exclusion zone)
    int first = 1;
    for(int i = 1; i <= ib; i++)
        if(h.GetBinContent(i) > 0.2 * ymax)
        {
            first = i;
            break;
        }
    double sMin = std::max({fitStart, h.GetXaxis()->GetXmin(), h.GetBinCenter(first) + 3.});
    std::vector<double> xs, ys;
    for(int i = 1; i <= h.GetNbinsX(); i++)
    {
        double x = h.GetBinCenter(i);
        if(x < sMin || x > sMax)
            continue;
        xs.push_back(x);
        ys.push_back(h.GetBinContent(i));
    }
    if(xs.size() < 6)
        return res;
    auto chi2 = [&](const double* p)
    {
        double c = 0;
        for(size_t i = 0; i < xs.size(); i++)
        {
            double m = model.Eval(xs[i], p[0], p[1], p[2]);
            c += (ys[i] - m) * (ys[i] - m);
        }
        return c;
    };
    ROOT::Math::Functor fcn(chi2, 3);
    ROOT::Fit::Fitter fitter;
    double sig0 = freeSigma ? 2.0 : sigmaFix;
    double A0 = ymax / model.GPeak(sig0);
    double pars[3] {A0, Rinit, sig0};
    fitter.SetFCN(fcn, pars);
    fitter.Config().ParSettings(0).SetLimits(0, 100 * A0);
    fitter.Config().ParSettings(1).SetLimits(std::max(5., Rinit - 40), Rinit + 40);
    fitter.Config().ParSettings(1).SetStepSize(0.5);
    if(freeSigma)
        fitter.Config().ParSettings(2).SetLimits(model.SigMin(), model.SigMax());
    else
        fitter.Config().ParSettings(2).Fix();
    fitter.Config().MinimizerOptions().SetPrintLevel(-1);
    fitter.Config().SetMinimizer("Minuit2", "Migrad");
    // scan the initial R to avoid local minima of the sawtooth profiles
    double best = 1e30, bestR = Rinit;
    for(double r = Rinit - 20; r <= Rinit + 20; r += 1)
    {
        double p[3] {A0, r, sig0};
        // optimal A analytically for this R
        double num = 0, den = 0;
        for(size_t i = 0; i < xs.size(); i++)
        {
            double g = model.Eval(xs[i], 1, r, sig0);
            num += g * ys[i];
            den += g * g;
        }
        if(den <= 0)
            continue;
        p[0] = num / den;
        double c = chi2(p);
        if(c < best)
        {
            best = c;
            bestR = r;
            pars[0] = p[0];
        }
    }
    pars[1] = bestR;
    fitter.Config().ParSettings(0).SetValue(pars[0]);
    fitter.Config().ParSettings(1).SetValue(bestR);
    fitter.Config().ParSettings(1).SetLimits(std::max(5., bestR - 25), bestR + 25);
    bool ok = fitter.FitFCN();
    const auto& r = fitter.Result();
    res.ok = ok && r.IsValid();
    res.A = r.Parameter(0);
    res.R = r.Parameter(1);
    res.sigma = r.Parameter(2);
    res.eR = r.ParError(1);
    res.eSigma = r.ParError(2);
    res.rHalf = res.R - model.UHalf(res.sigma);
    res.rPeak = res.R - model.UPeak(res.sigma);
    double num = 0, den = 0;
    for(size_t i = 0; i < xs.size(); i++)
    {
        double m = model.Eval(xs[i], res.A, res.R, res.sigma);
        num += (ys[i] - m) * (ys[i] - m);
        den += ys[i] * ys[i];
    }
    res.chi2n = den > 0 ? num / den : -1;
    res.roughness = Roughness(h);
    res.sMin = sMin;
    res.sMax = sMax;
    return res;
}

// ActRoot's range: smoothed profile, spline, distal point at max/5
inline double ActRootRangeFromProfile(TH1D h)
{
    if(h.GetEntries() <= 0 && h.Integral() <= 0)
        return 0;
    h.Smooth();
    int mb = h.GetMaximumBin();
    double xMax = h.GetBinCenter(mb), yMax = h.GetBinContent(mb);
    TSpline3 sp(&h, "b2,e2", 0, 0);
    for(double x = xMax; x < h.GetXaxis()->GetXmax(); x += 0.05)
        if(sp.Eval(x) < yMax / 5)
            return x;
    return h.GetXaxis()->GetXmax();
}

// ---------------------------------------------------------------- Ex (as Pipe2_Ex for L1)
class ExCalculator
{
    ActPhysics::SRIM fSrim;
    std::unique_ptr<ActPhysics::Kinematics> fKin;
    double fE0 {};
    std::string fBeam, fLight;

public:
    ExCalculator(const std::string& beam = "7Li", const std::string& target = "d", const std::string& light = "p",
                 const std::string& srimLight = "1H")
        : fBeam(beam), fLight(light)
    {
        fSrim.ReadTable(light, kSRIMDir + srimLight + "_900mb_CF4_95-5.txt");
        fSrim.ReadTable(beam, kSRIMDir + beam + "_900mb_CF4_95-5.txt");
        fSrim.ReadTable("mylar", kSRIMDir + beam + "_Mylar.txt");
        ActPhysics::Particle pb {beam}, pt {target}, pl {light};
        double e = 7.558 * pb.GetAMU();
        e = fSrim.Slow("mylar", e, 0.0168);
        e = fSrim.Slow(beam, e, 60);
        fE0 = e;
        fKin = std::make_unique<ActPhysics::Kinematics>(pb, pt, pl, fE0);
    }
    double EVertex(double range) { return fSrim.EvalEnergy(fLight, range); }
    double Ex(double range, double thetaDeg, double rpx)
    {
        double ebeam = fSrim.Slow(fBeam, fE0, rpx);
        fKin->SetBeamEnergy(ebeam);
        return fKin->ReconstructExcitationEnergy(EVertex(range), thetaDeg * TMath::DegToRad());
    }
    ActPhysics::SRIM* GetSRIM() { return &fSrim; }
};

} // namespace CP
#endif
