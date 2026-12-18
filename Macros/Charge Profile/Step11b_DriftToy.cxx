// =============================================================================
// Step11b_DriftToy.cxx
// -----------------------------------------------------------------------------
// Toy (same signal chain as Step5: SRIM deposits, Gaussian diffusion over 2x2 mm pads,
// GET shaper 1 us peaking, ONE sample per pad = peak height, ADC saturation 3700,
// threshold 60, gain fixed by a parallel proton Bragg pad of ~3000) to explain the
// dependence of the L1 charge on the DIRECTION of the track (towards the cathode or
// towards the pad plane).  Differences with respect to Step5:
//   * the direction (sign of u_z) is fixed, the vertex is at the beam height of the
//     data (118 mm from the pad plane)
//   * the transverse AND longitudinal diffusion follow the drift distance of each
//     deposit, sigma(d) = sqrt(0.8596 + 0.003634 d) mm  (d in mm from the pad plane)
// Each effect can be switched off to see which one produces the asymmetry:
//   M0 full                      : drift-dependent diffusion, threshold, saturation
//   M1 diffusion frozen at 118 mm: what remains = arrival order of the charge at the
//                                  shaper (+ z quantisation): the "direction-only" effect
//   M2 no saturation             : M0 without the ADC clip
//   M3 no threshold              : M0 with threshold 0
// Observables per (species, eps, direction, mode): Qtot (sum of pad amplitudes above
// threshold), fraction of saturated pads in the last third, charge-weighted transverse
// RMS of the last third (compared with the data in Step11c).
// Output: ./Outputs/step11b_toy.txt, step11b_toy.png, step11b_toy.root
// Usage : root -l -b -q 'Step11b_DriftToy.cxx+O(100,0,0,0.006)'   (diffusion tuned to the data)
//         root -l -b -q 'Step11b_DriftToy.cxx+O(25,1)'            (diffusion scan)
// =============================================================================
#include "TCanvas.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TTree.h"

#include <fstream>
#include <iostream>
#include <map>

#include "ChargeProfileUtils.h"

namespace S11b
{
const double kSat {3700};
const double kZv {118};
TRandom3 rng(777);
// transverse/longitudinal diffusion sigma^2 = gA + gB d  (d = drift distance in mm)
// default: Simulation/Macros/GetDiffusionParameters (used in Step5); calib = 1 scans it
// against the measured width of the data tracks (Step11c) -> sigma^2 = 0.006 d (gA = 0)
double gA {0.8596}, gB {0.003634};
double SigDiff(double d) { return std::sqrt(gA + gB * std::max(d, 0.)); }

// GET response convolved with a Gaussian of sigma (us), peak-normalised (as Step5)
struct Resp
{
    double dt {0.002}, tPeak {};
    int off {};
    std::vector<double> v;
    Resp(const CP::GETResponse& get, double sigT)
    {
        int n = int(12 / dt);
        std::vector<double> h(n);
        for(int i = 0; i < n; i++)
            h[i] = get.Response(i * dt);
        off = int(5 * sigT / dt) + 1;
        std::vector<double> g(2 * off + 1);
        double nrm = 0;
        for(int k = -off; k <= off; k++)
            nrm += g[k + off] = std::exp(-0.5 * std::pow(k * dt / sigT, 2));
        v.assign(n + off, 0);
        for(int i = 0; i < n + off; i++)
        {
            double s = 0;
            for(int k = -off; k <= off; k++)
            {
                int j = i - off - k;
                if(j >= 0 && j < n)
                    s += g[k + off] / nrm * h[j];
            }
            v[i] = s;
        }
        int im = std::max_element(v.begin(), v.end()) - v.begin();
        double mx = v[im];
        for(auto& x : v)
            x /= mx;
        tPeak = im * dt - off * dt;
    }
    double operator()(double t) const
    {
        double fi = t / dt + off;
        int i = (int)fi;
        if(i < 0 || i + 1 >= (int)v.size())
            return 0;
        double w = fi - i;
        return v[i] * (1 - w) + v[i + 1] * w;
    }
};

struct Out
{
    double Q {}, Qint {}, fsat3 {}, w3 {}, maxW {}, L {}; // L: apparent length (first->last pad, RawTL-like, mm)
};

// mode: 0 full, 1 diffusion frozen at the vertex height, 2 no saturation, 3 no threshold
Out Simulate(ActPhysics::SRIM& srim, const std::string& key, double R, double epsDeg, int sgn, int mode, double gain,
             const std::vector<Resp>& resps, const std::vector<double>& respD)
{
    Out o;
    const double deg = TMath::DegToRad();
    double az = rng.Uniform(0, 2 * TMath::Pi());
    CP::XYZVector u(std::cos(epsDeg * deg) * std::cos(az), std::cos(epsDeg * deg) * std::sin(az),
                    sgn * std::sin(epsDeg * deg));
    CP::XYZPoint rp(rng.Uniform(100, 102), rng.Uniform(100, 102), kZv);
    struct Dep
    {
        double t, w;
        int ir;
    };
    std::map<std::pair<int, int>, std::vector<Dep>> pads;
    std::map<std::pair<int, int>, double> padS; // mean path position (for the thirds)
    double E = srim.EvalEnergy(key, R);
    const double step = 0.2;
    double sEnd = 0;
    for(double s = 0; s < R + 1; s += step)
    {
        double Ep = srim.Slow(key, E, step);
        if(Ep < 0 || !std::isfinite(Ep))
            Ep = 0;
        double dE = E - Ep;
        E = Ep;
        if(dE <= 0)
            break;
        sEnd = s;
        CP::XYZPoint p = rp + (s + 0.5 * step) * u;
        double d = p.Z();
        double dDiff = mode == 1 ? kZv : d;
        double sig = SigDiff(dDiff);
        // longitudinal response table: nearest tabulated drift
        int ir = 0;
        for(size_t k = 1; k < respD.size(); k++)
            if(std::abs(respD[k] - dDiff) < std::abs(respD[ir] - dDiff))
                ir = k;
        double q = dE * gain;
        int ix0 = (int)std::floor((p.X() - 3.5 * sig) / CP::kPad), ix1 = (int)std::floor((p.X() + 3.5 * sig) / CP::kPad);
        int iy0 = (int)std::floor((p.Y() - 3.5 * sig) / CP::kPad), iy1 = (int)std::floor((p.Y() + 3.5 * sig) / CP::kPad);
        for(int ix = ix0; ix <= ix1; ix++)
        {
            double fx = 0.5 * (TMath::Erf(((ix + 1) * CP::kPad - p.X()) / (std::sqrt(2) * sig)) -
                               TMath::Erf((ix * CP::kPad - p.X()) / (std::sqrt(2) * sig)));
            for(int iy = iy0; iy <= iy1; iy++)
            {
                double fy = 0.5 * (TMath::Erf(((iy + 1) * CP::kPad - p.Y()) / (std::sqrt(2) * sig)) -
                                   TMath::Erf((iy * CP::kPad - p.Y()) / (std::sqrt(2) * sig)));
                double w = q * fx * fy;
                if(w < 1e-3)
                    continue;
                pads[{ix, iy}].push_back({d / CP::kVDrift, w, ir});
                padS[{ix, iy}] += w * s;
            }
        }
        if(Ep <= 0)
            break;
    }
    double thr = mode == 3 ? 0 : 60;
    double sat = mode == 2 ? 1e30 : kSat;
    double tbPhase = rng.Uniform(0, CP::kTB);
    // xy line for the transverse distance
    double nxy = std::hypot(u.X(), u.Y());
    double ux = u.X() / nxy, uy = u.Y() / nxy;
    double sw3 = 0, swd3 = 0, sMin = 1e9, sMax = -1e9;
    int n3 = 0, ns3 = 0;
    for(auto& [k, dep] : pads)
    {
        double W = 0, tmin = 1e9, tmax = -1e9;
        for(auto& x : dep)
        {
            W += x.w;
            tmin = std::min(tmin, x.t);
            tmax = std::max(tmax, x.t);
        }
        o.maxW = std::max(o.maxW, W);
        double best = -1, tBest = 0;
        int n0 = (int)std::floor((tmin - 0.6 - tbPhase) / CP::kTB), n1 = (int)std::ceil((tmax + 3.0 - tbPhase) / CP::kTB);
        for(int n = n0; n <= n1; n++)
        {
            double tt = n * CP::kTB + tbPhase, sg = 0;
            for(auto& x : dep)
                sg += x.w * resps[x.ir](tt - x.t);
            if(sg > best)
            {
                best = sg;
                tBest = tt - resps[dep.front().ir].tPeak;
            }
        }
        if(best < thr)
            continue;
        double qv = std::min(best, sat);
        {
            // voxel as in the data: pad centre, z = peak time quantised to the RebinZ bin
            double zq = (std::floor(tBest * CP::kVDrift / CP::kDriftFactor) + 0.5) * CP::kDriftFactor;
            CP::XYZPoint pv((k.first + 0.5) * CP::kPad, (k.second + 0.5) * CP::kPad, zq);
            double sv = (pv - rp).Dot(u);
            sMin = std::min(sMin, sv);
            sMax = std::max(sMax, sv);
        }
        o.Q += qv;
        o.Qint += W;
        double sMean = padS[k] / W;
        if(sMean > 2. / 3 * sEnd)
        {
            double px = (k.first + 0.5) * CP::kPad - rp.X(), py = (k.second + 0.5) * CP::kPad - rp.Y();
            double dperp = px * uy - py * ux;
            sw3 += qv;
            swd3 += qv * dperp * dperp;
            n3++;
            ns3 += best >= kSat;
        }
    }
    o.fsat3 = n3 ? double(ns3) / n3 : 0;
    o.L = sMax > sMin ? sMax - sMin : 0;
    o.w3 = sw3 > 0 ? std::sqrt(swd3 / sw3) : 0;
    return o;
}
} // namespace S11b

// calib = 1: scan of (gA, gB) against the measured transverse RMS of the last third (Step11c)
void Step11b_DriftToy(int nTracks = 80, int calib = 0, double a = -1, double b = -1)
{
    using namespace S11b;
    gStyle->SetOptStat(0);
    ActPhysics::SRIM srim;
    srim.ReadTable("p", CP::kSRIMDir + "1H_900mb_CF4_95-5.txt");
    srim.ReadTable("d", CP::kSRIMDir + "2H_900mb_CF4_95-5.txt");
    CP::GETResponse get;
    std::vector<double> respD {10, 40, 70, 100, 130, 160, 190, 220, 250};
    std::vector<Resp> resps;
    double gain = 1;
    auto setup = [&]()
    {
        resps.clear();
        for(double d : respD)
            resps.emplace_back(get, SigDiff(d) / CP::kVDrift);
        // gain: parallel proton (R = 100 mm) with the largest pad (integrated charge) ~ 3000, as Step5
        double s = 0;
        for(int i = 0; i < 40; i++)
            s += Simulate(srim, "p", 100, 0, 1, 0, 1.0, resps, respD).maxW;
        gain = 3000. / (s / 40);
    };
    if(calib)
    {
        // data (Step11c, D-truth, last third): eps 40-50: + 1.145 (d3 171 mm), - 0.886 (69 mm)
        //                                      eps 65-75: + 1.240 (201 mm),    - 0.913 (44 mm)
        std::cout << "  gA     gB    | w3 45+ (1.145) 45- (0.886) | 67+ (1.240) 67- (0.913)\n";
        for(double A : {0.0, 0.1, 0.2, 0.35, 0.8596})
            for(double B : {0.003634, 0.0045, 0.0055, 0.0065})
            {
                gA = A;
                gB = B;
                setup();
                double w[4] {};
                int j = 0;
                for(double e : {45., 67.})
                    for(int sg : {1, -1})
                    {
                        for(int i = 0; i < nTracks; i++)
                            w[j] += Simulate(srim, "d", 70, e, sg, 0, gain, resps, respD).w3 / nTracks;
                        j++;
                    }
                std::cout << Form("  %.3f %.5f | %8.3f %8.3f | %8.3f %8.3f\n", A, B, w[0], w[1], w[2], w[3]);
            }
        return;
    }
    if(a >= 0)
        gA = a;
    if(b >= 0)
        gB = b;
    setup();
    std::cout << "diffusion sigma^2 = " << gA << " + " << gB << " d ;  gain = " << gain << '\n';
    std::ofstream txt("./Outputs/step11b_toy.txt");
    auto both = [&](const TString& s)
    {
        std::cout << s;
        txt << s;
    };
    const double R = 70; // mm, same length for p and d (PID compares at fixed length)
    const std::vector<double> epsV {5, 15, 25, 35, 45, 52.5, 57.5, 62.5, 70};
    const char* mName[4] {"M0 full", "M1 diffusion frozen", "M2 no saturation", "M3 no threshold"};
    both(Form("Toy: R = %.0f mm, vertex at %.0f mm from the pad plane, %d tracks per point\n", R, kZv, nTracks));
    both("dlnQ = ln Q(+cathode) - ln Q(-pad plane); w3 / fsat3: transverse RMS / saturated fraction, last third\n");
    TGraphErrors *g[2][4], *gL[2][4];
    for(int sp = 0; sp < 2; sp++)
        for(int md = 0; md < 4; md++)
        {
            g[sp][md] = new TGraphErrors();
            gL[sp][md] = new TGraphErrors();
        }
    TFile fo("./Outputs/step11b_toy.root", "recreate");
    TTree to("T", "toy");
    int tsp, tmd, tsg;
    double teps, tQ, tQint, tf, tw, tL;
    to.Branch("sp", &tsp);
    to.Branch("mode", &tmd);
    to.Branch("sgn", &tsg);
    to.Branch("eps", &teps);
    to.Branch("Q", &tQ);
    to.Branch("Qint", &tQint);
    to.Branch("fsat3", &tf);
    to.Branch("w3", &tw);
    to.Branch("L", &tL);
    for(int sp = 0; sp < 2; sp++)
    {
        const char* key = sp ? "d" : "p";
        for(int md = 0; md < 4; md++)
        {
            both(Form("--- %s, %s ---\n", key, mName[md]));
            both(Form("%5s %9s %8s %9s %8s %8s %8s %8s %8s %8s\n", "eps", "dlnQ", "err", "dlnL", "err", "Q-/Q0",
                      "w3 +", "w3 -", "fsat3 +", "fsat3 -"));
            double Q00 = 0;
            for(double e : epsV)
            {
                double sl[2] {}, sl2[2] {}, sw[2] {}, sf[2] {}, sq[2] {}, sL[2] {}, sL2[2] {};
                for(int sg = 0; sg < 2; sg++)
                    for(int i = 0; i < nTracks; i++)
                    {
                        auto o = Simulate(srim, key, R, e, sg ? -1 : 1, md, gain, resps, respD);
                        double l = std::log(o.Q);
                        sl[sg] += l;
                        sl2[sg] += l * l;
                        double lL = std::log(std::max(o.L, 1.));
                        sL[sg] += lL;
                        sL2[sg] += lL * lL;
                        sw[sg] += o.w3;
                        sf[sg] += o.fsat3;
                        sq[sg] += o.Q;
                        tsp = sp;
                        tmd = md;
                        tsg = sg ? -1 : 1;
                        teps = e;
                        tQ = o.Q;
                        tQint = o.Qint;
                        tf = o.fsat3;
                        tw = o.w3;
                        tL = o.L;
                        to.Fill();
                    }
                double m[2], er[2];
                for(int sg = 0; sg < 2; sg++)
                {
                    m[sg] = sl[sg] / nTracks;
                    er[sg] = std::sqrt(std::max(sl2[sg] / nTracks - m[sg] * m[sg], 0.) / nTracks);
                }
                if(e == epsV.front())
                    Q00 = 0.5 * (sq[0] + sq[1]) / nTracks;
                double dl = m[0] - m[1], edl = std::hypot(er[0], er[1]);
                double mL[2], eL[2];
                for(int sg = 0; sg < 2; sg++)
                {
                    mL[sg] = sL[sg] / nTracks;
                    eL[sg] = std::sqrt(std::max(sL2[sg] / nTracks - mL[sg] * mL[sg], 0.) / nTracks);
                }
                gL[sp][md]->SetPoint(gL[sp][md]->GetN(), e, mL[0] - mL[1]);
                gL[sp][md]->SetPointError(gL[sp][md]->GetN() - 1, 0, std::hypot(eL[0], eL[1]));
                int n = g[sp][md]->GetN();
                g[sp][md]->SetPoint(n, e, dl);
                g[sp][md]->SetPointError(n, 0, edl);
                both(Form("%5.1f %9.4f %8.4f %9.4f %8.4f %8.3f %8.3f %8.3f %8.3f %8.3f\n", e, dl, edl, mL[0] - mL[1],
                          std::hypot(eL[0], eL[1]), sq[1] / nTracks / Q00,
                          sw[0] / nTracks, sw[1] / nTracks, sf[0] / nTracks, sf[1] / nTracks));
            }
        }
    }
    to.Write();
    // ---- toy asymmetry vs eps (the comparison with the data is made in Step11c)
    TCanvas c("c", "", 1700, 650);
    c.Divide(2, 1);
    for(int sp = 0; sp < 2; sp++)
    {
        c.cd(sp + 1);
        gPad->SetGridy();
        gPad->DrawFrame(0, -0.12, 75, 0.12,
                        Form("toy, %s (R = 70 mm);|#varepsilon| (deg);ln Q(#rightarrow cathode) - ln Q(#rightarrow pad plane)",
                             sp ? "deuteron" : "proton"));
        auto* lg = new TLegend(0.13, 0.66, 0.6, 0.89);
        lg->SetBorderSize(0);
        lg->SetFillStyle(0);
        const int col[4] {kBlack, kGreen + 2, kAzure + 1, kOrange + 7};
        for(int md = 0; md < 4; md++)
        {
            g[sp][md]->SetLineColor(col[md]);
            g[sp][md]->SetMarkerColor(col[md]);
            g[sp][md]->SetMarkerStyle(20 + md);
            g[sp][md]->SetLineWidth(2);
            g[sp][md]->Draw("lp same");
            lg->AddEntry(g[sp][md], mName[md], "lp");
            g[sp][md]->Write(Form("gDlnQ_%s_M%d", sp ? "d" : "p", md));
            gL[sp][md]->Write(Form("gDlnL_%s_M%d", sp ? "d" : "p", md));
        }
        lg->Draw();
    }
    c.SaveAs("./Outputs/step11b_toy.png");
    both("Done: ./Outputs/step11b_toy.{txt,png,root}\n");
}
