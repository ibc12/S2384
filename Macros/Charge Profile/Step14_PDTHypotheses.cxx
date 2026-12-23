// =============================================================================
// Step14_PDTHypotheses.cxx
// -----------------------------------------------------------------------------
// Fit every L1 charge profile with the three hypotheses p, d, t (SRIM (x) Gauss,
// Step2 model), take the particle and the range from the best fit, and check
// whether the charge profile can tell p / d / t apart:
//   - 7Li(d,p): deuteron contamination in the proton cut (data, control samples)
//   - 11Li(d,d): p and t contamination in the deuterons (no data here -> toy)
//
// Classifiers (h = p, d, t; profile k = AR, PC, ARF):
//   SHAPE : min chi2n_h (free amplitude A_h) -> only the SHAPE is used
//   AMPL  : min |ln(A_h / G)|, G = expected amplitude (charge per MeV) = detector gain,
//           calibrated on deuterons (gain per run x f(signed eps)); the fit amplitude is
//           a "charge per MeV" so only the right hypothesis gives A_h = G
//   COMB  : min [ zA_h^2 + chi2n_h / c ], zA = ln(A_h/G)/sigma_lnA, c = median chi2n of
//           the correct hypothesis (calibration sample) -> shape + amplitude
//
// part 0: data (all L1 of the filtered skim)  -> Outputs/step14_data.root
// part 1: toy  (p, d, t, known range; Step11b signal chain with sigma_T^2 = 0.006 d)
//                                             -> Outputs/step14_toy.root
// part 2: calibration, classification, tables and figures
//                                             -> Outputs/step14_summary.txt, step14_*.png
// Usage: root -l -b -q 'Step14_PDTHypotheses.cxx+O(0)'  (then 1, then 2)
// =============================================================================
#include "ActMergerData.h"

#include "TCanvas.h"
#include "TBox.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TNamed.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TTree.h"

#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>

#include "ChargeProfileUtils.h"

namespace S14
{
const int nH = 3, nK = 3;
const char* hN[nH] {"p", "d", "t"};
const char* kN[nK] {"AR", "PC", "ARF"};

struct Fits
{
    bool ok[nK][nH];
    double bw[nK]; // bin width of the profile (mm): A / bw = charge per MeV (AR bins are adaptive)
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
// fit the three profiles of a track (coarse z) and of its fine-z version with p, d, t
void FitAll(const CP::Track& tr, const CP::Track& trF, double Rinit, std::vector<CP::BraggModel*>& mods, Fits& f)
{
    auto hAR = CP::ActRootProfile(tr);
    auto hPC = CP::PadColumnProfile(tr, 1.0, nullptr);
    auto hARF = CP::ActRootProfile(trF, "hARF");
    TH1D* hs[nK] {&hAR, &hPC, &hARF};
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

// ------------------------------------------------------------------ toy (Step11b chain)
TRandom3 rng(1414);
const double kSat {3700}, kZv {118}, gB {0.006};
// noise (tuned so that the toy reproduces the data: median chi2n of the right hypothesis and sigma_lnA, |eps|<30)
double gPadNoise {0.08}; // pad-to-pad multiplicative fluctuation of the amplitude (gain, avalanche, electronics)
double gTrkNoise {0.04}; // track-to-track gain fluctuation not removed by the per-run calibration
double SigDiff(double d) { return std::sqrt(gB * std::max(d, 1.)); }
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
// simulate one track; returns the voxel track with coarse z (RebinZ bin) and fine z (time bucket)
// maxW: largest integrated pad charge (gain setting)
double SimTrack(ActPhysics::SRIM& srim, const std::string& key, double R, double epsDeg, int sgn, double gain,
                const std::vector<Resp>& resps, const std::vector<double>& respD, CP::Track& tr, CP::Track& trF)
{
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
    double E = srim.EvalEnergy(key, R);
    const double step = 0.2;
    for(double s = 0; s < R + 1; s += step)
    {
        double Ep = srim.Slow(key, E, step);
        if(Ep < 0 || !std::isfinite(Ep))
            Ep = 0;
        double dE = E - Ep;
        E = Ep;
        if(dE <= 0)
            break;
        CP::XYZPoint p = rp + (s + 0.5 * step) * u;
        // L1 exclusion zone around the beam: no charge in the first ~10 mm (as the data cluster)
        double d = p.Z();
        double sig = SigDiff(d);
        int ir = 0;
        for(size_t k = 1; k < respD.size(); k++)
            if(std::abs(respD[k] - d) < std::abs(respD[ir] - d))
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
            }
        }
        if(Ep <= 0)
            break;
    }
    double tbPhase = rng.Uniform(0, CP::kTB);
    double gTrk = std::max(0.5, rng.Gaus(1, gTrkNoise));
    tr = CP::Track();
    tr.rp = rp;
    tr.u = u;
    tr.rpOnLine = rp;
    tr.eps = epsDeg;
    trF = tr;
    double maxW = 0;
    for(auto& [k, dep] : pads)
    {
        double W = 0, tmin = 1e9, tmax = -1e9;
        for(auto& x : dep)
        {
            W += x.w;
            tmin = std::min(tmin, x.t);
            tmax = std::max(tmax, x.t);
        }
        maxW = std::max(maxW, W);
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
        best *= gTrk * std::max(0.3, rng.Gaus(1, gPadNoise));
        if(best < 60)
            continue;
        double zc = tBest * CP::kVDrift;
        double zq = (std::floor(zc / CP::kDriftFactor) + 0.5) * CP::kDriftFactor;
        double zf = (std::floor(zc / (CP::kTB * CP::kVDrift)) + 0.5) * CP::kTB * CP::kVDrift;
        CP::XYZPoint pv((k.first + 0.5) * CP::kPad, (k.second + 0.5) * CP::kPad, zq);
        // L1 cluster excludes the beam region (|y - yRP| small near the vertex): drop pads within 8 mm of the RP
        if((pv - rp).Dot(u) < 8)
            continue;
        tr.pos.push_back(pv);
        trF.pos.push_back(CP::XYZPoint(pv.X(), pv.Y(), zf));
        double qv = std::min(best, kSat);
        tr.q.push_back(qv);
        trF.q.push_back(qv);
        tr.sat.push_back(best >= kSat);
        trF.sat.push_back(best >= kSat);
    }
    // the z of the vertex in the voxel frame: same time reference as the voxels
    for(auto* t : {&tr, &trF})
    {
        t->sLast = 0;
        for(auto& p : t->pos)
            t->sLast = std::max(t->sLast, (p - t->rpOnLine).Dot(t->u));
    }
    return maxW;
}
} // namespace S14

void Step14_PDTHypotheses(int part = 0, int nToy = 50, double padNoise = 0.08, double trkNoise = 0.04)
{
    S14::gPadNoise = padNoise;
    S14::gTrkNoise = trkNoise;
    using namespace S14;
    gStyle->SetOptStat(0);
    ActPhysics::SRIM srim;
    srim.ReadTable("p", CP::kSRIMDir + "1H_900mb_CF4_95-5.txt");
    srim.ReadTable("d", CP::kSRIMDir + "2H_900mb_CF4_95-5.txt");
    srim.ReadTable("t", CP::kSRIMDir + "3H_900mb_CF4_95-5.txt");
    std::vector<CP::BraggModel*> mods;
    for(int h = 0; h < nH; h++)
        mods.push_back(new CP::BraggModel(&srim, hN[h]));

    // ======================================================== part 0: data fits
    if(part == 0)
    {
        std::map<std::pair<int, int>, std::tuple<bool, float, float>> veto;
        {
            TFile fv("./Outputs/step7b.root");
            auto* tv = fv.Get<TTree>("Veto");
            int run, entry;
            bool elTag;
            float r2, ExDp;
            tv->SetBranchAddress("run", &run);
            tv->SetBranchAddress("entry", &entry);
            tv->SetBranchAddress("elTag", &elTag);
            tv->SetBranchAddress("r2", &r2);
            tv->SetBranchAddress("ExDp", &ExDp);
            for(Long64_t i = 0; i < tv->GetEntries(); i++)
            {
                tv->GetEntry(i);
                veto[{run, entry}] = {elTag, r2, ExDp};
            }
        }
        TFile fin(CP::kSkimFile);
        auto* t = (TTree*)fin.Get("L1");
        ActRoot::MergerData* m = nullptr;
        std::vector<float>*vx = 0, *vy = 0, *vz = 0, *vzf = 0, *vq = 0, *lp = 0, *ld = 0;
        std::vector<bool>* vs = 0;
        bool inP, inD;
        t->SetBranchAddress("MergerData", &m);
        t->SetBranchAddress("vx", &vx);
        t->SetBranchAddress("vy", &vy);
        t->SetBranchAddress("vz", &vz);
        t->SetBranchAddress("vzf", &vzf);
        t->SetBranchAddress("vq", &vq);
        t->SetBranchAddress("vsat", &vs);
        t->SetBranchAddress("linePoint", &lp);
        t->SetBranchAddress("lineDir", &ld);
        t->SetBranchAddress("inP", &inP);
        t->SetBranchAddress("inD", &inD);
        TFile fo("./Outputs/step14_data.root", "recreate");
        TTree out("D", "p/d/t fits of all L1");
        int run, entry;
        bool bP, bD, pT, dT;
        double eps, seps, TL, rawTL, Qtot, theta, rpx, ExDp;
        Fits f;
        out.Branch("run", &run);
        out.Branch("entry", &entry);
        out.Branch("inP", &bP);
        out.Branch("inD", &bD);
        out.Branch("pT", &pT);
        out.Branch("dT", &dT);
        out.Branch("eps", &eps);
        out.Branch("seps", &seps);
        out.Branch("TL", &TL);
        out.Branch("rawTL", &rawTL);
        out.Branch("Qtot", &Qtot);
        out.Branch("theta", &theta);
        out.Branch("rpx", &rpx);
        out.Branch("ExDp", &ExDp);
        Branches(out, f);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            if(vx->size() < 5)
                continue;
            auto tr = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld);
            auto trF = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld, vzf);
            run = m->fRun;
            entry = m->fEntry;
            bP = inP;
            bD = inD;
            eps = tr.eps;
            seps = tr.u.Z() > 0 ? eps : -eps;
            TL = m->fLight.fTL;
            rawTL = m->fLight.fRawTL;
            Qtot = m->fLight.fQtotal;
            theta = m->fThetaLight;
            rpx = m->fRP.X();
            pT = dT = false;
            ExDp = -999;
            auto it = veto.find({run, entry});
            if(it != veto.end())
            {
                auto [el, r2, ex] = it->second;
                dT = el;
                pT = ex > -1.5 && ex < 4.5 && r2 > 30;
                ExDp = ex;
            }
            FitAll(tr, trF, TL, mods, f);
            out.Fill();
            if(i % 5000 == 0)
                std::cout << "  " << i << '\n';
        }
        fo.cd();
        out.Write();
        return;
    }

    // ======================================================== part 1: toy
    if(part == 1)
    {
        CP::GETResponse get;
        std::vector<double> respD {10, 40, 70, 100, 130, 160, 190, 220, 250};
        std::vector<Resp> resps;
        for(double d : respD)
            resps.emplace_back(get, SigDiff(d) / CP::kVDrift);
        // gain: parallel proton R = 100 mm, largest pad (integrated) ~ 3000 (as Step5 / Step11b)
        double s = 0;
        CP::Track a, b;
        for(int i = 0; i < 30; i++)
            s += SimTrack(srim, "p", 100, 0, 1, 1.0, resps, respD, a, b);
        double gain = 3000. / (s / 30);
        std::cout << "toy gain " << gain << '\n';
        TFile fo("./Outputs/step14_toy.root", "recreate");
        TTree out("T", "toy p/d/t fits");
        int sp, sgn, cal;
        double eps, Rtrue, Qtot;
        Fits f;
        out.Branch("sp", &sp);
        out.Branch("sgn", &sgn);
        out.Branch("cal", &cal);
        out.Branch("eps", &eps);
        out.Branch("Rtrue", &Rtrue);
        out.Branch("Qtot", &Qtot);
        Branches(out, f);
        const std::vector<double> epsV {5, 15, 25, 35, 45, 55, 65};
        for(double e : epsV)
        {
            for(sp = 0; sp < nH; sp++)
                for(int sg : {1, -1})
                    for(int i = 0; i < 2 * nToy; i++)
                    {
                        sgn = sg;
                        cal = i % 2; // 1: calibration half, 0: evaluation half
                        eps = e;
                        // range: 40-120 mm, kept inside the chamber (vertex 118 mm above the pad plane)
                        double rMax = 120;
                        if(sg < 0)
                            rMax = std::min(rMax, 105 / std::max(0.05, std::sin(e * TMath::DegToRad())));
                        Rtrue = rng.Uniform(40, rMax);
                        CP::Track tr, trF;
                        SimTrack(srim, hN[sp], Rtrue, e, sg, gain, resps, respD, tr, trF);
                        if(tr.pos.size() < 5)
                            continue;
                        Qtot = 0;
                        for(double q : tr.q)
                            Qtot += q;
                        // initial range guess = visible length + 8 mm (as TL ~ RP -> last voxel)
                        FitAll(tr, trF, tr.sLast, mods, f);
                        out.Fill();
                    }
            std::cout << "  eps " << e << " done\n";
        }
        fo.cd();
        out.Write();
        TNamed("noise", Form("pad %.2f, track %.2f", gPadNoise, gTrkNoise)).Write();
        return;
    }

    // ======================================================== part 2: analysis
    std::ofstream txt("./Outputs/step14_summary.txt");
    auto both = [&](const std::string& s)
    {
        std::cout << s;
        txt << s;
    };
    auto median = [](std::vector<double> v)
    {
        if(v.empty())
            return 0.;
        std::sort(v.begin(), v.end());
        return v[v.size() / 2];
    };
    auto rrms = [](std::vector<double> v) // half of the 16-84 % range
    {
        if(v.size() < 5)
            return 1.;
        std::sort(v.begin(), v.end());
        return 0.5 * (v[(size_t)(0.84 * v.size())] - v[(size_t)(0.16 * v.size())]);
    };
    // ---------------------------------------------------- generic event
    struct Ev
    {
        int run {}, entry {}, truth {-1}; // truth: 0 p, 1 d, 2 t, -1 unknown
        bool cal {}, inP {}, inD {};
        double eps {}, seps {}, Rtrue {}, TL {}, rawTL {}, Qtot {}, ExDp {}, theta {}, rpx {};
        Fits f;
    };
    // signed eps bins for the gain shape f(eps)
    const std::vector<double> sb {-75, -70, -65, -60, -55, -50, -45, -30, -15, 0, 15, 30, 45, 50, 55, 60, 65, 70, 75};
    auto sbin = [&](double se)
    {
        for(size_t i = 0; i + 1 < sb.size(); i++)
            if(se >= sb[i] && se < sb[i + 1])
                return (int)i;
        return se < sb.front() ? 0 : (int)sb.size() - 2;
    };
    const int nSB = sb.size() - 1;
    // calibration: per profile k: G(run) (data) or G (toy), f(eps bin), sigma_lnA(eps bin), c(eps bin)
    struct Cal
    {
        std::map<int, double> G;
        double fE[nK][24] {}, sA[nK][24] {}, c[nK][24] {};
        double G0[nK] {};
        std::map<int, double> Gk[nK];
        // species correction of the expected amplitude: A_h(true h) = G f rH[h]. rH[ref] = 1; rH[h] from the
        // calibration events of species h when there are >= 20 (data: tritons of the 6Li g.s.; toy: all species).
        // Check of the SRIM amplitude ratios on data (6Li g.s. tritons): rH_t = 0.984, i.e. -0.3 sigma: not applied.
        double rH[nK][nH] {{1, 1, 1}, {1, 1, 1}, {1, 1, 1}};
    };
    auto calibrate = [&](std::vector<Ev>& ev, int refH, bool perRun)
    {
        Cal c;
        for(int k = 0; k < nK; k++)
        {
            // gain per run (or global) from |eps| < 30 reference-hypothesis fits
            std::map<int, std::vector<double>> byRun;
            std::vector<double> all;
            for(auto& e : ev)
                if(e.cal && e.truth == refH && e.eps < 30 && e.f.ok[k][refH] && e.f.A[k][refH] > 0)
                {
                    byRun[perRun ? e.run : 0].push_back(e.f.A[k][refH]);
                    all.push_back(e.f.A[k][refH]);
                }
            c.G0[k] = median(all);
            for(auto& [r, v] : byRun)
                c.Gk[k][r] = v.size() >= 20 ? median(v) : c.G0[k];
            auto G = [&](const Ev& e)
            {
                auto it = c.Gk[k].find(perRun ? e.run : 0);
                return it != c.Gk[k].end() ? it->second : c.G0[k];
            };
            for(int b = 0; b < nSB; b++)
            {
                std::vector<double> r, ch;
                for(auto& e : ev)
                    if(e.cal && e.truth == refH && sbin(e.seps) == b && e.f.ok[k][refH] && e.f.A[k][refH] > 0)
                    {
                        r.push_back(std::log(e.f.A[k][refH] / G(e)));
                        ch.push_back(e.f.chi2[k][refH]);
                    }
                c.fE[k][b] = std::exp(median(r));
                c.sA[k][b] = std::max(0.03, rrms(r));
                c.c[k][b] = std::max(1e-3, median(ch));
            }
            for(int h = 0; h < nH; h++)
            {
                if(h == refH)
                    continue;
                std::vector<double> r;
                for(auto& e : ev)
                    if(e.cal && e.truth == h && e.f.ok[k][h] && e.f.A[k][h] > 0)
                        r.push_back(std::log(e.f.A[k][h] / (G(e) * c.fE[k][sbin(e.seps)])));
                if(r.size() >= 20)
                    c.rH[k][h] = std::exp(median(r));
            }
        }
        return c;
    };
    // classifier: method 0 SHAPE, 1 AMPL, 2 COMB ; returns hypothesis index, -1 if no valid fit
    auto classify = [&](const Ev& e, const Cal& c, int k, int meth, bool perRun, double* zOut = nullptr)
    {
        int b = sbin(e.seps);
        auto it = c.Gk[k].find(perRun ? e.run : 0);
        double G = (it != c.Gk[k].end() ? it->second : c.G0[k]) * c.fE[k][b];
        int best = -1;
        double bs = 1e30;
        for(int h = 0; h < nH; h++)
        {
            if(e.f.chi2[k][h] < 0 || e.f.A[k][h] <= 0)
                continue;
            double z = std::log(e.f.A[k][h] / G) / c.sA[k][b]; // rH is measured as a check, not applied (|ln rH| < 0.4 sigma)
            if(zOut)
                zOut[h] = z;
            double sc = meth == 0 ? e.f.chi2[k][h] : (meth == 1 ? z * z : z * z + e.f.chi2[k][h] / c.c[k][b]);
            if(sc < bs)
            {
                bs = sc;
                best = h;
            }
        }
        return best;
    };
    const char* mN[3] {"SHAPE (min chi2)", "AMPL (gain)", "COMB (shape+gain)"};

    // ---------------------------------------------------- TOY
    std::vector<Ev> toy;
    {
        TFile f("./Outputs/step14_toy.root");
        auto* t = f.Get<TTree>("T");
        int sp, sgn, cal;
        double eps, Rtrue, Qtot;
        Ev e;
        t->SetBranchAddress("sp", &sp);
        t->SetBranchAddress("sgn", &sgn);
        t->SetBranchAddress("cal", &cal);
        t->SetBranchAddress("eps", &eps);
        t->SetBranchAddress("Rtrue", &Rtrue);
        t->SetBranchAddress("Qtot", &Qtot);
        SetAddr(*t, e.f);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            e.truth = sp;
            e.cal = cal;
            e.eps = eps;
            e.seps = sgn * eps;
            e.Rtrue = Rtrue;
            e.Qtot = Qtot;
            toy.push_back(e);
        }
    }
    auto ctoy = calibrate(toy, 1, false);
    both("==================== TOY (signal chain of Step11b, sigma_T^2 = 0.006 d, R 40-120 mm) ====================\n");
    {
        TFile fn("./Outputs/step14_toy.root");
        auto* nm = fn.Get<TNamed>("noise");
        both(Form("noise: %s\n", nm ? nm->GetTitle() : "?"));
    }
    both(Form("tracks: %zu (half used for the gain calibration with deuterons, half evaluated)\n", toy.size()));
    for(int k = 0; k < nK; k++)
    {
        both(Form("\nprofile %s: gain G (d, |eps|<30) = %.1f ; f(eps) by signed bin:", kN[k], ctoy.G0[k]));
        for(int b = 0; b < nSB; b++)
            both(Form(" %.2f", ctoy.fE[k][b]));
        both(Form("\n  rH (species amplitude correction) p %.3f t %.3f", ctoy.rH[k][0], ctoy.rH[k][2]));
        both("\n  sigma_lnA:");
        for(int b = 0; b < nSB; b++)
            both(Form(" %.3f", ctoy.sA[k][b]));
        both("\n  median chi2n (d, right hyp):");
        for(int b = 0; b < nSB; b++)
            both(Form(" %.4f", ctoy.c[k][b]));
        both("\n");
    }
    // free-amplitude ratios between hypotheses (pure shape scaling)
    {
        std::vector<double> rpd, rtd;
        for(auto& e : toy)
            if(e.truth == 1 && e.eps < 30 && e.f.ok[1][0] && e.f.ok[1][1] && e.f.ok[1][2])
            {
                rpd.push_back(e.f.A[1][0] / e.f.A[1][1]);
                rtd.push_back(e.f.A[1][2] / e.f.A[1][1]);
            }
        both(Form("\nAmplitude needed by the wrong hypothesis for a deuteron (PC, |eps|<30): A_p/A_d = %.3f, A_t/A_d = %.3f\n",
                  median(rpd), median(rtd)));
    }
    // confusion per eps, profile, method (evaluation half)
    const std::vector<double> eV {5, 15, 25, 35, 45, 55, 65};
    double conf[nK][3][7][nH][nH] {}; // [k][meth][eps][truth][class]
    int nT[7][nH] {};
    for(auto& e : toy)
    {
        if(e.cal)
            continue;
        int ie = std::find(eV.begin(), eV.end(), e.eps) - eV.begin();
        nT[ie][e.truth]++;
        for(int k = 0; k < nK; k++)
            for(int mt = 0; mt < 3; mt++)
            {
                int c = classify(e, ctoy, k, mt, false);
                if(c >= 0)
                    conf[k][mt][ie][e.truth][c]++;
            }
    }
    both("\nCorrectly identified fraction (toy, evaluation half), both senses; columns p / d / t  (and p->d, d->p, d->t, t->d)\n");
    for(int k = 0; k < nK; k++)
        for(int mt = 0; mt < 3; mt++)
        {
            both(Form("-- profile %s, %s\n   eps |   p ok   d ok   t ok |  p->d  d->p  d->t  t->d\n", kN[k], mN[mt]));
            for(int ie = 0; ie < 7; ie++)
            {
                auto fr = [&](int a, int c) { return nT[ie][a] ? 100. * conf[k][mt][ie][a][c] / nT[ie][a] : 0.; };
                both(Form("   %3.0f | %6.1f %6.1f %6.1f | %5.1f %5.1f %5.1f %5.1f\n", eV[ie], fr(0, 0), fr(1, 1), fr(2, 2),
                          fr(0, 1), fr(1, 0), fr(1, 2), fr(2, 1)));
            }
        }
    // range from the best fit vs true range (toy)
    both("\nRange: R_half of the chosen hypothesis minus true range (toy, PC and AR profile, COMB), median [rms68] mm\n");
    both("   eps | p: right hyp   wrong hyp(d) | d: right hyp   wrong p   wrong t | t: right hyp  wrong d\n");
    for(int k : {1, 0})
    {
        both(Form(" profile %s\n", kN[k]));
        for(int ie = 0; ie < 7; ie++)
        {
            std::vector<double> v[nH][nH];
            for(auto& e : toy)
                if(!e.cal && e.eps == eV[ie])
                    for(int h = 0; h < nH; h++)
                        if(e.f.chi2[k][h] >= 0)
                            v[e.truth][h].push_back(e.f.rh[k][h] - e.Rtrue);
            auto s = [&](int a, int h) { return Form("%+5.1f [%4.1f]", median(v[a][h]), rrms(v[a][h])); };
            both(Form("   %3.0f | %s %s | %s %s %s | %s %s\n", eV[ie], s(0, 0), s(0, 1), s(1, 1), s(1, 0), s(1, 2), s(2, 2),
                      s(2, 1)));
        }
    }

    // ---------------------------------------------------- DATA
    std::vector<Ev> dat;
    {
        TFile f("./Outputs/step14_data.root");
        auto* t = f.Get<TTree>("D");
        int run, entry;
        bool inP, inD, pT, dT;
        double eps, seps, TL, rawTL, Qtot, ExDp, theta, rpx;
        Ev e;
        t->SetBranchAddress("run", &run);
        t->SetBranchAddress("entry", &entry);
        t->SetBranchAddress("inP", &inP);
        t->SetBranchAddress("inD", &inD);
        t->SetBranchAddress("pT", &pT);
        t->SetBranchAddress("dT", &dT);
        t->SetBranchAddress("eps", &eps);
        t->SetBranchAddress("seps", &seps);
        t->SetBranchAddress("TL", &TL);
        t->SetBranchAddress("rawTL", &rawTL);
        t->SetBranchAddress("Qtot", &Qtot);
        t->SetBranchAddress("ExDp", &ExDp);
        t->SetBranchAddress("theta", &theta);
        t->SetBranchAddress("rpx", &rpx);
        SetAddr(*t, e.f);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            e.run = run;
            e.entry = entry;
            e.inP = inP;
            e.inD = inD;
            e.truth = dT ? 1 : (pT ? 0 : -1);
            e.cal = dT && (entry % 2 == 0); // calibration: even-entry elastic d
            e.eps = eps;
            e.seps = seps;
            e.TL = TL;
            e.rawTL = rawTL;
            e.Qtot = Qtot;
            e.ExDp = ExDp;
            e.theta = theta;
            e.rpx = rpx;
            dat.push_back(e);
        }
    }
    auto cdat = calibrate(dat, 1, true);
    // T-truth (kinematic): 7Li(d,t)6Li g.s. -> Ex(6Li) with the t hypothesis (R_half of the t fit, PC) in [-0.7, 0.5] MeV,
    // RawTL >= 16.9, amplitude compatible with Z = 1 and not with a proton (|zA_t| < 5 with the d-calibrated gain;
    // protons sit at zA_t ~ -7, the Z = 2 branch at 9-18). No elastic d ever falls in that window (0 of 25855).
    // Even entries calibrate the t amplitude (rH_t), odd entries are evaluated.
    int nTT[2] {}, nTTsb = 0;
    {
        CP::ExCalculator ext6("7Li", "d", "t", "3H");
        for(auto& e : dat)
        {
            if(e.truth >= 0 || e.rawTL < 16.9 || e.f.chi2[1][2] < 0)
                continue;
            double z[3] {};
            classify(e, cdat, 1, 2, true, z);
            if(std::abs(z[2]) >= 5)
                continue;
            double x = ext6.Ex(e.f.rh[1][2], e.theta, e.rpx);
            if(x > -0.7 && x < 0.5)
            {
                e.truth = 2;
                e.cal = e.entry % 2 == 0;
                nTT[e.cal]++;
            }
            else if((x > -1.9 && x < -1.3) || (x > 0.9 && x < 1.5))
                nTTsb++;
        }
    }
    auto cdat0 = cdat;
    cdat = calibrate(dat, 1, true);
    both("\n==================== DATA 7Li (all L1, filtered) ====================\n");
    both(Form("T-truth (6Li g.s. tritons, kinematic): %d (calibration, even) + %d (evaluation, odd); side bands of the same width: %d "
              "(background)\n",
              nTT[1], nTT[0], nTTsb));
    for(int k = 0; k < nK; k++)
        both(Form("  profile %s: amplitude correction of the t hypothesis rH_t = %.3f (median zA_t of the T-truth before: %.2f)\n", kN[k],
                  cdat.rH[k][2], std::log(cdat.rH[k][2]) / 0.05));
    both(Form("events %zu ; gain calibrated per run on even-entry D-truth (|eps|<30), f(signed eps) and sigma_lnA from them;\n"
              "evaluation: P-truth (all) and odd-entry D-truth\n",
              dat.size()));
    for(int k = 0; k < nK; k++)
    {
        both(Form("profile %s: median G %.1f ; f(eps):", kN[k], cdat.G0[k]));
        for(int b = 0; b < nSB; b++)
            both(Form(" %.2f", cdat.fE[k][b]));
        both(" ; sigma_lnA:");
        for(int b = 0; b < nSB; b++)
            both(Form(" %.3f", cdat.sA[k][b]));
        both(" ; median chi2n:");
        for(int b = 0; b < nSB; b++)
            both(Form(" %.4f", cdat.c[k][b]));
        both("\n");
    }
    {
        std::vector<double> rpd, rtd, rpd2;
        for(auto& e : dat)
            if(e.truth == 1 && e.eps < 30 && e.f.ok[1][0] && e.f.ok[1][1] && e.f.ok[1][2])
            {
                rpd.push_back(e.f.A[1][0] / e.f.A[1][1]);
                rtd.push_back(e.f.A[1][2] / e.f.A[1][1]);
            }
        for(auto& e : dat)
            if(e.truth == 0 && e.eps < 30 && e.f.ok[1][0] && e.f.ok[1][1])
                rpd2.push_back(e.f.A[1][1] / e.f.A[1][0]);
        both(Form("D-truth |eps|<30, PC: A_p/A_d = %.3f, A_t/A_d = %.3f ; P-truth: A_d/A_p = %.3f\n", median(rpd), median(rtd),
                  median(rpd2)));
    }
    const std::vector<double> eB {0, 10, 20, 30, 40, 50, 60, 65, 75};
    const int nEB = eB.size() - 1;
    auto ebin = [&](double e)
    {
        for(int i = 0; i < nEB; i++)
            if(e >= eB[i] && e < eB[i + 1])
                return i;
        return -1;
    };
    both("\nIdentification of the control samples (fraction classified p / d / t), by |eps|\n");
    for(int k = 0; k < nK; k++)
        for(int mt = 0; mt < 3; mt++)
        {
            both(Form("-- profile %s, %s\n   |eps|    | P-truth N   ->p    ->d    ->t | D-truth(odd) N   ->p    ->d    ->t | "
                      "T-truth(odd) N   ->p    ->d    ->t\n",
                      kN[k], mN[mt]));
            for(int ib = 0; ib <= nEB; ib++)
            {
                double n[3] {}, c[3][nH] {};
                for(auto& e : dat)
                {
                    if(e.truth < 0 || e.cal)
                        continue;
                    if(ib < nEB && ebin(e.eps) != ib)
                        continue;
                    int cl = classify(e, cdat, k, mt, true);
                    n[e.truth]++;
                    if(cl >= 0)
                        c[e.truth][cl]++;
                }
                auto fr = [&](int a, int h) { return n[a] ? 100. * c[a][h] / n[a] : 0.; };
                both(Form("   %s | %6.0f %6.1f %6.1f %6.1f | %6.0f %6.1f %6.1f %6.1f | %6.0f %6.1f %6.1f %6.1f\n",
                          ib < nEB ? Form("%2.0f-%2.0f ", eB[ib], eB[ib + 1]) : " all   ", n[0], fr(0, 0), fr(0, 1), fr(0, 2),
                          n[1], fr(1, 0), fr(1, 1), fr(1, 2), n[2], fr(2, 0), fr(2, 1), fr(2, 2)));
            }
        }
    // two-class p/d discriminants with a threshold at 95 % (90 %) of the P-truth: D-truth accepted
    {
        auto scores = [&](const Ev& e, int k, double* sc) // per hypothesis: shape, ampl, comb
        {
            int b = sbin(e.seps);
            auto it = cdat.Gk[k].find(e.run);
            double G = (it != cdat.Gk[k].end() ? it->second : cdat.G0[k]) * cdat.fE[k][b];
            for(int h = 0; h < 2; h++)
            {
                double z = std::log(std::max(1e-9, e.f.A[k][h]) / G) / cdat.sA[k][b];
                sc[3 * h + 0] = e.f.chi2[k][h];
                sc[3 * h + 1] = z * z;
                sc[3 * h + 2] = z * z + e.f.chi2[k][h] / cdat.c[k][b];
            }
        };
        both("\nTwo-class p/d discriminant D = score(p) - score(d) (low = proton). Threshold at the 95 % (90 %) quantile of the\n"
             "P-truth in each |eps| bin; numbers = fraction of D-truth (odd) below it, i.e. elastic d accepted as p\n");
        both("   |eps|   NP    ND  | PC shape     PC ampl      PC comb     | AR shape     AR comb\n");
        for(int ib = 0; ib < nEB; ib++)
        {
            std::vector<double> vp[2][3], vd[2][3];
            for(auto& e : dat)
            {
                if(e.truth < 0 || e.truth > 1 || e.cal || ebin(e.eps) != ib)
                    continue;
                for(int kk = 0; kk < 2; kk++)
                {
                    int k = kk == 0 ? 1 : 0;
                    if(e.f.chi2[k][0] < 0 || e.f.chi2[k][1] < 0)
                        continue;
                    double sc[6];
                    scores(e, k, sc);
                    for(int m = 0; m < 3; m++)
                        (e.truth == 0 ? vp : vd)[kk][m].push_back(sc[m] - sc[3 + m]);
                }
            }
            auto acc = [&](int kk, int m, double q)
            {
                auto v = vp[kk][m];
                if(v.size() < 10)
                    return -1.;
                std::sort(v.begin(), v.end());
                double thr = v[(size_t)(q * (v.size() - 1))];
                double n = 0;
                for(double x : vd[kk][m])
                    n += x <= thr;
                return vd[kk][m].empty() ? -1. : 100. * n / vd[kk][m].size();
            };
            both(Form("   %2.0f-%2.0f %4zu %5zu | %5.1f(%4.1f) %5.1f(%4.1f) %5.1f(%4.1f) | %5.1f(%4.1f) %5.1f(%4.1f)\n", eB[ib], eB[ib + 1],
                      vp[0][0].size(), vd[0][0].size(), acc(0, 0, .95), acc(0, 0, .9), acc(0, 1, .95), acc(0, 1, .9), acc(0, 2, .95),
                      acc(0, 2, .9), acc(1, 0, .95), acc(1, 0, .9), acc(1, 2, .95), acc(1, 2, .9)));
        }
    }
    // inside the PostAnalysis proton cut: what the profile classifier does to the d contamination
    both("\nInside the p cut (dp spectrum): keep events classified as p. eff_p = P-truth kept, eff_d = D-truth(odd) kept,\n"
         "win = all events with Ex(d,p) in [4.8, 6.3] MeV kept (before -> after)\n");
    for(int k : {0, 1, 2})
        for(int mt = 0; mt < 3; mt++)
        {
            both(Form("-- profile %s, %s\n   |eps|  | eff_p  eff_d | win before -> after | D-truth in win (2 x odd) before -> after\n", kN[k], mN[mt]));
            for(int ib = 0; ib <= nEB + 1; ib++)
            {
                double np = 0, kp = 0, nd = 0, kd = 0, w0 = 0, w1 = 0, dw0 = 0, dw1 = 0;
                for(auto& e : dat)
                {
                    if(!e.inP)
                        continue;
                    if(ib < nEB && ebin(e.eps) != ib)
                        continue;
                    if(ib == nEB + 1 && e.eps < 60)
                        continue;
                    int cl = classify(e, cdat, k, mt, true);
                    bool keep = cl == 0;
                    if(e.truth == 1 && !e.cal && e.ExDp > 4.8 && e.ExDp < 6.3)
                    {
                        dw0 += 2;
                        dw1 += 2 * keep;
                    }
                    if(e.truth == 0)
                    {
                        np++;
                        kp += keep;
                    }
                    if(e.truth == 1 && !e.cal)
                    {
                        nd++;
                        kd += keep;
                    }
                    if(e.ExDp > 4.8 && e.ExDp < 6.3)
                    {
                        w0++;
                        w1 += keep;
                    }
                }
                both(Form("   %s | %5.1f %6.1f | %5.0f -> %5.0f | %5.0f -> %5.0f\n",
                          ib < nEB ? Form("%2.0f-%2.0f", eB[ib], eB[ib + 1]) : (ib == nEB ? " all " : "60-75"),
                          np ? 100 * kp / np : 0., nd ? 100 * kd / nd : 0., w0, w1, dw0, dw1));
            }
        }
    // tritons in the data? events classified t (COMB, PC) and where they sit in the PID
    {
        int nt = 0, ntP = 0, ntD = 0;
        for(auto& e : dat)
            if(classify(e, cdat, 1, 2, true) == 2)
            {
                nt++;
                ntP += e.inP;
                ntD += e.inD;
            }
        both(Form("\nAll L1 classified as t (PC, COMB): %d (%.1f %%), of which in p cut %d, in d cut %d\n", nt,
                  100. * nt / dat.size(), ntP, ntD));
    }
    // tritons of 7Li(d,t)6Li: Ex(6Li) with the t hypothesis (range = R_half of the t fit, PC profile) for every L1,
    // split by the profile classification -> a kinematic T-truth (6Li g.s. peak) to measure the d/t separation in data
    TH1D* hExT[nH];
    {
        CP::ExCalculator ext("7Li", "d", "t", "3H");
        for(int h = 0; h < nH; h++)
            hExT[h] = new TH1D(Form("hExT%d", h), "", 120, -4, 8);
        // window g.s. and side bands
        double nW[nH] {}, nSB[nH] {};
        for(auto& e : dat)
        {
            if(e.f.chi2[1][2] < 0)
                continue;
            double ex = ext.Ex(e.f.rh[1][2], e.theta, e.rpx);
            if(!std::isfinite(ex))
                continue;
            int cl = classify(e, cdat, 1, 2, true);
            if(cl < 0)
                continue;
            hExT[cl]->Fill(ex);
            if(ex > -0.7 && ex < 0.5)
                nW[cl]++;
            if((ex > -1.9 && ex < -1.3) || (ex > 0.9 && ex < 1.5))
                nSB[cl]++;
        }
        both("\n7Li(d,t)6Li in the data: Ex(6Li) computed with the t hypothesis for every L1 (PC profile)\n");
        both("  class | events in 6Li g.s. window [-0.7,0.5] | side bands [-1.9,-1.3]+[0.9,1.5] (same width)\n");
        double tot = 0;
        for(int h = 0; h < nH; h++)
        {
            both(Form("    %s   | %6.0f | %6.0f\n", hN[h], nW[h], nSB[h]));
            tot += nW[h] - nSB[h];
        }
        both(Form("  background-subtracted g.s. tritons: classified t %.0f / total %.0f  -> t efficiency %.1f %%\n",
                  nW[2] - nSB[2], tot, tot > 0 ? 100. * (nW[2] - nSB[2]) / tot : 0.));
        auto* c = new TCanvas("c14d", "", 800, 550);
        gPad->SetGrid();
        int col[3] {kRed + 1, kBlue + 1, kGreen + 2};
        hExT[2]->SetTitle("all L1, Ex(^{6}Li) with the triton hypothesis (pad-column fit);E_{x}(^{6}Li) [MeV];counts / 100 keV");
        double mx = 0;
        for(int h = 0; h < nH; h++)
        {
            hExT[h]->SetLineColor(col[h]);
            hExT[h]->SetLineWidth(2);
            mx = std::max(mx, hExT[h]->GetMaximum());
        }
        hExT[2]->SetMaximum(1.15 * mx);
        hExT[2]->Draw("hist");
        hExT[0]->Draw("hist same");
        hExT[1]->Draw("hist same");
        auto* lg = new TLegend(0.6, 0.7, 0.89, 0.89);
        for(int h = 0; h < nH; h++)
            lg->AddEntry(hExT[h], Form("classified %s", hN[h]), "l");
        lg->Draw();
        c->SaveAs("./Outputs/step14_triton_Ex.png");
    }
    // ---------------------------------------------------- Ex of each particle with its own reaction
    // p -> 7Li(d,p)8Li, d -> 7Li(d,d)7Li, t -> 7Li(d,t)6Li. Range = R_half of the fit of the chosen hypothesis
    // (pad-column profile, COMB). Among the "t", the Z = 2 branch (alpha / 3He: no hypothesis for them) is removed
    // with the amplitude pull of the t hypothesis: Z = 1 tritons have |zA_t| < 3, the Z = 2 branch zA_t ~ 9-18.
    const double kZ2cut = 5;
    // fiducial: RawTL >= 16.9 (lower edge of the PostAnalysis p cut and of the Sec. 10 fiducial region): shorter
    // tracks have too short a profile and the classification is not validated there (46 % of the short "p" are
    // tagged elastic d). The chosen hypothesis must also be compatible in amplitude: |zA| < 4 (p, d).
    const double kRawMin = 16.9, kZok = 4;
    auto clsProf = [&](const Ev& e) // profile only: 0 p, 1 d, 2 t, 3 Z=2 branch, -1 none / not fiducial
    {
        if(e.rawTL < kRawMin)
            return -1;
        double z[3] {};
        int c = classify(e, cdat, 1, 2, true, z);
        if(c == 2)
            return std::abs(z[2]) < kZ2cut ? 2 : 3;
        if(c >= 0 && std::abs(z[c]) >= kZok)
            return -1;
        return c;
    };
    // kinematic arbitration between d and t (the amplitude separation is only ln(0.89)/0.05 ~ 2.3 sigma: ~15 % of the
    // 6Li g.s. tritons are classified d). Each d/t event is reconstructed with both reactions; if only one of them
    // falls on a known state of its nucleus, that one is taken. Windows (~ +-2.5 sigma of the resolution):
    //   7Li (d,d): g.s.+0.48 [-0.8, 0.9], 4.63 [4.2, 5.1]    6Li (d,t): g.s. [-0.7, 0.5], 2.19 [1.85, 2.6], 3.56 [3.25, 3.9]
    // In the d,t plane Ex(7Li) ~ Ex(6Li) + 5.9 MeV, so these windows do not overlap (7Li 4.63 -> Ex(6Li) ~ -1.5).
    CP::ExCalculator kinD("7Li", "d", "d", "2H"), kinT("7Li", "d", "t", "3H");
    auto inW = [](double x, std::initializer_list<std::pair<double, double>> w)
    {
        for(auto& [a, b] : w)
            if(x > a && x < b)
                return true;
        return false;
    };
    auto onD = [&](const Ev& e) { return inW(kinD.Ex(e.f.rh[1][1], e.theta, e.rpx), {{-0.8, 0.9}, {4.2, 5.1}}); };
    auto onT = [&](const Ev& e) { return inW(kinT.Ex(e.f.rh[1][2], e.theta, e.rpx), {{-0.7, 0.5}, {1.85, 2.6}, {3.25, 3.9}}); };
    auto cls4 = [&](const Ev& e) // profile + kinematic arbitration d/t
    {
        int c = clsProf(e);
        if(c != 1 && c != 2)
            return c;
        bool d = onD(e), t = onT(e);
        if(t && !d)
            return 2;
        if(d && !t)
            return 1;
        return c;
    };
    {
        int m[3][3] {}; // [profile d/t][final d/t] , D-truth lost
        int dLost = 0, nDt = 0, tLost = 0, nTt = 0;
        for(auto& e : dat)
        {
            int c0 = clsProf(e);
            if(c0 != 1 && c0 != 2)
                continue;
            int c1 = cls4(e);
            m[c0][c1]++;
            if(e.truth == 1)
            {
                nDt++;
                dLost += c1 != 1;
            }
        }
        both(Form("\nkinematic arbitration d/t (RawTL >= %.1f): profile d -> d %d, -> t %d ; profile t (Z=1) -> t %d, -> d %d\n", kRawMin,
                  m[1][1], m[1][2], m[2][2], m[2][1]));
        both(Form("  D-truth (elastic d) with a profile class d/t: %d ; final class not d: %d (%.1f %%) [profile alone: see table, "
                  "~7 %% -> t]\n",
                  nDt, dLost, 100. * dLost / std::max(1, nDt)));
        (void)tLost;
        (void)nTt;
        // figure: the d/t plane, profile class d and t, with the state windows
        auto* c = new TCanvas("c14k", "", 1400, 650);
        c->Divide(2, 1);
        for(int pc = 1; pc <= 2; pc++)
        {
            auto* h = new TH2D(Form("hKin%d", pc),
                               Form("perfil: clase %s;E_{x}(^{7}Li) hipotesis d [MeV];E_{x}(^{6}Li) hipotesis t [MeV]",
                                    pc == 1 ? "d" : "t (Z = 1)"),
                               130, -3, 10, 170, -12, 5);
            for(auto& e : dat)
                if(clsProf(e) == pc)
                    h->Fill(kinD.Ex(e.f.rh[1][1], e.theta, e.rpx), kinT.Ex(e.f.rh[1][2], e.theta, e.rpx));
            c->cd(pc);
            gPad->SetLogz();
            gPad->SetGrid();
            h->Draw("colz");
            for(auto [a0, b0] : std::vector<std::pair<double, double>> {{-0.8, 0.9}, {4.2, 5.1}})
            {
                auto* b = new TBox(a0, -12, b0, 5);
                b->SetFillStyle(0);
                b->SetLineColor(kBlue + 1);
                b->SetLineWidth(2);
                b->Draw();
            }
            for(auto [a0, b0] : std::vector<std::pair<double, double>> {{-0.7, 0.5}, {1.85, 2.6}, {3.25, 3.9}})
            {
                auto* b = new TBox(-3, a0, 10, b0);
                b->SetFillStyle(0);
                b->SetLineColor(kGreen + 2);
                b->SetLineWidth(2);
                b->SetLineStyle(2);
                b->Draw();
            }
        }
        c->SaveAs("./Outputs/step14_dt_kinematics.png");
    }
    {
        TH1D hz("hzt", "", 60, -10, 50);
        int nZ2 = 0, nT = 0;
        for(auto& e : dat)
        {
            double z[3] {};
            if(classify(e, cdat, 1, 2, true, z) != 2)
                continue;
            hz.Fill(z[2]);
            (std::abs(z[2]) < kZ2cut ? nT : nZ2)++;
        }
        both(Form("\nclassified t (PC, COMB): zA_t = ln(A_t/G)/sigma_lnA ; |zA_t| < %.0f -> triton %d, Z=2 branch %d\n", kZ2cut,
                  nT, nZ2));
        for(int b = 1; b <= hz.GetNbinsX(); b++)
            if(hz.GetBinContent(b) > 0)
                both(Form("  %6.1f %6.0f\n", hz.GetBinLowEdge(b), hz.GetBinContent(b)));
    }
    {
        CP::ExCalculator exP("7Li", "d", "p", "1H"), exD("7Li", "d", "d", "2H"), exT("7Li", "d", "t", "3H");
        CP::ExCalculator* ex[3] {&exP, &exD, &exT};
        const char* reac[3] {"^{7}Li(d,p)^{8}Li", "^{7}Li(d,d)^{7}Li", "^{7}Li(d,t)^{6}Li"};
        const char* nuc[3] {"^{8}Li", "^{7}Li", "^{6}Li"};
        const double lo[3] {-3, -3, -3}, hi[3] {10, 10, 8};
        TH1D* h1[3];
        TH2D* h2[3];
        for(int h = 0; h < 3; h++)
        {
            h1[h] = new TH1D(Form("hExOwn%d", h), Form("classified %s: %s;E_{x}(%s) [MeV];counts / 50 keV", hN[h], reac[h], nuc[h]),
                             int((hi[h] - lo[h]) / 0.05), lo[h], hi[h]);
            h2[h] = new TH2D(Form("hExOwnEps%d", h), Form("classified %s;|#varepsilon| [deg];E_{x}(%s) [MeV]", hN[h], nuc[h]), 30, 0, 75,
                             int((hi[h] - lo[h]) / 0.1), lo[h], hi[h]);
        }
        // references for the (d,p): PostAnalysis p cut with Ex(TL) (= pipeline), classified p with Ex(TL)
        auto* hRefCut = (TH1D*)h1[0]->Clone("hRefCut");
        auto* hRefTL = (TH1D*)h1[0]->Clone("hRefTL"); // p cut AND classified p, Ex(R_half)
        auto* hDfromT = (TH1D*)h1[1]->Clone("hDfromT"); // final d, profile t
        auto* hTfromD = (TH1D*)h1[2]->Clone("hTfromD"); // final t, profile d
        auto* hDprof = (TH1D*)h1[1]->Clone("hDprof");   // profile d (no arbitration)
        hDfromT->Reset();
        hTfromD->Reset();
        hDprof->Reset();
        int nCl[4] {};
        for(auto& e : dat)
        {
            int c = cls4(e);
            if(e.inP)
                hRefCut->Fill(exP.Ex(e.TL, e.theta, e.rpx));
            if(c < 0)
                continue;
            nCl[c]++;
            if(c == 3)
                continue;
            double x = ex[c]->Ex(e.f.rh[1][c], e.theta, e.rpx);
            if(!std::isfinite(x))
                continue;
            h1[c]->Fill(x);
            h2[c]->Fill(e.eps, x);
            int c0 = clsProf(e);
            if(c == 2 && c0 == 1)
                hTfromD->Fill(x);
            if(c == 1 && c0 == 2)
                hDfromT->Fill(x);
            if(c == 0 && e.inP)
                hRefTL->Fill(x);
        }
        for(auto& e : dat)
            if(clsProf(e) == 1)
                hDprof->Fill(exD.Ex(e.f.rh[1][1], e.theta, e.rpx));
        both(Form("\nEx with the own reaction (PC, COMB + kinematic arbitration d/t, RawTL >= %.1f, |zA| < %.0f): classified p %d, d %d, t (Z=1) %d, Z=2 branch "
                  "removed %d\n",
                  kRawMin, kZok, nCl[0], nCl[1], nCl[2], nCl[3]));
        // Gaussian fits of the ground states (+ first excited state of 8Li, 6Li 3+)
        auto fitPk = [&](TH1D* h, double c0, double w, const char* name)
        {
            TF1 f("fpk", "gaus(0)+pol1(3)", c0 - w, c0 + w);
            int b = h->FindBin(c0);
            f.SetParameters(h->GetBinContent(b), c0, 0.15, 0, 0);
            f.SetParLimits(2, 0.03, 0.6);
            h->Fit(&f, "QRN0L");
            double n = f.GetParameter(0) * f.GetParameter(2) * std::sqrt(2 * TMath::Pi()) / h->GetBinWidth(1);
            both(Form("  %-34s mu = %+6.0f keV  sigma = %4.0f +- %3.0f keV  N = %5.0f\n", name, 1e3 * f.GetParameter(1),
                      1e3 * f.GetParameter(2), 1e3 * f.GetParError(2), n));
        };
        fitPk(hRefCut, 0, 0.45, "p cut (PostAnalysis), Ex(TL): g.s.");
        fitPk(hRefTL, 0, 0.45, "p cut AND classified p, Ex(R_half): g.s.");
        fitPk(h1[0], 0, 0.45, "classified p, Ex(R_half): g.s.");
        fitPk(h1[0], 0.98, 0.4, "classified p, Ex(R_half): 0.98");
        fitPk(h1[1], 0, 0.6, "classified d, Ex(7Li) g.s.(+0.48)");
        fitPk(h1[2], 0, 0.45, "classified t, Ex(6Li) g.s.");
        {
            int n58 = 0, n58t = 0;
            for(auto& e : dat)
                if(cls4(e) == 1)
                {
                    double x = exD.Ex(e.f.rh[1][1], e.theta, e.rpx), y = exT.Ex(e.f.rh[1][2], e.theta, e.rpx);
                    if(x > 5.3 && x < 6.3)
                    {
                        n58++;
                        n58t += y > -0.7 && y < 0.5;
                    }
                }
            both(Form("  classified d with Ex(7Li) in [5.3, 6.3] (= 6Li g.s. tritons seen as d): %d, of which in the 6Li g.s. window "
                      "with the t hypothesis: %d ; profile only (no arbitration): %.0f\n",
                      n58, n58t, hDprof->Integral(hDprof->FindBin(5.31), hDprof->FindBin(6.29))));
        }
        // (d,p) window 4.8-6.3 by eps: p cut (TL) vs classified p (R_half)
        both("  (d,p) window [4.8, 6.3] MeV by |eps|: events (D-truth) for  p cut PostAnalysis Ex(TL) | p cut AND classified p, "
             "Ex(R_half) | classified p (fiducial), Ex(R_half)\n");
        for(int ib = 0; ib <= nEB; ib++)
        {
            double a = 0, b = 0, c3 = 0, da = 0, db = 0, dc = 0;
            for(auto& e : dat)
            {
                if(ib < nEB && ebin(e.eps) != ib)
                    continue;
                double xT = exP.Ex(e.TL, e.theta, e.rpx), xR = exP.Ex(e.f.rh[1][0], e.theta, e.rpx);
                bool wT = xT > 4.8 && xT < 6.3, wR = xR > 4.8 && xR < 6.3;
                bool isP = cls4(e) == 0;
                if(e.inP && wT)
                {
                    a++;
                    da += e.truth == 1;
                }
                if(e.inP && isP && wR)
                {
                    b++;
                    db += e.truth == 1;
                }
                if(isP && wR)
                {
                    c3++;
                    dc += e.truth == 1;
                }
            }
            both(Form("    %s  %5.0f (%3.0f) | %5.0f (%3.0f) | %5.0f (%3.0f)\n", ib < nEB ? Form("%2.0f-%2.0f", eB[ib], eB[ib + 1]) : " all ",
                      a, da, b, db, c3, dc));
        }
        // figure
        auto* c = new TCanvas("c14e", "", 1500, 1000);
        c->Divide(3, 2);
        c->cd(1);
        gPad->SetGrid();
        hRefCut->SetLineColor(kGray + 1);
        hRefCut->SetFillColorAlpha(kGray, 0.4);
        hRefTL->SetLineColor(kBlue + 1);
        hRefTL->SetLineWidth(2);
        h1[0]->SetLineColor(kRed + 1);
        h1[0]->SetLineWidth(2);
        hRefCut->SetTitle(h1[0]->GetTitle());
        hRefCut->Draw("hist");
        hRefTL->Draw("hist same");
        h1[0]->Draw("hist same");
        auto* lg = new TLegend(0.42, 0.7, 0.89, 0.89);
        lg->AddEntry(hRefCut, "corte p PostAnalysis, E_{x}(TL)", "f");
        lg->AddEntry(hRefTL, "corte p y clasificados p, E_{x}(R_{1/2})", "l");
        lg->AddEntry(h1[0], "clasificados p (fiducial), E_{x}(R_{1/2})", "l");
        lg->Draw();
        for(int h = 1; h < 3; h++)
        {
            c->cd(h + 1);
            gPad->SetGrid();
            h1[h]->SetLineColor(h == 1 ? kBlue + 1 : kGreen + 2);
            h1[h]->SetLineWidth(2);
            auto* lg2 = new TLegend(0.45, 0.75, 0.89, 0.89);
            if(h == 1)
            {
                hDprof->SetLineColor(kGray + 2);
                hDprof->SetLineStyle(2);
                hDprof->SetTitle(h1[1]->GetTitle());
                hDprof->Draw("hist");
                h1[1]->Draw("hist same");
                hDfromT->SetLineColor(kGreen + 2);
                hDfromT->SetLineWidth(2);
                hDfromT->Draw("hist same");
                gPad->SetLogy();
                lg2->AddEntry(hDprof, "solo perfil", "l");
                lg2->AddEntry(h1[1], "perfil + arbitraje cinematico", "l");
                lg2->AddEntry(hDfromT, "de ellos, perfil t #rightarrow d", "l");
            }
            else
            {
                h1[2]->Draw("hist");
                hTfromD->SetLineColor(kBlue + 1);
                hTfromD->SetFillColorAlpha(kBlue, 0.3);
                hTfromD->Draw("hist same");
                lg2->AddEntry(h1[2], "t (Z = 1), final", "l");
                lg2->AddEntry(hTfromD, "de ellos, perfil d #rightarrow t", "f");
            }
            lg2->Draw();
        }
        for(int h = 0; h < 3; h++)
        {
            c->cd(h + 4);
            gPad->SetLogz();
            h2[h]->Draw("colz");
        }
        c->SaveAs("./Outputs/step14_Ex_own.png");
    }
    // F3: PID plane (RawTL, Qtot) of all L1 coloured by the profile classification (PC, COMB), |eps| < 45
    {
        auto* c = new TCanvas("c14c", "", 1600, 1100);
        c->Divide(2, 2);
        const char* tt[4] {"classified p", "classified d", "classified t (Z = 1, |z_{A,t}| < 5)", "classified t, Z = 2 branch (removed)"};
        for(int h = 0; h < 4; h++)
        {
            c->cd(h + 1);
            gPad->SetLogz();
            auto* hh = new TH2D(Form("hpid%d", h), Form("L1, |#varepsilon|<45#circ, pad-column profile, %s;RawTL [raw units];Q_{total}", tt[h]),
                                150, 0, 150, 150, 0, 3e5);
            for(auto& e : dat)
                if(e.eps < 45 && cls4(e) == h)
                    hh->Fill(e.rawTL, e.Qtot);
            hh->Draw("colz");
        }
        c->SaveAs("./Outputs/step14_pid_classes.png");
    }

    // ---------------------------------------------------- figures
    // F1: toy, fraction correct vs eps for each species, PC and AR, three methods
    {
        auto* c = new TCanvas("c14a", "", 1500, 900);
        c->Divide(3, 2);
        int col[3] {kRed + 1, kBlue + 1, kGreen + 2};
        int mk[3] {20, 21, 22};
        int pad = 1;
        for(int k : {0, 1})
            for(int mt = 0; mt < 3; mt++)
            {
                c->cd(pad++);
                gPad->SetGrid();
                gPad->DrawFrame(0, 0, 70, 1.05,
                                Form("toy, %s profile, %s;|#varepsilon| [deg];fraction correctly identified",
                                     k == 0 ? "ActRoot" : "pad-column", mN[mt]));
                auto* lg = new TLegend(0.15, 0.15, 0.45, 0.35);
                for(int sp = 0; sp < nH; sp++)
                {
                    auto* g = new TGraphErrors();
                    for(int ie = 0; ie < 7; ie++)
                    {
                        double n = nT[ie][sp], p = n ? conf[k][mt][ie][sp][sp] / n : 0;
                        g->SetPoint(ie, eV[ie] + (sp - 1) * 0.8, p);
                        g->SetPointError(ie, 0, n ? std::sqrt(p * (1 - p) / n) : 0);
                    }
                    g->SetMarkerStyle(mk[sp]);
                    g->SetMarkerColor(col[sp]);
                    g->SetLineColor(col[sp]);
                    g->Draw("PL same");
                    lg->AddEntry(g, hN[sp], "pl");
                }
                auto* l = new TLine(0, 1. / 3, 70, 1. / 3);
                l->SetLineStyle(3);
                l->Draw();
                lg->Draw();
            }
        c->SaveAs("./Outputs/step14_toy_id.png");
    }
    // F2: data. (a) chi2_p - chi2_d vs eps for P-truth / D-truth (PC); (b) zA_p (amplitude pull of p hypothesis)
    // for P-truth and D-truth (PC); (c) fraction correct vs eps for SHAPE / AMPL / COMB (PC); (d) same AR
    {
        auto* c = new TCanvas("c14b", "", 1500, 900);
        c->Divide(3, 2);
        auto* hs0 = new TH1D("hs0", "PC, |#varepsilon|<30: shape only;#chi^{2}_{n}(p) #minus #chi^{2}_{n}(d);normalised", 80,
                             -0.04, 0.04);
        auto* hs1 = (TH1D*)hs0->Clone("hs1");
        auto* hz0 = new TH1D("hz0", "PC, |#varepsilon|<30: amplitude;z_{A}(p hypothesis) = ln(A_{p}/G)/#sigma;normalised",
                             80, -6, 14);
        auto* hz1 = (TH1D*)hz0->Clone("hz1");
        auto* hs2 = new TH1D("hs2", "PC, |#varepsilon| 60-75: shape only;#chi^{2}_{n}(p) #minus #chi^{2}_{n}(d);normalised", 80,
                             -0.04, 0.04);
        auto* hs3 = (TH1D*)hs2->Clone("hs3");
        auto* hz2 = new TH1D("hz2", "PC, |#varepsilon| 60-75: amplitude;z_{A}(p hypothesis);normalised", 80, -6, 14);
        auto* hz3 = (TH1D*)hz2->Clone("hz3");
        for(auto& e : dat)
        {
            if(e.truth < 0 || e.truth > 1 || e.cal)
                continue;
            if(!(e.f.chi2[1][0] >= 0 && e.f.chi2[1][1] >= 0))
                continue;
            double z[3] {};
            classify(e, cdat, 1, 2, true, z);
            double ds = e.f.chi2[1][0] - e.f.chi2[1][1];
            if(e.eps < 30)
            {
                (e.truth == 0 ? hs0 : hs1)->Fill(ds);
                (e.truth == 0 ? hz0 : hz1)->Fill(z[0]);
            }
            else if(e.eps >= 60)
            {
                (e.truth == 0 ? hs2 : hs3)->Fill(ds);
                (e.truth == 0 ? hz2 : hz3)->Fill(z[0]);
            }
        }
        TH1D* hh[4][2] {{hs0, hs1}, {hz0, hz1}, {hs2, hs3}, {hz2, hz3}};
        int pads[4] {1, 2, 4, 5};
        for(int i = 0; i < 4; i++)
        {
            c->cd(pads[i]);
            gPad->SetGrid();
            for(int j = 0; j < 2; j++)
            {
                if(hh[i][j]->Integral() > 0)
                    hh[i][j]->Scale(1. / hh[i][j]->Integral());
                hh[i][j]->SetLineColor(j ? kBlue + 1 : kRed + 1);
                hh[i][j]->SetLineWidth(2);
            }
            hh[i][0]->SetMaximum(1.15 * std::max(hh[i][0]->GetMaximum(), hh[i][1]->GetMaximum()));
            hh[i][0]->Draw("hist");
            hh[i][1]->Draw("hist same");
            auto* lg = new TLegend(0.6, 0.75, 0.89, 0.89);
            lg->AddEntry(hh[i][0], Form("P-truth (%.0f)", hh[i][0]->GetEntries()), "l");
            lg->AddEntry(hh[i][1], Form("D-truth (%.0f)", hh[i][1]->GetEntries()), "l");
            lg->Draw();
        }
        for(int k : {1, 0})
        {
            c->cd(k == 1 ? 3 : 6);
            gPad->SetGrid();
            gPad->DrawFrame(0, 0, 75, 1.05,
                            Form("data, %s profile;|#varepsilon| [deg];fraction correctly identified",
                                 k == 0 ? "ActRoot" : "pad-column"));
            auto* lg = new TLegend(0.13, 0.13, 0.6, 0.36);
            int mcol[3] {kGray + 2, kOrange + 7, kMagenta + 1};
            for(int mt = 0; mt < 3; mt++)
                for(int tr = 0; tr < 2; tr++)
                {
                    auto* g = new TGraphErrors();
                    for(int ib = 0; ib < nEB; ib++)
                    {
                        double n = 0, ok = 0;
                        for(auto& e : dat)
                            if(e.truth == tr && !e.cal && ebin(e.eps) == ib)
                            {
                                n++;
                                ok += classify(e, cdat, k, mt, true) == tr;
                            }
                        double p = n ? ok / n : 0;
                        g->SetPoint(ib, 0.5 * (eB[ib] + eB[ib + 1]), p);
                        g->SetPointError(ib, 0, n ? std::sqrt(p * (1 - p) / n) : 0);
                    }
                    g->SetMarkerStyle(tr ? 21 : 24);
                    g->SetMarkerColor(mcol[mt]);
                    g->SetLineColor(mcol[mt]);
                    g->SetLineStyle(tr ? 1 : 2);
                    g->Draw("PL same");
                    lg->AddEntry(g, Form("%s, %s", tr ? "D-truth" : "P-truth", mN[mt]), "pl");
                }
            lg->Draw();
        }
        c->SaveAs("./Outputs/step14_data_id.png");
    }
}
