// =============================================================================
// Step17_TimeOffsets.cxx
// -----------------------------------------------------------------------------
// Pad-dependent offsets of the drift coordinate z (= peak time x v_drift).
// ActRoot applies a gain alignment per pad (PadAlign) but no TIME alignment: the
// peak time of each pad is used as it comes. A time offset of a pad / AGET shows up
// as a systematic shift of the z of that pad for every track.
//
//  (1) Map from the HEAVY recoil of elastic d (inD, |Ex(7Li,d)| < 0.4 MeV): z of each
//      pad (charge-weighted centroid of its voxels) minus the z of the line PREDICTED by
//      momentum conservation from the light (beam along x), minus the event mean.
//      -> independent of the heavy fit itself.
//  (2) Map from the LIGHT tracks (all L1, |eps| < 45 deg, fine z): residual in z of each
//      pad w.r.t. the track's own straight-line fit.
//  (3) Comparison heavy vs light maps, per pad and per AGET (LT.txt), stability between
//      even and odd runs, dependence on charge (time walk) and drift height.
//  (4) Effect: the heavy is refitted correcting its pads with the LIGHT map (independent)
//      and the light with the HEAVY+LIGHT map built on the other run parity
//      (cross-validation): heavy angle bias vs momentum conservation, elastic Ex(7Li)
//      vs phi, and g0/g1 widths of Ex(8Li).
// Output: ./Outputs/step17_summary.txt, ./Outputs/step17_*.png,
//         ./Outputs/step17_time_offsets.root (maps)
// Usage : root -l -b -q 'Step17_TimeOffsets.cxx+O'
// =============================================================================
#include "ActMergerData.h"

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMatrixDSym.h"
#include "TMatrixDSymEigen.h"
#include "TProfile.h"
#include "TStyle.h"
#include "TTree.h"

#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>

#include "ChargeProfileUtils.h"

namespace S17
{
using V = ROOT::Math::XYZVector;
constexpr int NP {128};
constexpr double kD {CP::kDriftFactor};
double PadX(double x) { return (x + 0.5) * CP::kPad; }

struct Acc
{
    std::vector<double> s, s2, n;
    Acc() : s(NP * NP, 0), s2(NP * NP, 0), n(NP * NP, 0) {}
    void Fill(int x, int y, double v)
    {
        if(x < 0 || y < 0 || x >= NP || y >= NP || std::abs(v) > 4)
            return;
        int i = x + NP * y;
        s[i] += v;
        s2[i] += v * v;
        n[i]++;
    }
    double Mean(int i) const { return n[i] > 0 ? s[i] / n[i] : 0; }
    double Err(int i) const
    {
        if(n[i] < 2)
            return 1e9;
        double m = s[i] / n[i];
        return std::sqrt(std::max(1e-6, s2[i] / n[i] - m * m) / n[i]);
    }
};

// straight-line fit (PCA), optional weights
std::pair<V, V> FitLine(const std::vector<V>& p, const std::vector<double>* w = nullptr)
{
    V c;
    double sw = 0;
    for(size_t i = 0; i < p.size(); i++)
    {
        double ww = w ? (*w)[i] : 1;
        c += ww * p[i];
        sw += ww;
    }
    c /= sw;
    TMatrixDSym M(3);
    for(size_t i = 0; i < p.size(); i++)
    {
        double ww = w ? (*w)[i] : 1;
        V d = p[i] - c;
        double a[3] {d.X(), d.Y(), d.Z()};
        for(int r = 0; r < 3; r++)
            for(int q = 0; q < 3; q++)
                M(r, q) += ww * a[r] * a[q];
    }
    TMatrixDSymEigen E(M);
    auto ev = E.GetEigenVectors();
    V u(ev(0, 0), ev(1, 0), ev(2, 0));
    return {c, u.Unit()};
}
// z of the line at the (x,y) of point p
double ZLineAt(const V& c, const V& u, const V& p)
{
    double uxy2 = u.X() * u.X() + u.Y() * u.Y();
    double t = ((p.X() - c.X()) * u.X() + (p.Y() - c.Y()) * u.Y()) / uxy2;
    return c.Z() + t * u.Z();
}
double Median(std::vector<double> v)
{
    if(v.size() < 10)
        return NAN;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}
double RobustWidth(std::vector<double> v)
{
    if(v.size() < 20)
        return NAN;
    std::sort(v.begin(), v.end());
    return (v[int(0.84 * v.size())] - v[int(0.16 * v.size())]) / 2;
}

struct Pad
{
    short x, y;
    float z, q;
    bool sat;
    short nv {1};
};
struct Ev
{
    int run;
    bool el, inP;
    float EB, Ed, Ep, TL, rpx, eps, phL, thAR;
    V rp;
    std::vector<Pad> heavy, light;
};

struct PeakFit
{
    double mu[2] {}, sg[2] {}, esg[2] {};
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
    h->Fit(&f, "QRL0");
    for(int k = 0; k < 2; k++)
    {
        r.mu[k] = f.GetParameter(1 + 3 * k);
        r.sg[k] = f.GetParameter(2 + 3 * k);
        r.esg[k] = f.GetParError(2 + 3 * k);
    }
    return r;
}
} // namespace S17

void Step17_TimeOffsets()
{
    using namespace S17;
    gStyle->SetOptStat(0);
    std::ofstream txt("./Outputs/step17_summary.txt");
    auto both = [&](const std::string& s)
    {
        std::cout << s;
        txt << s;
    };

    // ---------------------------------------------------------------- LT: pad -> AGET
    std::vector<int> aget(NP * NP, -1);
    {
        std::ifstream lt("../../Calibrations/Actar/LT.txt");
        int c, a, g, ch, x, y;
        while(lt >> c >> a >> g >> ch >> x >> y)
            if(x >= 0 && y >= 0 && x < NP && y < NP)
                aget[x + NP * y] = (c * 4 + a) * 4 + g;
    }

    // ---------------------------------------------------------------- inputs
    std::map<std::pair<int, int>, std::array<float, 5>> hk; // EBeam, Ed, Ep, ExDd, phL
    {
        TFile f("./Outputs/step7_hk.root");
        auto* t = f.Get<TTree>("HK");
        int r, e;
        float EB, Ed, Ep, Ex, ph;
        t->SetBranchAddress("run", &r);
        t->SetBranchAddress("entry", &e);
        t->SetBranchAddress("EBeam", &EB);
        t->SetBranchAddress("Ed", &Ed);
        t->SetBranchAddress("Ep", &Ep);
        t->SetBranchAddress("ExDd", &Ex);
        t->SetBranchAddress("phL", &ph);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            hk[{r, e}] = {EB, Ed, Ep, Ex, ph};
        }
    }
    std::vector<Ev> evs;
    {
        TFile f(CP::kSkimFile);
        auto* t = f.Get<TTree>("L1");
        ActRoot::MergerData* m = nullptr;
        std::vector<float>*vx = 0, *vy = 0, *vz = 0, *vzf = 0, *vq = 0, *hx = 0, *hy = 0, *hz = 0, *hq = 0, *hd = 0, *lp = 0, *ld = 0;
        std::vector<bool>* vs = 0;
        bool inP, inD;
        t->SetBranchAddress("MergerData", &m);
        t->SetBranchAddress("vx", &vx);
        t->SetBranchAddress("vy", &vy);
        t->SetBranchAddress("vz", &vz);
        t->SetBranchAddress("vzf", &vzf);
        t->SetBranchAddress("vq", &vq);
        t->SetBranchAddress("vsat", &vs);
        t->SetBranchAddress("hx", &hx);
        t->SetBranchAddress("hy", &hy);
        t->SetBranchAddress("hz", &hz);
        t->SetBranchAddress("hq", &hq);
        t->SetBranchAddress("heavyDir", &hd);
        t->SetBranchAddress("linePoint", &lp);
        t->SetBranchAddress("lineDir", &ld);
        t->SetBranchAddress("inP", &inP);
        t->SetBranchAddress("inD", &inD);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            auto it = hk.find({m->fRun, m->fEntry});
            if(it == hk.end() || vx->size() < 8)
                continue;
            auto [EB, Ed, Ep, ExDd, phL] = it->second;
            Ev e;
            e.run = m->fRun;
            e.inP = inP;
            e.el = inD && std::abs(ExDd) < 0.4;
            e.EB = EB;
            e.Ed = Ed;
            e.Ep = Ep;
            e.TL = m->fLight.fTL;
            e.rpx = m->fRP.X();
            e.phL = phL;
            e.thAR = m->fThetaLight;
            e.rp = V(m->fRP.X(), m->fRP.Y(), m->fRP.Z());
            auto tr = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld);
            e.eps = tr.eps;
            if(!e.el && !e.inP)
                continue;
            for(size_t j = 0; j < vx->size(); j++)
                e.light.push_back({(short)(*vx)[j], (short)(*vy)[j], (float)(((*vz)[j] + (*vzf)[j]) * kD), (*vq)[j],
                                   (bool)(*vs)[j]});
            // heavy: charge-weighted z centroid per pad
            if(e.el && hd && hd->size() == 3 && hx->size() >= 10)
            {
                std::map<int, std::pair<double, double>> pz;
                std::map<int, int> nvp;
                for(size_t j = 0; j < hx->size(); j++)
                {
                    int k = int((*hx)[j]) + NP * int((*hy)[j]);
                    pz[k].first += (*hq)[j] * ((*hz)[j] + 0.5) * kD;
                    pz[k].second += (*hq)[j];
                    nvp[k]++;
                }
                for(auto& [k, v] : pz)
                    if(v.second > 0)
                        e.heavy.push_back({(short)(k % NP), (short)(k / NP), (float)(v.first / v.second), (float)v.second, false, (short)nvp[k]});
            }
            evs.push_back(std::move(e));
        }
    }
    both(Form("# events: %zu (elastic d with heavy: %ld, p cut: %ld)\n", evs.size(),
              std::count_if(evs.begin(), evs.end(), [](const Ev& e) { return !e.heavy.empty(); }),
              std::count_if(evs.begin(), evs.end(), [](const Ev& e) { return e.inP; })));

    const double mB = 6533.83, mD = 1875.61, mP = 938.27;
    auto Mom = [](double E, double M) { return std::sqrt(E * E + 2 * E * M); };
    auto LightPoints = [&](const Ev& e, const std::vector<double>* off)
    {
        std::vector<V> p;
        for(auto& v : e.light)
            p.emplace_back(PadX(v.x), PadX(v.y), v.z - (off ? (*off)[v.x + NP * v.y] : 0));
        return p;
    };
    auto LightDir = [&](const Ev& e, const std::vector<V>& p)
    {
        auto [c, u] = FitLine(p);
        // orientation: from RP towards the track
        if((c - e.rp).Dot(u) < 0)
            u = -u;
        return std::make_pair(c, u);
    };
    // beam direction: ActRoot's average beam fit (bz = -0.2, by = +0.1 deg), confirmed by the light kinematics (section 5)
    const V bRef(std::cos(-0.2 * TMath::DegToRad()) * std::cos(0.1 * TMath::DegToRad()),
                 std::cos(-0.2 * TMath::DegToRad()) * std::sin(0.1 * TMath::DegToRad()), std::sin(-0.2 * TMath::DegToRad()));
    auto PredHeavy = [&](const Ev& e, const V& l) { return (Mom(e.EB, mB) * bRef - Mom(e.Ed, mD) * l).Unit(); };

    // ---------------------------------------------------------------- (1)+(2) maps, per run parity
    Acc accH[2], accL[2], accHq[1];
    // time walk / drift height studies (light, all parities)
    TProfile pQ("pQ", "Light: z residual vs pad charge;q (peak height);#Deltaz [mm]", 20, 0, 4000);
    TProfile pQs("pQs", "", 1, 0, 1);
    TProfile pQH("pQH", "Heavy: z residual vs pad charge;q;#Deltaz [mm]", 20, 0, 8000);
    std::vector<double> rzLight, rzLightSat;
    for(auto& e : evs)
    {
        int par = e.run % 2;
        // heavy
        if(!e.heavy.empty())
        {
            auto [c, l] = LightDir(e, LightPoints(e, nullptr));
            V pr = PredHeavy(e, l);
            std::vector<double> r;
            for(auto& h : e.heavy)
            {
                V p(PadX(h.x), PadX(h.y), h.z);
                double s = (p - e.rp).Dot(pr);
                r.push_back(p.Z() - (e.rp.Z() + s * pr.Z()));
            }
            double mean = 0;
            int nm = 0;
            for(double v : r)
                if(std::abs(v) < 4)
                {
                    mean += v;
                    nm++;
                }
            if(nm > 5)
            {
                mean /= nm;
                for(size_t j = 0; j < r.size(); j++)
                {
                    accH[par].Fill(e.heavy[j].x, e.heavy[j].y, r[j] - mean);
                    pQH.Fill(e.heavy[j].q, r[j] - mean);
                }
            }
        }
        // light
        if(e.eps < 45 && e.light.size() >= 10)
        {
            auto p = LightPoints(e, nullptr);
            auto [c, u] = FitLine(p);
            for(size_t j = 0; j < p.size(); j++)
            {
                double r = p[j].Z() - ZLineAt(c, u, p[j]);
                accL[par].Fill(e.light[j].x, e.light[j].y, r);
                if(std::abs(r) < 4)
                {
                    if(e.light[j].sat)
                        rzLightSat.push_back(r);
                    else
                    {
                        pQ.Fill(e.light[j].q, r);
                        rzLight.push_back(r);
                    }
                }
            }
        }
    }
    // maps (per pad) and per-AGET aggregation
    const int nMin = 30;
    auto MakeMap = [&](const Acc& a, const char* n, const char* t)
    {
        auto* h = new TH2D(n, t, NP, 0, NP, NP, 0, NP);
        h->SetDirectory(nullptr);
        for(int x = 0; x < NP; x++)
            for(int y = 0; y < NP; y++)
            {
                int i = x + NP * y;
                if(a.n[i] >= nMin)
                    h->SetBinContent(x + 1, y + 1, a.Mean(i));
            }
        return h;
    };
    Acc H, L;
    for(int p = 0; p < 2; p++)
        for(int i = 0; i < NP * NP; i++)
        {
            H.s[i] += accH[p].s[i];
            H.s2[i] += accH[p].s2[i];
            H.n[i] += accH[p].n[i];
            L.s[i] += accL[p].s[i];
            L.s2[i] += accL[p].s2[i];
            L.n[i] += accL[p].n[i];
        }
    auto* hMapH = MakeMap(H, "hMapH", "Pesada (d el#acute{a}sticos): #Deltaz por pad [mm];pad x;pad y");
    auto* hMapL = MakeMap(L, "hMapL", "Ligera (todas, |#varepsilon|<45#circ): #Deltaz por pad [mm];pad x;pad y");

    // per-AGET means
    const int nA = 256;
    auto AgetMeans = [&](const Acc& a, std::vector<double>& m, std::vector<double>& em, std::vector<double>& nn)
    {
        m.assign(nA, 0);
        em.assign(nA, 1e9);
        nn.assign(nA, 0);
        std::vector<double> s(nA, 0), s2(nA, 0);
        for(int i = 0; i < NP * NP; i++)
        {
            int g = aget[i];
            if(g < 0 || a.n[i] == 0)
                continue;
            s[g] += a.s[i];
            s2[g] += a.s2[i];
            nn[g] += a.n[i];
        }
        for(int g = 0; g < nA; g++)
            if(nn[g] > 200)
            {
                m[g] = s[g] / nn[g];
                em[g] = std::sqrt(std::max(1e-6, s2[g] / nn[g] - m[g] * m[g]) / nn[g]);
            }
    };
    std::vector<double> mH, emH, nH, mL, emL, nL, mL0, emL0, nL0, mL1, emL1, nL1, mH0, emH0, nH0, mH1, emH1, nH1;
    AgetMeans(H, mH, emH, nH);
    AgetMeans(L, mL, emL, nL);
    AgetMeans(accL[0], mL0, emL0, nL0);
    AgetMeans(accL[1], mL1, emL1, nL1);
    AgetMeans(accH[0], mH0, emH0, nH0);
    AgetMeans(accH[1], mH1, emH1, nH1);

    // statistics of the maps
    auto Corr = [](const std::vector<double>& a, const std::vector<double>& b)
    {
        double n = a.size(), sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
        for(size_t i = 0; i < a.size(); i++)
        {
            sa += a[i];
            sb += b[i];
            saa += a[i] * a[i];
            sbb += b[i] * b[i];
            sab += a[i] * b[i];
        }
        return (sab / n - sa / n * sb / n) / std::sqrt((saa / n - sa * sa / n / n) * (sbb / n - sb * sb / n / n));
    };
    auto Rms = [](const std::vector<double>& a)
    {
        double s = 0, s2 = 0;
        for(double v : a)
        {
            s += v;
            s2 += v * v;
        }
        return std::sqrt(std::max(0., s2 / a.size() - s * s / a.size() / a.size()));
    };
    both("\n# (1-3) Offset maps\n");
    {
        // per pad
        std::vector<double> a, b, a0, a1, h0, h1, eL;
        for(int i = 0; i < NP * NP; i++)
        {
            if(L.n[i] >= 100)
            {
                eL.push_back(L.Err(i));
                a.push_back(L.Mean(i));
            }
            if(accL[0].n[i] >= 100 && accL[1].n[i] >= 100)
            {
                a0.push_back(accL[0].Mean(i));
                a1.push_back(accL[1].Mean(i));
            }
            if(accH[0].n[i] >= 100 && accH[1].n[i] >= 100)
            {
                h0.push_back(accH[0].Mean(i));
                h1.push_back(accH[1].Mean(i));
            }
        }
        both(Form("  light map: %zu pads with >=100 entries; rms of pad offsets %.3f mm (median stat. error %.3f mm)\n", a.size(),
                  Rms(a), Median(eL)));
        both(Form("  stability, light map even vs odd runs: corr %.2f over %zu pads\n", Corr(a0, a1), a0.size()));
        both(Form("  stability, heavy map even vs odd runs: corr %.2f over %zu pads\n", Corr(h0, h1), h0.size()));
        std::vector<double> hp, lp;
        for(int i = 0; i < NP * NP; i++)
            if(H.n[i] >= 100 && L.n[i] >= 100)
            {
                hp.push_back(H.Mean(i));
                lp.push_back(L.Mean(i));
            }
        both(Form("  heavy vs light map, common pads (>=100 each): %zu, corr %.2f, rms heavy %.3f, rms light %.3f mm\n", hp.size(),
                  Corr(hp, lp), Rms(hp), Rms(lp)));
        // per AGET
        std::vector<double> gh, gl, gl0, gl1, glAll;
        for(int g = 0; g < nA; g++)
        {
            if(nL[g] > 2000)
                glAll.push_back(mL[g]);
            if(nL0[g] > 2000 && nL1[g] > 2000)
            {
                gl0.push_back(mL0[g]);
                gl1.push_back(mL1[g]);
            }
            if(nH[g] > 2000 && nL[g] > 2000)
            {
                gh.push_back(mH[g]);
                gl.push_back(mL[g]);
            }
        }
        both(Form("  per AGET (64 ch = 2 columns x 32 rows): light rms of AGET offsets %.3f mm over %zu AGETs\n", Rms(glAll),
                  glAll.size()));
        both(Form("  per AGET light even vs odd: corr %.2f (%zu AGETs) ; heavy vs light: corr %.2f (%zu AGETs)\n", Corr(gl0, gl1),
                  gl0.size(), Corr(gh, gl), gh.size()));
        // fraction of the pad-to-pad variance explained by the AGET mean
        std::vector<double> res;
        for(int i = 0; i < NP * NP; i++)
            if(L.n[i] >= 100 && aget[i] >= 0 && nL[aget[i]] > 2000)
                res.push_back(L.Mean(i) - mL[aget[i]]);
        both(Form("  light: rms pad offset %.3f mm, after subtracting its AGET mean %.3f mm\n", Rms(a), Rms(res)));
    }
    // time walk
    both("\n# Time walk (light pads, residual vs own line fit)\n");
    for(int b = 1; b <= pQ.GetNbinsX(); b += 2)
        if(pQ.GetBinEntries(b) > 500)
            both(Form("  q %4.0f-%4.0f : %+.3f mm (%.0f)\n", pQ.GetBinLowEdge(b), pQ.GetBinLowEdge(b) + pQ.GetBinWidth(b),
                      pQ.GetBinContent(b), pQ.GetBinEntries(b)));
    both(Form("  saturated pads: median %+.3f mm (N %zu) ; non saturated: %+.3f mm\n", Median(rzLightSat), rzLightSat.size(),
              Median(rzLight)));

    // ---------------------------------------------------------------- (4) corrections, cross-validated
    // offsets to correct parity p: built on parity 1-p.
    //   for the HEAVY : light map only (independent of the heavy kinematics)
    //   for the LIGHT : combined heavy+light map (inverse-variance), fallback AGET mean of the light
    std::vector<double> offH[2], offL[2];
    for(int p = 0; p < 2; p++)
    {
        const Acc& l = accL[1 - p];
        const Acc& h = accH[1 - p];
        std::vector<double> gm, gem, gn;
        AgetMeans(l, gm, gem, gn);
        offH[p].assign(NP * NP, 0);
        offL[p].assign(NP * NP, 0);
        for(int i = 0; i < NP * NP; i++)
        {
            double fb = (aget[i] >= 0 && gn[aget[i]] > 2000) ? gm[aget[i]] : 0;
            offH[p][i] = l.n[i] >= nMin ? l.Mean(i) : fb;
            double wl = l.n[i] >= nMin ? 1 / std::pow(l.Err(i), 2) : 0, wh = h.n[i] >= nMin ? 1 / std::pow(h.Err(i), 2) : 0;
            offL[p][i] = (wl + wh) > 0 ? (wl * l.Mean(i) + wh * h.Mean(i)) / (wl + wh) : fb;
        }
    }
    // heavy angle vs prediction
    const int nPhi = 12;
    std::vector<double> dzAR[nPhi], dzRaw[nPhi], dzCor[nPhi], thRaw, thCor, thAR, dzAll[3];
    std::vector<double> exEl[3][nPhi], exElAll[3];
    TH1D* hEx[3][2];
    const char* exN[3] {"ActRoot", "propio", "corregido"};
    for(int k = 0; k < 3; k++)
        for(int s = 0; s < 2; s++)
        {
            hEx[k][s] = new TH1D(Form("hEx_%d_%d", k, s), ";E_{x} [MeV];Counts / 100 keV", 110, -2, 9);
            hEx[k][s]->SetDirectory(nullptr);
        }
    CP::ExCalculator exD("7Li", "d", "d", "2H");
    CP::ExCalculator exP("7Li", "d", "p", "1H");
    for(auto& e : evs)
    {
        int par = e.run % 2;
        int bphi = std::clamp(int((e.phL + 180) / 360 * nPhi), 0, nPhi - 1);
        auto [cl0, l0] = LightDir(e, LightPoints(e, nullptr));
        auto [cl1, l1] = LightDir(e, LightPoints(e, &offL[par]));
        double th0 = std::acos(std::clamp(bRef.Dot(l0), -1., 1.)) * TMath::RadToDeg();
        double th1 = std::acos(std::clamp(bRef.Dot(l1), -1., 1.)) * TMath::RadToDeg();
        if(e.el)
        {
            double ex[3] {exD.Ex(e.TL, e.thAR, e.rpx), exD.Ex(e.TL, th0, e.rpx), exD.Ex(e.TL, th1, e.rpx)};
            for(int k = 0; k < 3; k++)
            {
                exEl[k][bphi].push_back(ex[k]);
                exElAll[k].push_back(ex[k]);
            }
        }
        if(e.inP)
        {
            double ex[3] {exP.Ex(e.TL, e.thAR, e.rpx), exP.Ex(e.TL, th0, e.rpx), exP.Ex(e.TL, th1, e.rpx)};
            for(int k = 0; k < 3; k++)
            {
                hEx[k][0]->Fill(ex[k]);
                if(e.eps < 20)
                    hEx[k][1]->Fill(ex[k]);
            }
        }
        if(e.heavy.size() < 10)
            continue;
        // prediction from the (raw) light: the comparison isolates the heavy correction
        V pr = PredHeavy(e, l0);
        std::vector<V> p0, p1;
        std::vector<double> w;
        for(auto& h : e.heavy)
        {
            p0.emplace_back(PadX(h.x), PadX(h.y), h.z);
            p1.emplace_back(PadX(h.x), PadX(h.y), h.z - offH[par][h.x + NP * h.y]);
            w.push_back(h.q);
        }
        auto [c0, u0] = FitLine(p0, &w);
        auto [c1, u1] = FitLine(p1, &w);
        if(u0.X() < 0)
            u0 = -u0;
        if(u1.X() < 0)
            u1 = -u1;
        double r2d = TMath::RadToDeg();
        dzRaw[bphi].push_back((u0 - pr).Z() * r2d);
        dzCor[bphi].push_back((u1 - pr).Z() * r2d);
        dzAll[0].push_back((u0 - pr).Z() * r2d);
        dzAll[1].push_back((u1 - pr).Z() * r2d);
        double tp = std::acos(std::clamp(pr.X(), -1., 1.)) * r2d;
        thRaw.push_back(std::acos(std::clamp(u0.X(), -1., 1.)) * r2d - tp);
        thCor.push_back(std::acos(std::clamp(u1.X(), -1., 1.)) * r2d - tp);
    }
    both("\n# (4) Effect of the correction (cross-validated: maps from the other run parity)\n");
    both("  Heavy direction - prediction (elastic d), Z component [deg]; heavy corrected with the LIGHT map only\n"
         "   phiL bin   |  raw   | corrected\n");
    auto* gRaw = new TGraph;
    auto* gCor = new TGraph;
    double ampRaw[2] {1e9, -1e9}, ampCor[2] {1e9, -1e9};
    for(int b = 0; b < nPhi; b++)
    {
        double ph = -180 + 360. / nPhi * (b + 0.5);
        double r = Median(dzRaw[b]), c = Median(dzCor[b]);
        both(Form("   %+5.0f      | %+5.2f  | %+5.2f   (%zu)\n", ph, r, c, dzRaw[b].size()));
        if(!std::isnan(r))
        {
            gRaw->AddPoint(ph, r);
            gCor->AddPoint(ph + 3, c);
            ampRaw[0] = std::min(ampRaw[0], r);
            ampRaw[1] = std::max(ampRaw[1], r);
            ampCor[0] = std::min(ampCor[0], c);
            ampCor[1] = std::max(ampCor[1], c);
        }
    }
    both(Form("  all: median dZ raw %+.2f -> corrected %+.2f deg ; peak-to-peak vs phi %.2f -> %.2f deg\n", Median(dzAll[0]),
              Median(dzAll[1]), ampRaw[1] - ampRaw[0], ampCor[1] - ampCor[0]));
    both(Form("  theta_heavy - predicted: median %+.2f -> %+.2f deg, width (16-84%%) %.2f -> %.2f deg\n", Median(thRaw),
              Median(thCor), RobustWidth(thRaw), RobustWidth(thCor)));
    both("\n  Elastic Ex(7Li, d hyp.) median vs phiL [keV]  (ActRoot theta | own fit | own fit corrected)\n");
    TGraph* gEx[3];
    double ampEx[3][2];
    for(int k = 0; k < 3; k++)
    {
        gEx[k] = new TGraph;
        ampEx[k][0] = 1e9;
        ampEx[k][1] = -1e9;
    }
    for(int b = 0; b < nPhi; b++)
    {
        double ph = -180 + 360. / nPhi * (b + 0.5);
        double v[3];
        for(int k = 0; k < 3; k++)
        {
            v[k] = 1e3 * Median(exEl[k][b]);
            if(!std::isnan(v[k]))
            {
                gEx[k]->AddPoint(ph + 3 * (k - 1), v[k]);
                ampEx[k][0] = std::min(ampEx[k][0], v[k]);
                ampEx[k][1] = std::max(ampEx[k][1], v[k]);
            }
        }
        both(Form("   %+5.0f  | %+4.0f | %+4.0f | %+4.0f  (%zu)\n", ph, v[0], v[1], v[2], exEl[0][b].size()));
    }
    for(int k = 0; k < 3; k++)
        both(Form("  %-10s: peak-to-peak vs phi %.0f keV, width (16-84%%) %.0f keV\n", exN[k], ampEx[k][1] - ampEx[k][0],
                  1e3 * RobustWidth(exElAll[k])));
    both("\n  Ex(8Li), p cut: 3 gauss + linear (as Step3). sigma g.s. / 0.98 [keV]\n");
    PeakFit pf[3][2];
    for(int s = 0; s < 2; s++)
        for(int k = 0; k < 3; k++)
        {
            pf[k][s] = FitPeaks(hEx[k][s]);
            both(Form("   %-12s %-10s: mu %+4.0f / %4.0f ; sigma %3.0f +- %2.0f / %3.0f +- %2.0f\n", s ? "eps<20" : "corte p", exN[k],
                      1e3 * pf[k][s].mu[0], 1e3 * pf[k][s].mu[1], 1e3 * pf[k][s].sg[0], 1e3 * pf[k][s].esg[0],
                      1e3 * pf[k][s].sg[1], 1e3 * pf[k][s].esg[1]));
        }

    // ---------------------------------------------------------------- (5) is the heavy bias a beam tilt?
    // Beam direction b = (cos(bz) cos(by), cos(bz) sin(by), sin(bz)): scan bz (and by) and look at
    //  - median of (heavy measured - predicted) in Z and Y
    //  - Fourier terms of the elastic Ex(7Li) vs phiL (own light fit): a1 = cos(phi), b1 = sin(phi), a2 = cos(2phi)
    both("\n# (5) Beam-direction scan (own light fit, raw heavy fit). bz, by in deg\n"
         "   bz     by  | heavy dZ  dY  [deg] | dZ(phi~0)  dZ(phi~180) | Ex: mean  cos  sin  cos2  sin2 [keV]\n");
    auto* gScanZ = new TGraph;
    auto* gScanA1 = new TGraph;
    std::vector<std::array<double, 2>> scan;
    for(double bz : {-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8})
        scan.push_back({bz, 0.0});
    for(double by : {-0.2, 0.2})
        scan.push_back({0.4, by});
    for(auto [bz, by] : scan)
    {
        double rz = bz * TMath::DegToRad(), ry = by * TMath::DegToRad();
        V b(std::cos(rz) * std::cos(ry), std::cos(rz) * std::sin(ry), std::sin(rz));
        std::vector<double> dz, dy, dz0, dz180;
        double F[5] {}, nF = 0;
        for(auto& e : evs)
        {
            if(!e.el)
                continue;
            auto [cl, l] = LightDir(e, LightPoints(e, nullptr));
            double th = std::acos(std::clamp(b.Dot(l), -1., 1.)) * TMath::RadToDeg();
            double ex = exD.Ex(e.TL, th, e.rpx);
            if(std::abs(ex) < 1)
            {
                double ph = e.phL * TMath::DegToRad();
                double t[5] {1, std::cos(ph), std::sin(ph), std::cos(2 * ph), std::sin(2 * ph)};
                for(int k = 0; k < 5; k++)
                    F[k] += ex * t[k];
                nF++;
            }
            if(e.heavy.size() < 10)
                continue;
            V pr = (Mom(e.EB, mB) * b - Mom(e.Ed, mD) * l).Unit();
            std::vector<V> p0;
            std::vector<double> w;
            for(auto& h : e.heavy)
            {
                p0.emplace_back(PadX(h.x), PadX(h.y), h.z);
                w.push_back(h.q);
            }
            auto [c0, u0] = FitLine(p0, &w);
            if(u0.X() < 0)
                u0 = -u0;
            double z = (u0 - pr).Z() * TMath::RadToDeg();
            dz.push_back(z);
            dy.push_back((u0 - pr).Y() * TMath::RadToDeg());
            if(std::abs(e.phL) < 30)
                dz0.push_back(z);
            if(std::abs(e.phL) > 150)
                dz180.push_back(z);
        }
        double a0 = 1e3 * F[0] / nF;
        double a[4];
        for(int k = 1; k < 5; k++)
            a[k - 1] = 1e3 * 2 * F[k] / nF;
        both(Form("  %+5.2f  %+5.2f | %+5.2f %+5.2f      |  %+5.2f      %+5.2f     | %+5.0f %+5.0f %+5.0f %+5.0f %+5.0f\n", bz, by,
                  Median(dz), Median(dy), Median(dz0), Median(dz180), a0, a[0], a[1], a[2], a[3]));
        if(by == 0)
        {
            gScanZ->AddPoint(bz, Median(dz));
            gScanA1->AddPoint(bz, a[0]);
        }
    }
    both("  (Fourier terms of Ex are approximate: phi is not uniformly populated)\n");

    // ---------------------------------------------------------------- (6) what does the heavy bias depend on?
    // reference: beam as fitted by ActRoot on average (bz = -0.2, by = +0.1 deg), confirmed by the light (5)
    {
        double rz = -0.2 * TMath::DegToRad(), ry = 0.1 * TMath::DegToRad();
        V b(std::cos(rz) * std::cos(ry), std::cos(rz) * std::sin(ry), std::sin(rz));
        struct Bin
        {
            std::string name;
            std::vector<double> edges;
            std::vector<std::vector<double>> up, dn;
        };
        std::vector<Bin> bins {{"RP z [mm]", {0, 100, 130, 160, 260}, {}, {}},
                               {"RP x [mm]", {0, 60, 100, 140, 256}, {}, {}},
                               {"heavy TL [mm]", {0, 60, 100, 140, 300}, {}, {}},
                               {"theta heavy pred [deg]", {0, 3, 4, 5, 90}, {}, {}}};
        for(auto& B : bins)
        {
            B.up.resize(B.edges.size() - 1);
            B.dn.resize(B.edges.size() - 1);
        }
        for(auto& e : evs)
        {
            if(e.heavy.size() < 10)
                continue;
            auto [cl, l] = LightDir(e, LightPoints(e, nullptr));
            V pr = (Mom(e.EB, mB) * b - Mom(e.Ed, mD) * l).Unit();
            std::vector<V> p0;
            std::vector<double> w, qq;
            double nv = 0, xmin = 1e9, xmax = -1e9;
            for(auto& h : e.heavy)
            {
                p0.emplace_back(PadX(h.x), PadX(h.y), h.z);
                w.push_back(h.q);
                qq.push_back(h.q);
                nv += h.nv;
                xmin = std::min(xmin, PadX(h.x));
                xmax = std::max(xmax, PadX(h.x));
            }
            auto [c0, u0] = FitLine(p0, &w);
            if(u0.X() < 0)
                u0 = -u0;
            double dz = (u0 - pr).Z() * TMath::RadToDeg();
            double val[4] {e.rp.Z(), e.rp.X(), (xmax - xmin) / std::max(0.1, u0.X()),
                           std::acos(std::clamp(pr.X(), -1., 1.)) * TMath::RadToDeg()};
            bool up = pr.Z() > 0;
            for(size_t k = 0; k < bins.size(); k++)
                for(size_t j = 0; j + 1 < bins[k].edges.size(); j++)
                    if(val[k] >= bins[k].edges[j] && val[k] < bins[k].edges[j + 1])
                        (up ? bins[k].up : bins[k].dn)[j].push_back(dz);
        }
        both("\n# (6) Heavy dZ (measured - predicted, beam bz=-0.2 by=+0.1) [deg]: heavy going up | going down (N)\n");
        for(auto& B : bins)
        {
            both("  " + B.name + ":\n");
            for(size_t j = 0; j + 1 < B.edges.size(); j++)
                both(Form("     %7.1f - %-7.1f | %+5.2f (%5zu) | %+5.2f (%5zu)\n", B.edges[j], B.edges[j + 1], Median(B.up[j]),
                          B.up[j].size(), Median(B.dn[j]), B.dn[j].size()));
        }
    }

    // ---------------------------------------------------------------- (7) heavy residual vs column, by height of the pad
    const int nZB = 3;
    const double zb[nZB + 1] {0, 135, 165, 400};
    std::vector<double> colS[nZB], colN[nZB];
    for(int k = 0; k < nZB; k++)
    {
        colS[k].assign(NP / 4, 0);
        colN[k].assign(NP / 4, 0);
    }
    for(auto& e : evs)
    {
        if(e.heavy.size() < 10)
            continue;
        auto [cl, l] = LightDir(e, LightPoints(e, nullptr));
        V pr = PredHeavy(e, l);
        // residual w.r.t. the predicted line through the RP; the event offset is removed with the first 30 mm
        std::vector<std::array<double, 3>> r;
        double m0 = 0;
        int n0 = 0;
        for(auto& h : e.heavy)
        {
            V p(PadX(h.x), PadX(h.y), h.z);
            double s = (p - e.rp).Dot(pr);
            double d = p.Z() - (e.rp.Z() + s * pr.Z());
            r.push_back({(double)h.x, p.Z(), d});
            if(s < 30 && std::abs(d) < 4)
            {
                m0 += d;
                n0++;
            }
        }
        if(n0 < 5)
            continue;
        m0 /= n0;
        for(auto& a : r)
            if(std::abs(a[2] - m0) < 4)
                for(int k = 0; k < nZB; k++)
                    if(a[1] >= zb[k] && a[1] < zb[k + 1])
                    {
                        colS[k][int(a[0]) / 4] += a[2] - m0;
                        colN[k][int(a[0]) / 4]++;
                    }
    }
    both("\n# (7) Heavy z residual w.r.t. the predicted line (event offset fixed on its first 30 mm), by pad column and\n"
         "#     height of the pad. [mm]   columns | z<135 | 135-165 | >165 mm\n");
    auto* gCol = new TGraph[nZB];
    for(int c = 0; c < NP / 4; c++)
    {
        std::string line = Form("   %3d-%3d |", 4 * c, 4 * c + 4);
        for(int k = 0; k < nZB; k++)
        {
            if(colN[k][c] > 500)
            {
                line += Form(" %+5.2f |", colS[k][c] / colN[k][c]);
                gCol[k].AddPoint(4 * c + 2, colS[k][c] / colN[k][c]);
            }
            else
                line += "   --  |";
        }
        both(line + "\n");
    }
    {
        auto* c = new TCanvas("c17d", "columns", 800, 500);
        gPad->DrawFrame(0, -0.6, 128, 2.0,
                        "Pesada: z medida - z predicha (fijada en los primeros 30 mm);columna de pad x;#Deltaz [mm]");
        const int col[nZB] {kAzure + 2, kGreen + 2, kRed + 1};
        auto* lg = new TLegend(0.14, 0.7, 0.55, 0.88);
        for(int k = 0; k < nZB; k++)
        {
            gCol[k].SetMarkerStyle(20 + k);
            gCol[k].SetMarkerColor(col[k]);
            gCol[k].SetLineColor(col[k]);
            gCol[k].Draw("PL");
            lg->AddEntry(&gCol[k], Form("altura del pad %.0f-%.0f mm", zb[k], std::min(zb[k + 1], 300.)), "pl");
        }
        lg->Draw();
        auto* z = new TLine(0, 0, 128, 0);
        z->SetLineStyle(2);
        z->Draw();
        c->SaveAs("./Outputs/step17_heavy_columns.png");
    }

    // ---------------------------------------------------------------- (8) run dependence of the heavy bias
    {
        std::map<int, std::vector<double>> up, dn;
        std::map<int, int> nEl;
        for(auto& e : evs)
        {
            if(e.heavy.size() < 10)
                continue;
            auto [cl, l] = LightDir(e, LightPoints(e, nullptr));
            V pr = PredHeavy(e, l);
            std::vector<V> p0;
            std::vector<double> w;
            for(auto& h : e.heavy)
            {
                p0.emplace_back(PadX(h.x), PadX(h.y), h.z);
                w.push_back(h.q);
            }
            auto [c0, u0] = FitLine(p0, &w);
            if(u0.X() < 0)
                u0 = -u0;
            ((pr.Z() > 0) ? up : dn)[e.run].push_back((u0 - pr).Z() * TMath::RadToDeg());
        }
        both("\n# (8) Heavy dZ per run [deg]: run | going up (N) | going down (N)\n");
        auto* gU = new TGraph;
        auto* gDn = new TGraph;
        std::vector<double> allU, allD;
        for(auto& [r, v] : up)
        {
            double mu = Median(v), md = Median(dn[r]);
            both(Form("   %3d | %+5.2f (%4zu) | %+5.2f (%4zu)\n", r, mu, v.size(), md, dn[r].size()));
            if(v.size() >= 100)
            {
                gU->AddPoint(r, mu);
                allU.push_back(mu);
            }
            if(dn[r].size() >= 100)
            {
                gDn->AddPoint(r, md);
                allD.push_back(md);
            }
        }
        auto rmsv = [](const std::vector<double>& a)
        {
            double s = 0, s2 = 0;
            for(double x : a)
            {
                s += x;
                s2 += x * x;
            }
            return std::sqrt(std::max(0., s2 / a.size() - s * s / a.size() / a.size()));
        };
        both(Form("  rms between runs (runs with >=100 heavies): up %.2f deg (%zu runs), down %.2f deg (%zu runs)\n", rmsv(allU),
                  allU.size(), rmsv(allD), allD.size()));
        auto* c = new TCanvas("c17e", "runs", 900, 450);
        gU->SetTitle("Sesgo de la pesada por run;run;mediana #Delta_{z} [#circ]");
        gU->SetMarkerStyle(20);
        gU->SetMarkerColor(kRed + 1);
        gU->SetMinimum(-0.5);
        gU->SetMaximum(2);
        gU->Draw("AP");
        gDn->SetMarkerStyle(24);
        gDn->SetMarkerColor(kAzure + 2);
        gDn->Draw("P");
        auto* lg = new TLegend(0.14, 0.75, 0.5, 0.88);
        lg->AddEntry(gU, "pesada hacia +Z", "p");
        lg->AddEntry(gDn, "pesada hacia -Z", "p");
        lg->Draw();
        c->SaveAs("./Outputs/step17_runs.png");
    }

    // ---------------------------------------------------------------- save maps
    {
        TFile fo("./Outputs/step17_time_offsets.root", "recreate");
        hMapH->Write();
        hMapL->Write();
        auto* hc = new TH2D("hMapComb", "combined offset (heavy+light, all runs) [mm];pad x;pad y", NP, 0, NP, NP, 0, NP);
        for(int i = 0; i < NP * NP; i++)
        {
            double wl = L.n[i] >= nMin ? 1 / std::pow(L.Err(i), 2) : 0, wh = H.n[i] >= nMin ? 1 / std::pow(H.Err(i), 2) : 0;
            if(wl + wh > 0)
                hc->SetBinContent(i % NP + 1, i / NP + 1, (wl * L.Mean(i) + wh * H.Mean(i)) / (wl + wh));
        }
        hc->Write();
    }

    // ---------------------------------------------------------------- figures
    // (a) maps
    {
        auto* c = new TCanvas("c17a", "maps", 1500, 700);
        c->Divide(2, 1);
        for(int k = 0; k < 2; k++)
        {
            c->cd(k + 1);
            gPad->SetRightMargin(0.15);
            auto* h = k ? hMapL : hMapH;
            h->SetMinimum(-1);
            h->SetMaximum(1);
            h->SetContour(99);
            h->Draw("colz");
            // AGET boundaries: draw the outline of each AGET region (every 2 columns)
            for(int x = 0; x <= NP; x += 2)
            {
                auto* ln = new TLine(x, 0, x, NP);
                ln->SetLineColorAlpha(kBlack, 0.15);
                ln->Draw();
            }
            for(int y = 0; y <= NP; y += 32)
            {
                auto* ln = new TLine(0, y, NP, y);
                ln->SetLineColorAlpha(kBlack, 0.5);
                ln->Draw();
            }
        }
        gStyle->SetPalette(kLightTemperature);
        c->SaveAs("./Outputs/step17_maps.png");
    }
    // (b) profiles and AGET comparisons
    {
        auto* c = new TCanvas("c17b", "profiles", 1500, 450);
        c->Divide(3, 1);
        c->cd(1);
        // light map profile along x for the rows covered by the heavy (y within beam rows)
        auto* pH = new TGraph;
        auto* pL = new TGraph;
        for(int x = 0; x < NP; x++)
        {
            double sh = 0, wh = 0, sl = 0, wl = 0;
            for(int y = 0; y < NP; y++)
            {
                int i = x + NP * y;
                if(H.n[i] >= nMin)
                {
                    sh += H.s[i];
                    wh += H.n[i];
                }
                if(H.n[i] >= nMin && L.n[i] >= nMin)
                {
                    sl += L.s[i];
                    wl += L.n[i];
                }
            }
            if(wh > 300)
                pH->AddPoint(x, sh / wh);
            if(wl > 300)
                pL->AddPoint(x + 0.3, sl / wl);
        }
        pH->SetTitle("#Deltaz medio por columna (filas de la pesada);pad x;#Deltaz [mm]");
        pH->SetMarkerStyle(20);
        pH->SetMarkerSize(0.6);
        pH->SetMarkerColor(kRed + 1);
        pH->SetLineColor(kRed + 1);
        pL->SetMarkerStyle(24);
        pL->SetMarkerSize(0.6);
        pL->SetMarkerColor(kAzure + 2);
        pL->SetLineColor(kAzure + 2);
        pH->SetMinimum(-1.2);
        pH->SetMaximum(1.2);
        pH->Draw("APL");
        pL->Draw("PL same");
        auto* lg = new TLegend(0.14, 0.75, 0.6, 0.88);
        lg->AddEntry(pH, "pesada (d el#acute{a}sticos)", "pl");
        lg->AddEntry(pL, "ligeras, mismos pads", "pl");
        lg->Draw();
        c->cd(2);
        auto* gA = new TGraphErrors;
        auto* gS = new TGraphErrors;
        for(int g = 0; g < nA; g++)
        {
            if(nH[g] > 2000 && nL[g] > 2000)
            {
                gA->AddPoint(mL[g], mH[g]);
                gA->SetPointError(gA->GetN() - 1, emL[g], emH[g]);
            }
            if(nL0[g] > 2000 && nL1[g] > 2000)
            {
                gS->AddPoint(mL0[g], mL1[g]);
                gS->SetPointError(gS->GetN() - 1, emL0[g], emL1[g]);
            }
        }
        gPad->DrawFrame(-0.8, -0.8, 0.8, 0.8, "#Deltaz por AGET;ligeras [mm];pesada (rojo) / ligeras runs impares (azul) [mm]");
        gS->SetMarkerStyle(24);
        gS->SetMarkerColor(kAzure + 2);
        gS->SetLineColor(kAzure + 2);
        gS->Draw("P");
        gA->SetMarkerStyle(20);
        gA->SetMarkerColor(kRed + 1);
        gA->SetLineColor(kRed + 1);
        gA->Draw("P");
        auto* d = new TLine(-0.8, -0.8, 0.8, 0.8);
        d->SetLineStyle(2);
        d->Draw();
        auto* lg2 = new TLegend(0.14, 0.75, 0.75, 0.88);
        lg2->AddEntry(gA, "pesada vs ligeras", "p");
        lg2->AddEntry(gS, "ligeras: runs pares (x) vs impares (y)", "p");
        lg2->Draw();
        c->cd(3);
        pQ.SetMarkerStyle(20);
        pQ.SetMarkerColor(kAzure + 2);
        pQ.SetTitle("Ligeras: #Deltaz frente a la carga del pad (time walk);q (altura de pico);#Deltaz [mm]");
        pQ.SetMinimum(-0.6);
        pQ.SetMaximum(0.6);
        pQ.Draw("P");
        c->SaveAs("./Outputs/step17_profiles.png");
    }
    // (c) effect
    {
        auto* c = new TCanvas("c17c", "effect", 1100, 450);
        c->Divide(2, 1);
        c->cd(1);
        gPad->DrawFrame(-180, -0.5, 180, 1.5,
                        "Pesada: #Deltaz direcci#acute{o}n medida - predicha;#phi_{ligera} [#circ];mediana #Delta [#circ]");
        gRaw->SetMarkerStyle(20);
        gRaw->SetMarkerColor(kGray + 2);
        gRaw->SetLineColor(kGray + 2);
        gCor->SetMarkerStyle(21);
        gCor->SetMarkerColor(kOrange + 7);
        gCor->SetLineColor(kOrange + 7);
        gRaw->Draw("PL");
        gCor->Draw("PL");
        auto* lg = new TLegend(0.14, 0.75, 0.7, 0.88);
        lg->AddEntry(gRaw, "sin corregir", "pl");
        lg->AddEntry(gCor, "corregida con el mapa de las ligeras", "pl");
        lg->Draw();
        auto* z = new TLine(-180, 0, 180, 0);
        z->SetLineStyle(2);
        z->Draw();
        c->cd(2);
        gPad->DrawFrame(-180, -80, 180, 60, "d el#acute{a}sticos: E_{x}(^{7}Li) frente a #phi;#phi_{ligera} [#circ];mediana E_{x} [keV]");
        const int col[3] {kGray + 2, kAzure + 2, kOrange + 7};
        auto* lg2 = new TLegend(0.14, 0.14, 0.7, 0.3);
        for(int k = 0; k < 3; k++)
        {
            gEx[k]->SetMarkerStyle(20 + k);
            gEx[k]->SetMarkerColor(col[k]);
            gEx[k]->SetLineColor(col[k]);
            gEx[k]->Draw("PL");
            lg2->AddEntry(gEx[k], k == 0 ? "#theta de ActRoot" : (k == 1 ? "ajuste propio" : "ajuste propio corregido"), "pl");
        }
        lg2->Draw();
        c->SaveAs("./Outputs/step17_effect.png");
    }
}
