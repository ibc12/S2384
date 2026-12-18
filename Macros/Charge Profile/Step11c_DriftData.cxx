// =============================================================================
// Step11c_DriftData.cxx
// -----------------------------------------------------------------------------
// Why does the L1 PID depend on the SIGN of the inclination (Step 10: elastic d at
// 65-75 deg have u = 1.04 going to the cathode and 0.84 going to the pad plane)?
// Hypothesis (user): a track going to the cathode ends (Bragg peak) far from the pad
// plane -> longer drift -> more transverse diffusion (and maybe more attachment).
//
// Tests with the data (all on the fiducial region of Step 10):
//  T1  u (|eps| calibration of Step 10, RawTL axis) of the D-truth / P-truth vs the drift
//      distance of the track end dEnd, for both directions. If the drift distance is the
//      cause, both directions fall on ONE curve u(dEnd); if the cause is the direction
//      itself (arrival order of the charge at the GET shaper), the two sets are offset
//      at equal dEnd.
//      Linear model per |eps| bin:  u = a + b*s + c*(dz/100) + e*(lnX - <lnX>)
//      (s = +-1 sign, dz = dEnd - dVtx = signed vertical extent in mm). Drift-only predicts
//      b = 0; direction-only predicts c = 0. dz varies at fixed sign through the track
//      length, which gives the lever arm to separate b and c. NOTE: the saturation makes
//      the dependence strongly non-linear, so b and c are only indicative (not used in the
//      report); the conclusive tests are T2-T4.
//  T2  direct diffusion probe: charge-weighted transverse RMS wQ of the voxels around
//      the line, per third of the track, vs the drift distance of that third
//  T3  saturated voxels in the last third (Bragg peak) and charge fraction of the last
//      third, both directions
//  T4  elastic deuterons (D-truth): their energy is fixed by the kinematics (lab angle +
//      vertex), so the expected range R_exp (Ex(d,d) = 0) separates the two pieces of the
//      PID asymmetry:  d ln Q | E  (charge at the same true energy) and  d ln X | E  (length
//      at the same true energy), cathode minus pad plane. Compared with the toy (Step11b,
//      diffusion tuned to T2): full model, diffusion frozen at the vertex height, no
//      saturation. The residual data - toy vs the difference of mean drift distance of the
//      charge gives an upper limit to the electron attachment.
// Inputs : Outputs/step10.root (u, truth flags), Outputs/step11_lengths.root (Step11a),
//          Outputs/step2_fits_all.root (theta, rpx, TL), Outputs/step11b_toy.root (Step11b)
// Output : Outputs/step11c_*.png, step11c_summary.txt
// =============================================================================
#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMatrixD.h"
#include "TProfile.h"
#include "TStyle.h"
#include "TTree.h"
#include "TVectorD.h"

#include "ChargeProfileUtils.h"

#include <fstream>
#include <iostream>
#include <map>
#include <vector>

namespace S11c
{
struct E
{
    float eps, u, uS, X, dEnd, dVtx, wQ[3], dSeg[3], Q[3], qMax, Xmm, Lxy, Lz, Qtot;
    double theta {}, rpx {}, TL {}, sF {};
    int nV[3], nS[3];
    bool pT, dT, fid;
    int s; // +1 cathode, -1 pad plane
};
double Median(std::vector<double> v)
{
    if(v.empty())
        return 0;
    std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
    return v[v.size() / 2];
}
// robust mean (2.5 sigma clipping) and its error
std::pair<double, double> RMean(const std::vector<double>& v)
{
    if(v.size() < 5)
        return {0, 0};
    double mu = Median(v), s = 0;
    {
        std::vector<double> ad;
        for(double x : v)
            ad.push_back(std::abs(x - mu));
        s = 1.4826 * Median(ad);
    }
    double n = 0;
    for(int it = 0; it < 8; it++)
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
        mu = sx / sw;
        s = std::sqrt(std::max(sxx / sw - mu * mu, 1e-12)) / 0.9375;
        n = sw;
    }
    return {mu, s / std::sqrt(std::max(n, 1.))};
}
// weighted least squares with 2.5 sigma clipping; returns params and errors
void LinFit(const std::vector<std::vector<double>>& X, const std::vector<double>& y, std::vector<double>& p,
            std::vector<double>& ep, double& sres)
{
    int k = X.empty() ? 0 : X[0].size();
    std::vector<bool> use(y.size(), true);
    sres = 1;
    for(int it = 0; it < 6; it++)
    {
        TMatrixD A(k, k);
        TVectorD b(k);
        double n = 0;
        for(size_t i = 0; i < y.size(); i++)
        {
            if(!use[i])
                continue;
            n++;
            for(int a = 0; a < k; a++)
            {
                b[a] += X[i][a] * y[i];
                for(int c = 0; c < k; c++)
                    A(a, c) += X[i][a] * X[i][c];
            }
        }
        TMatrixD Ai = A;
        Ai.Invert();
        TVectorD sol = Ai * b;
        double ss = 0;
        n = 0;
        for(size_t i = 0; i < y.size(); i++)
        {
            double r = y[i];
            for(int a = 0; a < k; a++)
                r -= sol[a] * X[i][a];
            if(it == 0 || std::abs(r) < 2.5 * sres)
            {
                ss += r * r;
                n++;
            }
        }
        sres = std::sqrt(ss / std::max(n - k, 1.)) / (it == 0 ? 1 : 0.9375);
        for(size_t i = 0; i < y.size(); i++)
        {
            double r = y[i];
            for(int a = 0; a < k; a++)
                r -= sol[a] * X[i][a];
            use[i] = std::abs(r) < 2.5 * sres;
        }
        p.assign(k, 0);
        ep.assign(k, 0);
        for(int a = 0; a < k; a++)
        {
            p[a] = sol[a];
            ep[a] = sres * std::sqrt(Ai(a, a));
        }
    }
}
} // namespace S11c

void Step11c_DriftData()
{
    using namespace S11c;
    gStyle->SetOptStat(0);
    std::ofstream txt("./Outputs/step11c_summary.txt");
    auto both = [&](const TString& s)
    {
        std::cout << s;
        txt << s;
    };
    // ---- load
    std::map<std::pair<int, int>, E> m;
    {
        TFile f("./Outputs/step11_lengths.root");
        auto* t = f.Get<TTree>("L");
        int run, entry;
        float uz, rawTL, dEnd, dVtx, wQ[3], dSeg[3], Q[3], qMax, Xmm, Lxy, Lz, Qtot;
        int nV[3], nS[3];
        t->SetBranchAddress("run", &run);
        t->SetBranchAddress("entry", &entry);
        t->SetBranchAddress("uz", &uz);
        t->SetBranchAddress("rawTL", &rawTL);
        t->SetBranchAddress("dEnd", &dEnd);
        t->SetBranchAddress("dVtx", &dVtx);
        t->SetBranchAddress("wQ", wQ);
        t->SetBranchAddress("dSeg", dSeg);
        t->SetBranchAddress("Q", Q);
        t->SetBranchAddress("qMax", &qMax);
        t->SetBranchAddress("rawTLmm", &Xmm);
        t->SetBranchAddress("Lxy", &Lxy);
        t->SetBranchAddress("Lz", &Lz);
        t->SetBranchAddress("Qtot", &Qtot);
        t->SetBranchAddress("nV", nV);
        t->SetBranchAddress("nS", nS);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            E e {};
            e.s = uz >= 0 ? 1 : -1;
            e.X = rawTL;
            e.dEnd = dEnd;
            e.dVtx = dVtx;
            e.qMax = qMax;
            e.Xmm = Xmm;
            e.Lxy = Lxy;
            e.Lz = Lz;
            e.Qtot = Qtot;
            for(int k = 0; k < 3; k++)
            {
                e.wQ[k] = wQ[k];
                e.dSeg[k] = dSeg[k];
                e.Q[k] = Q[k];
                e.nV[k] = nV[k];
                e.nS[k] = nS[k];
            }
            m[{run, entry}] = e;
        }
    }
    {
        TFile f("./Outputs/step2_fits_all.root");
        auto* t = f.Get<TTree>("Fits");
        int run, entry;
        double th, rpx, TL, sF;
        t->SetBranchAddress("run", &run);
        t->SetBranchAddress("entry", &entry);
        t->SetBranchAddress("theta", &th);
        t->SetBranchAddress("rpx", &rpx);
        t->SetBranchAddress("TL", &TL);
        t->SetBranchAddress("sFirst", &sF);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            auto it = m.find({run, entry});
            if(it == m.end())
                continue;
            it->second.theta = th;
            it->second.rpx = rpx;
            it->second.TL = TL;
            it->second.sF = sF;
        }
    }
    std::vector<E> ev;
    {
        TFile f("./Outputs/step10.root");
        auto* t = f.Get<TTree>("U");
        int run, entry;
        float eps, uE, uS;
        bool pT, dT, fid;
        t->SetBranchAddress("run", &run);
        t->SetBranchAddress("entry", &entry);
        t->SetBranchAddress("eps", &eps);
        t->SetBranchAddress("uE_rawTL", &uE);
        t->SetBranchAddress("uS_rawTL", &uS);
        t->SetBranchAddress("pT", &pT);
        t->SetBranchAddress("dT", &dT);
        t->SetBranchAddress("fid", &fid);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            auto it = m.find({run, entry});
            if(it == m.end() || !fid)
                continue;
            E e = it->second;
            e.eps = eps;
            e.u = uE;
            e.uS = uS;
            e.pT = pT;
            e.dT = dT;
            e.fid = fid;
            ev.push_back(e);
        }
    }
    both(Form("Fiducial events with Step10 + Step11a info: %zu\n", ev.size()));

    // ---- T1: u vs direction and drift
    const std::vector<double> eb {0, 20, 40, 50, 55, 60, 65, 75};
    both("\n=== T1: u (|eps| calib., RawTL) by direction; fit u = a + b s + c dz/100 + e (lnX-<lnX>) ===\n");
    both(Form("%-10s %-3s %6s %15s %15s %6s | %16s %16s %16s | %14s %14s\n", "eps", "smp", "N", "u(+ cathode)",
              "u(- pad)", "dz+-", "b (sign)", "c (per 100 mm)", "e (lnX)", "c only + (fit)", "c only - (fit)"));
    TGraphErrors* gBp[2] {new TGraphErrors, new TGraphErrors};
    TGraphErrors* gCp[2] {new TGraphErrors, new TGraphErrors};
    TGraphErrors* gDu[2] {new TGraphErrors, new TGraphErrors}; // u(+) - u(-)
    for(size_t ib = 0; ib + 1 < eb.size(); ib++)
        for(int smp = 0; smp < 2; smp++) // 0 = D-truth, 1 = P-truth
        {
            std::vector<double> up, um, dzp, dzm;
            std::vector<std::vector<double>> X, Xp, Xm;
            std::vector<double> y, yp, ym;
            double mlx = 0;
            int nn = 0;
            for(auto& e : ev)
                if(e.eps >= eb[ib] && e.eps < eb[ib + 1] && (smp ? e.pT : e.dT) && e.u > -1.5 && e.u < 2.5)
                {
                    mlx += std::log(e.X);
                    nn++;
                }
            mlx /= std::max(nn, 1);
            for(auto& e : ev)
            {
                if(!(e.eps >= eb[ib] && e.eps < eb[ib + 1] && (smp ? e.pT : e.dT) && e.u > -1.5 && e.u < 2.5))
                    continue;
                double dz = (e.dEnd - e.dVtx) / 100.;
                (e.s > 0 ? up : um).push_back(e.u);
                (e.s > 0 ? dzp : dzm).push_back(dz * 100);
                X.push_back({1, (double)e.s, dz, std::log(e.X) - mlx});
                y.push_back(e.u);
                (e.s > 0 ? Xp : Xm).push_back({1, dz, std::log(e.X) - mlx});
                (e.s > 0 ? yp : ym).push_back(e.u);
            }
            auto [mp, emp] = RMean(up);
            auto [mm, emm] = RMean(um);
            std::vector<double> p, ep, pp, epp, pm, epm;
            double sr;
            bool okFit = y.size() > 30 && ib >= 2;
            if(okFit)
                LinFit(X, y, p, ep, sr);
            bool okP = yp.size() > 30 && ib >= 2, okM = ym.size() > 30 && ib >= 2;
            if(okP)
                LinFit(Xp, yp, pp, epp, sr);
            if(okM)
                LinFit(Xm, ym, pm, epm, sr);
            both(Form("%4.0f-%-5.0f %-3s %6zu %7.3f+-%.3f %7.3f+-%.3f %6.0f | %s | %s %s\n", eb[ib], eb[ib + 1],
                      smp ? "P" : "D", y.size(), mp, emp, mm, emm, Median(dzp) - Median(dzm),
                      okFit ? Form("%7.3f+-%.3f  %7.3f+-%.3f  %7.3f+-%.3f", p[1], ep[1], p[2], ep[2], p[3], ep[3])
                            : "                    (no lever arm)                  ",
                      okP ? Form("%6.3f+-%.3f", pp[1], epp[1]) : "      -      ",
                      okM ? Form("%6.3f+-%.3f", pm[1], epm[1]) : "      -      "));
            double ec = Median(std::vector<double>()) + 0.5 * (eb[ib] + eb[ib + 1]);
            int n = gDu[smp]->GetN();
            gDu[smp]->SetPoint(n, ec, mp - mm);
            gDu[smp]->SetPointError(n, 0, std::hypot(emp, emm));
            if(okFit)
            {
                n = gBp[smp]->GetN();
                gBp[smp]->SetPoint(n, ec, p[1]);
                gBp[smp]->SetPointError(n, 0, ep[1]);
                gCp[smp]->SetPoint(n, ec, p[2]);
                gCp[smp]->SetPointError(n, 0, ep[2]);
            }
        }

    // ---- T1 figure: u vs dEnd (profile) for each direction, 4 |eps| bins, D and P
    {
        TCanvas c("c1", "", 2200, 1000);
        c.Divide(4, 2, 0.002, 0.002);
        const double eLo[4] {40, 50, 60, 65}, eHi[4] {50, 60, 65, 75};
        for(int smp = 0; smp < 2; smp++)
            for(int j = 0; j < 4; j++)
            {
                c.cd(smp * 4 + j + 1);
                gPad->SetGridy();
                int nb = smp ? 7 : 14;
                auto* hp = new TProfile(Form("pp%d%d", smp, j), "", nb, 0, 266, "s");
                auto* hm = new TProfile(Form("pm%d%d", smp, j), "", nb, 0, 266, "s");
                for(auto& e : ev)
                    if(e.eps >= eLo[j] && e.eps < eHi[j] && (smp ? e.pT : e.dT) && e.u > -1.5 && e.u < 2.5)
                        (e.s > 0 ? hp : hm)->Fill(e.dEnd, e.u);
                auto* fr = gPad->DrawFrame(0, smp ? -0.6 : 0.4, 266, smp ? 0.6 : 1.4,
                                           Form("%s, #varepsilon %g-%g#circ;drift distance of the track end d_{end} "
                                                "(mm);u (|#varepsilon| calibration, RawTL)",
                                                smp ? "P-truth" : "D-truth (elastic d)", eLo[j], eHi[j]));
                fr->GetYaxis()->SetTitleOffset(1.3);
                auto toG = [](TProfile* h, int col, int mk)
                {
                    auto* g = new TGraphErrors();
                    for(int i = 1; i <= h->GetNbinsX(); i++)
                        if(h->GetBinEntries(i) >= 10)
                        {
                            int n = g->GetN();
                            g->SetPoint(n, h->GetBinCenter(i), h->GetBinContent(i));
                            g->SetPointError(n, 0, h->GetBinError(i) / std::sqrt(h->GetBinEntries(i)));
                        }
                    g->SetMarkerColor(col);
                    g->SetLineColor(col);
                    g->SetMarkerStyle(mk);
                    g->Draw("p same");
                    return g;
                };
                auto* g1 = toG(hp, kRed + 1, 20);
                auto* g2 = toG(hm, kBlue + 1, 21);
                auto* l = new TLine(118, smp ? -0.6 : 0.4, 118, smp ? 0.6 : 1.4);
                l->SetLineStyle(2);
                l->Draw();
                if(smp == 0 && j == 0)
                {
                    auto* lg = new TLegend(0.15, 0.73, 0.75, 0.89);
                    lg->SetBorderSize(0);
                    lg->SetFillStyle(0);
                    lg->AddEntry(g1, "towards the cathode (u_{z} > 0)", "p");
                    lg->AddEntry(g2, "towards the pad plane (u_{z} < 0)", "p");
                    lg->AddEntry(l, "vertex (beam) height", "l");
                    lg->Draw();
                }
            }
        c.SaveAs("./Outputs/step11c_u_vs_dEnd.png");
    }

    // ---- T2 / T3: transverse width, saturation and last-third charge
    both("\n=== T2/T3: last third of the track (Bragg peak), D-truth, by direction ===\n");
    both(Form("%-10s %18s %18s %16s %16s %16s %16s %14s %14s\n", "eps", "wQ3 + (mm)", "wQ3 - (mm)", "satFrac3 +",
              "satFrac3 -", "Q3/Q +", "Q3/Q -", "d3 + (mm)", "d3 - (mm)"));
    for(size_t ib = 0; ib + 1 < eb.size(); ib++)
    {
        std::vector<double> w[2], sf[2], q3[2], d3[2];
        for(auto& e : ev)
        {
            if(!(e.eps >= eb[ib] && e.eps < eb[ib + 1] && e.dT) || e.nV[2] < 1)
                continue;
            int j = e.s > 0 ? 0 : 1;
            w[j].push_back(e.wQ[2]);
            sf[j].push_back((double)e.nS[2] / e.nV[2]);
            q3[j].push_back(e.Q[2] / (e.Q[0] + e.Q[1] + e.Q[2]));
            d3[j].push_back(e.dSeg[2]);
        }
        auto mean = [](const std::vector<double>& v)
        {
            double s = 0, s2 = 0;
            for(double x : v)
            {
                s += x;
                s2 += x * x;
            }
            double n = std::max<double>(v.size(), 1), mu = s / n;
            return std::make_pair(mu, std::sqrt(std::max(s2 / n - mu * mu, 0.) / n));
        };
        auto W0 = RMean(w[0]), W1 = RMean(w[1]);
        auto S0 = mean(sf[0]), S1 = mean(sf[1]);
        auto Q0 = RMean(q3[0]), Q1 = RMean(q3[1]);
        both(Form("%4.0f-%-5.0f %8.3f+-%.3f %8.3f+-%.3f %7.4f+-%.4f %7.4f+-%.4f %7.4f+-%.4f %7.4f+-%.4f %14.0f %14.0f\n",
                  eb[ib], eb[ib + 1], W0.first, W0.second, W1.first, W1.second, S0.first, S0.second, S1.first,
                  S1.second, Q0.first, Q0.second, Q1.first, Q1.second, Median(d3[0]), Median(d3[1])));
    }
    // width vs drift distance of the segment: all thirds, D-truth, |eps| 30-75, by direction and third
    {
        TCanvas c("c2", "", 2200, 1000);
        c.Divide(3, 2, 0.002, 0.002);
        const double eLo[3] {30, 45, 60}, eHi[3] {45, 60, 75};
        both("\n=== T2b: wQ vs drift distance of the third (D-truth): linear slope (mm per 100 mm of drift) ===\n");
        for(int j = 0; j < 3; j++)
        {
            for(int row = 0; row < 2; row++)
            {
                c.cd(row * 3 + j + 1);
                gPad->SetGridy();
                auto* fr = gPad->DrawFrame(0, row ? 0.0 : 0.7, 266, row ? 0.35 : 1.5,
                                           Form("D-truth, #varepsilon %g-%g#circ;drift distance of the track third "
                                                "(mm);%s",
                                                eLo[j], eHi[j],
                                                row ? "fraction of saturated pads" : "transverse RMS w_{Q} (mm)"));
                fr->GetYaxis()->SetTitleOffset(1.3);
                auto* lg = new TLegend(0.14, 0.62, 0.7, 0.89);
                lg->SetBorderSize(0);
                lg->SetFillStyle(0);
                for(int s = 0; s < 2; s++)
                    for(int k = 0; k < 3; k++)
                    {
                        auto* h = new TProfile(Form("pw%d%d%d%d", j, row, s, k), "", 19, 0, 266);
                        for(auto& e : ev)
                            if(e.eps >= eLo[j] && e.eps < eHi[j] && e.dT && (e.s > 0) == (s == 0) && e.nV[k] > 0)
                                h->Fill(e.dSeg[k], row ? (double)e.nS[k] / e.nV[k] : e.wQ[k]);
                        auto* g = new TGraphErrors();
                        for(int i = 1; i <= h->GetNbinsX(); i++)
                            if(h->GetBinEntries(i) >= 20)
                            {
                                int n = g->GetN();
                                g->SetPoint(n, h->GetBinCenter(i), h->GetBinContent(i));
                                g->SetPointError(n, 0, h->GetBinError(i));
                            }
                        int col = s == 0 ? kRed + 1 : kBlue + 1;
                        g->SetMarkerColor(col);
                        g->SetLineColor(col);
                        g->SetMarkerStyle(k == 0 ? 24 : (k == 1 ? 25 : 20));
                        g->Draw("p same");
                        if(row == 0 && g->GetN() > 2)
                        {
                            TF1 f("f", "pol1", 0, 266);
                            g->Fit(&f, "QN");
                            both(Form("  eps %g-%g %s third %d: slope %.3f+-%.3f\n", eLo[j], eHi[j],
                                      s == 0 ? "+cathode" : "-padpl.", k + 1, 100 * f.GetParameter(1),
                                      100 * f.GetParError(1)));
                        }
                        lg->AddEntry(g, Form("%s, %s third", s == 0 ? "#rightarrow cathode" : "#rightarrow pad plane",
                                             k == 0 ? "first" : (k == 1 ? "middle" : "last (Bragg)")),
                                     "p");
                    }
                // expected transverse diffusion (Simulation fit) added in quadrature to a constant
                if(row == 0 && j == 0)
                    lg->Draw();
            }
        }
        c.SaveAs("./Outputs/step11c_width_saturation.png");
    }

    // ---- summary figure: u(+)-u(-) and fitted b, c vs eps
    {
        TCanvas c("c3", "", 1800, 650);
        c.Divide(3, 1);
        const char* tt[3] {"u(#rightarrow cathode) - u(#rightarrow pad plane);|#varepsilon| (deg);#Deltau",
                           "fit: sign term b;|#varepsilon| (deg);b",
                           "fit: drift term c (per 100 mm of #Deltaz);|#varepsilon| (deg);c"};
        TGraphErrors** G[3] {gDu, gBp, gCp};
        for(int i = 0; i < 3; i++)
        {
            c.cd(i + 1);
            gPad->SetGridy();
            gPad->DrawFrame(0, i == 0 ? -0.15 : -0.2, 75, i == 0 ? 0.35 : 0.3, tt[i]);
            for(int smp = 0; smp < 2; smp++)
            {
                G[i][smp]->SetMarkerStyle(smp ? 24 : 20);
                G[i][smp]->SetMarkerColor(smp ? kRed + 1 : kBlue + 1);
                G[i][smp]->SetLineColor(smp ? kRed + 1 : kBlue + 1);
                G[i][smp]->Draw("p same");
            }
            if(i == 0)
            {
                auto* lg = new TLegend(0.15, 0.72, 0.6, 0.88);
                lg->SetBorderSize(0);
                lg->AddEntry(G[0][0], "D-truth", "p");
                lg->AddEntry(G[0][1], "P-truth", "p");
                lg->Draw();
            }
        }
        c.SaveAs("./Outputs/step11c_sign_vs_drift.png");
    }

    // ---- T4: elastic deuterons at fixed TRUE energy (kinematics) + comparison with the toy
    {
        CP::ExCalculator exc("7Li", "d", "d", "2H");
        auto rExp = [&](double th, double rpx)
        {
            // range for which Ex(d,d) = 0 (bisection; Ex decreases with the range)
            double lo = 2, hi = 500, flo = exc.Ex(lo, th, rpx);
            for(int k = 0; k < 50; k++)
            {
                double mid = 0.5 * (lo + hi), fm = exc.Ex(mid, th, rpx);
                if((fm > 0) == (flo > 0))
                {
                    lo = mid;
                    flo = fm;
                }
                else
                    hi = mid;
            }
            return 0.5 * (lo + hi);
        };
        const std::vector<double> e4 {0, 10, 20, 30, 40, 50, 55, 60, 65, 75};
        const int n4 = e4.size() - 1;
        struct EL
        {
            double eps, R, lnQ, lnX, lnXr, lnLxy, lnLz, dMean, TL, sF;
            int s;
        };
        std::vector<EL> el;
        for(auto& e : ev)
        {
            if(!e.dT || e.theta <= 0)
                continue;
            double R = rExp(e.theta, e.rpx);
            if(R < 20 || R > 300 || e.TL / R < 0.6 || e.TL / R > 1.5)
                continue;
            double qs = e.Q[0] + e.Q[1] + e.Q[2];
            double dm = qs > 0 ? (e.Q[0] * e.dSeg[0] + e.Q[1] * e.dSeg[1] + e.Q[2] * e.dSeg[2]) / qs : 0;
            el.push_back({e.eps, R, std::log(e.Qtot), std::log(e.Xmm), std::log(e.X), std::log(std::max(e.Lxy, 1.f)),
                          std::log(std::max(e.Lz, 1.f)), dm, e.TL, e.sF, e.s});
        }
        both(Form("\n=== T4: elastic d (D-truth with R_exp from kinematics): %zu events ===\n", el.size()));
        both("Differences cathode (+) minus pad plane (-) at the same R_exp (trimmed means of the residuals\n"
             "w.r.t. a pol2 in ln R_exp fitted per eps bin to both directions):\n");
        both(Form("%-8s %16s %16s %16s %16s %16s %9s %14s\n", "eps", "dlnQ|E", "dlnX|E (RawTLmm)", "dlnRawTL|E",
                  "dlnLxy|E", "dlnLz|E", "dDmean", "TL-Rexp +/-"));
        auto trim = [](std::vector<double> v, double& er)
        {
            std::sort(v.begin(), v.end());
            int k = v.size(), nn = 0;
            double s = 0, s2 = 0;
            for(int j = k / 10; j < k - k / 10; j++)
            {
                s += v[j];
                s2 += v[j] * v[j];
                nn++;
            }
            double mu = nn ? s / nn : 0;
            er = nn ? 1.2 * std::sqrt(std::max(s2 / nn - mu * mu, 0.) / nn) : 0; // 1.2: trimmed-mean efficiency
            return mu;
        };
        // 0 lnQ, 1 lnX(mm), 2 lnRawTL, 3 lnLxy, 4 lnLz
        TGraphErrors* gD[5];
        for(auto& g : gD)
            g = new TGraphErrors();
        std::vector<double> dDm(n4), dQ(n4), edQ(n4), eC(n4);
        for(int ib = 0; ib < n4; ib++)
        {
            std::vector<const EL*> v;
            for(auto& x : el)
                if(x.eps >= e4[ib] && x.eps < e4[ib + 1])
                    v.push_back(&x);
            double dq[5], edq[5];
            for(int o = 0; o < 5; o++)
            {
                auto val = [&](const EL* x)
                {
                    return o == 0 ? x->lnQ : o == 1 ? x->lnX : o == 2 ? x->lnXr : o == 3 ? x->lnLxy : x->lnLz;
                };
                TGraph g;
                for(auto* x : v)
                    g.SetPoint(g.GetN(), std::log(x->R), val(x));
                TF1 f("f", "pol2");
                g.Fit(&f, "QN");
                std::vector<double> r[2];
                for(auto* x : v)
                    r[x->s > 0 ? 0 : 1].push_back(val(x) - f.Eval(std::log(x->R)));
                double e0, e1;
                double m0 = trim(r[0], e0), m1 = trim(r[1], e1);
                dq[o] = m0 - m1;
                edq[o] = std::hypot(e0, e1);
                if(o == 4 && e4[ib] < 10)
                {
                    dq[o] = 0;
                    edq[o] = 0;
                }
                int n = gD[o]->GetN();
                gD[o]->SetPoint(n, 0.5 * (e4[ib] + e4[ib + 1]), dq[o]);
                gD[o]->SetPointError(n, 0, edq[o]);
            }
            std::vector<double> dmv[2], tlr[2];
            for(auto* x : v)
            {
                dmv[x->s > 0 ? 0 : 1].push_back(x->dMean);
                tlr[x->s > 0 ? 0 : 1].push_back(x->TL - x->R);
            }
            double ee;
            dDm[ib] = trim(dmv[0], ee) - trim(dmv[1], ee);
            dQ[ib] = dq[0];
            edQ[ib] = edq[0];
            eC[ib] = 0.5 * (e4[ib] + e4[ib + 1]);
            both(Form("%3.0f-%-4.0f %7.4f+-%.4f %7.4f+-%.4f %7.4f+-%.4f %7.4f+-%.4f %7.4f+-%.4f %9.1f %6.2f/%6.2f\n",
                      e4[ib], e4[ib + 1], dq[0], edq[0], dq[1], edq[1], dq[2], edq[2], dq[3], edq[3], dq[4], edq[4],
                      dDm[ib], trim(tlr[0], ee), trim(tlr[1], ee)));
        }
        // toy curves
        TGraphErrors *tQ[4] {}, *tL[4] {};
        {
            TFile ft("./Outputs/step11b_toy.root");
            if(!ft.IsZombie())
                for(int md = 0; md < 4; md++)
                {
                    tQ[md] = (TGraphErrors*)ft.Get(Form("gDlnQ_d_M%d", md));
                    tL[md] = (TGraphErrors*)ft.Get(Form("gDlnL_d_M%d", md));
                }
        }
        if(tQ[0])
        {
            // attachment: data - toy(M0) = -k * dDmean  (k = attachment per mm, weighted fit through 0)
            double swx = 0, swxx = 0, chi = 0;
            for(int ib = 0; ib < n4; ib++)
            {
                double r = dQ[ib] - tQ[0]->Eval(eC[ib]);
                double w = 1. / (edQ[ib] * edQ[ib]);
                swx += w * dDm[ib] * r;
                swxx += w * dDm[ib] * dDm[ib];
            }
            double k = swx / swxx, ek = 1. / std::sqrt(swxx);
            for(int ib = 0; ib < n4; ib++)
            {
                double r = dQ[ib] - tQ[0]->Eval(eC[ib]) - k * dDm[ib];
                chi += r * r / (edQ[ib] * edQ[ib]);
            }
            double sc = std::sqrt(std::max(chi / (n4 - 1), 1.));
            both(Form("Attachment fit: d lnQ(data) - d lnQ(toy M0) = slope * dDmean: slope = %.2f +- %.2f (stat) "
                      "+- %.2f (scaled by sqrt(chi2/ndf) = %.1f) %% per 100 mm\n",
                      100 * 100 * k, 100 * 100 * ek, 100 * 100 * ek * sc, sc));
        }
        TCanvas c("c4", "", 1800, 700);
        c.Divide(2, 1);
        const int col[4] {kBlack, kGreen + 2, kAzure + 1, kOrange + 7};
        const char* mName[4] {"toy: full (diffusion #propto drift)", "toy: diffusion frozen at the vertex",
                              "toy: no saturation", "toy: no threshold"};
        for(int pnl = 0; pnl < 2; pnl++)
        {
            c.cd(pnl + 1);
            gPad->SetGridy();
            gPad->SetLeftMargin(0.14);
            auto* fr = gPad->DrawFrame(0, -0.04, 75, 0.12,
                                       pnl ? "elastic d, same true energy: length;|#varepsilon| (deg);ln X(+) - ln X(-)"
                                           : "elastic d, same true energy: charge;|#varepsilon| (deg);ln Q(+) - ln Q(-)");
            fr->GetYaxis()->SetTitleOffset(1.5);
            auto* lg = new TLegend(0.13, 0.62, 0.62, 0.89);
            lg->SetBorderSize(0);
            lg->SetFillStyle(0);
            for(int md : {0, 1, 2, 3})
            {
                auto* g = pnl ? tL[md] : tQ[md];
                if(!g || (pnl == 0 && md == 3) || (pnl == 1 && md == 2))
                    continue;
                g->SetLineColor(col[md]);
                g->SetMarkerColor(col[md]);
                g->SetMarkerStyle(24 + md);
                g->SetLineWidth(2);
                g->SetLineStyle(2);
                g->Draw("lp same");
                lg->AddEntry(g, mName[md], "lp");
            }
            auto* gd = pnl ? gD[1] : gD[0];
            gd->SetMarkerStyle(20);
            gd->SetMarkerSize(1.3);
            gd->SetMarkerColor(kRed + 1);
            gd->SetLineColor(kRed + 1);
            gd->Draw("p same");
            lg->AddEntry(gd, pnl ? "data: RawTL_{mm} (first #rightarrow last voxel)" : "data: Q_{tot}", "p");
            if(pnl)
            {
                for(int o : {3, 4})
                {
                    gD[o]->SetMarkerStyle(o == 3 ? 21 : 22);
                    gD[o]->SetMarkerColor(o == 3 ? kMagenta + 2 : kCyan + 2);
                    gD[o]->SetLineColor(o == 3 ? kMagenta + 2 : kCyan + 2);
                    gD[o]->Draw("p same");
                    lg->AddEntry(gD[o], o == 3 ? "data: extent in xy (pads only)" : "data: extent in z (times only)", "p");
                }
            }
            lg->Draw();
        }
        c.SaveAs("./Outputs/step11c_elastic_vs_toy.png");
    }
    both("Done: ./Outputs/step11c_*.png, step11c_summary.txt\n");
}
