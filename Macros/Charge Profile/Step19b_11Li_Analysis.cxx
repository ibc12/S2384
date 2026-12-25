// =============================================================================
// Step19b_11Li_Analysis.cxx  (part 1 of Step19: needs Outputs/step19_data.root)
// -----------------------------------------------------------------------------
// 11Li run, L1: calibration of the p/d/t classifier of Step14 (Sec. 12) on the 11Li
// elastic deuterons and its application to the PostAnalysis p / d / t cuts.
//   D-truth  : d cut, |Ex(d,d)| < 0.5 MeV, heavy angle compatible with elastic
//              (|dThEl - median| < 1.5 deg). Odd entries calibrate, even entries evaluate.
//   Calibration (per profile): gain G per run (|eps| < 30), f(signed eps), sigma_lnA and
//              c = median chi2n of the d hypothesis per signed-eps bin.
//   Classifiers: SHAPE (min chi2n), AMPL (min zA^2), COMB (min zA^2 + chi2n/c).
//   Final class (PC, COMB): fiducial RawTL >= 16.9, |zA| < 4 for p/d, classified t with
//              |zA_t| >= 5 -> Z = 2 branch (as Step14, Sec. 12.6).
// Output: Outputs/step19_summary.txt, step19_{calib,id,pid_classes,ex}.png
// Usage : root -l -b -q 'Step19b_11Li_Analysis.cxx+O'
// =============================================================================
#include "Step19_11Li.cxx"

#include "THStack.h"

void Step19b_11Li_Analysis()
{
    using namespace S19;
    gStyle->SetOptStat(0);
    std::ofstream txt("./Outputs/step19_summary.txt");
    auto both = [&](const std::string& s)
    {
        std::cout << s;
        txt << s;
    };
    struct Ev
    {
        int run {}, entry {}, truth {-1};
        bool cal {}, inP {}, inD {}, inT {}, okH {};
        double eps {}, seps {}, TL {}, rawTL {}, Qtot {}, theta {}, rpx {}, dThEl {}, ExDd {}, ExDp {}, ExDt {};
        Fits f;
    };
    std::vector<Ev> dat;
    {
        TFile fin("./Outputs/step19_data.root");
        auto* t = fin.Get<TTree>("D");
        Ev e;
        int okH;
        t->SetBranchAddress("run", &e.run);
        t->SetBranchAddress("entry", &e.entry);
        t->SetBranchAddress("inP", &e.inP);
        t->SetBranchAddress("inD", &e.inD);
        t->SetBranchAddress("inT", &e.inT);
        t->SetBranchAddress("okH", &okH);
        for(auto [n, v] : std::vector<std::pair<const char*, double*>> {
                {"eps", &e.eps},     {"seps", &e.seps}, {"TL", &e.TL},       {"rawTL", &e.rawTL}, {"Qtot", &e.Qtot},
                {"theta", &e.theta}, {"rpx", &e.rpx},   {"dThEl", &e.dThEl}, {"ExDd", &e.ExDd},   {"ExDp", &e.ExDp},
                {"ExDt", &e.ExDt}})
            t->SetBranchAddress(n, v);
        SetAddr(*t, e.f);
        for(Long64_t i = 0; i < t->GetEntries(); i++)
        {
            t->GetEntry(i);
            e.okH = okH;
            e.cal = e.entry % 2 == 1;
            dat.push_back(e);
        }
    }
    // ---------------------------------------------------- D-truth (elastic tag)
    double medT = 0;
    {
        std::vector<double> v;
        for(auto& e : dat)
            if(e.inD && e.okH && std::abs(e.ExDd) < 0.5)
                v.push_back(e.dThEl);
        medT = Median(v);
    }
    const double kTh = 1.5, kEx = 0.5;
    long nDT = 0;
    for(auto& e : dat)
        if(e.inD && e.okH && std::abs(e.ExDd) < kEx && std::abs(e.dThEl - medT) < kTh)
        {
            e.truth = 1;
            nDT++;
        }
    long nP = 0, nD = 0, nT = 0;
    for(auto& e : dat)
    {
        nP += e.inP;
        nD += e.inD;
        nT += e.inT;
    }
    both(Form("Step19: 11Li run, L1 (filtered). events fitted %zu ; PostAnalysis cuts: p %ld, d %ld, t %ld\n", dat.size(),
              nP, nD, nT));
    both(Form("D-truth: d cut, |Ex(d,d)| < %.1f MeV, |dThEl - %.2f| < %.1f deg -> %ld (odd entries calibrate, even evaluate)\n",
              kEx, medT, kTh, nDT));
    // side-band estimate of the non-elastic background inside the D-truth window: Ex(d,d) in [0.7, 1.7] (same width)
    {
        long sb = 0;
        for(auto& e : dat)
            if(e.inD && e.okH && e.ExDd > 0.7 && e.ExDd < 1.7 && std::abs(e.dThEl - medT) < kTh)
                sb++;
        both(Form("  background (Ex(d,d) side band 0.7-1.7 MeV, same heavy window): %ld (%.1f %% of the D-truth)\n", sb,
                  100. * sb / std::max(1L, nDT)));
    }

    // ---------------------------------------------------- calibration (copy of Step14)
    const std::vector<double> sb {-75, -70, -65, -60, -55, -50, -45, -30, -15, 0, 15, 30, 45, 50, 55, 60, 65, 70, 75};
    auto sbin = [&](double se)
    {
        for(size_t i = 0; i + 1 < sb.size(); i++)
            if(se >= sb[i] && se < sb[i + 1])
                return (int)i;
        return se < sb.front() ? 0 : (int)sb.size() - 2;
    };
    const int nSB = sb.size() - 1;
    struct Cal
    {
        double fE[nK][24] {}, sA[nK][24] {}, c[nK][24] {};
        int nb[nK][24] {};
        double G0[nK] {};
        std::map<int, double> Gk[nK];
    };
    Cal cal;
    for(int k = 0; k < nK; k++)
    {
        std::map<int, std::vector<double>> byRun;
        std::vector<double> all;
        for(auto& e : dat)
            if(e.cal && e.truth == 1 && e.eps < 30 && e.f.ok[k][1] && e.f.A[k][1] > 0)
            {
                byRun[e.run].push_back(e.f.A[k][1]);
                all.push_back(e.f.A[k][1]);
            }
        cal.G0[k] = Median(all);
        for(auto& [r, v] : byRun)
            cal.Gk[k][r] = v.size() >= 20 ? Median(v) : cal.G0[k];
        auto G = [&](const Ev& e)
        {
            auto it = cal.Gk[k].find(e.run);
            return it != cal.Gk[k].end() ? it->second : cal.G0[k];
        };
        for(int b = 0; b < nSB; b++)
        {
            std::vector<double> r, ch;
            for(auto& e : dat)
                if(e.cal && e.truth == 1 && sbin(e.seps) == b && e.f.ok[k][1] && e.f.A[k][1] > 0)
                {
                    r.push_back(std::log(e.f.A[k][1] / G(e)));
                    ch.push_back(e.f.chi2[k][1]);
                }
            cal.nb[k][b] = r.size();
            if(r.size() < 20) // too few: neighbour value filled below
            {
                cal.fE[k][b] = -1;
                continue;
            }
            cal.fE[k][b] = std::exp(Median(r));
            cal.sA[k][b] = std::max(0.03, RRms(r));
            cal.c[k][b] = std::max(1e-3, Median(ch));
        }
        // bins without calibration (|eps| > 70 with few d): take the closest calibrated bin with the same sign
        for(int b = 0; b < nSB; b++)
            if(cal.fE[k][b] < 0)
            {
                int bb = b;
                for(int d = 1; d < nSB; d++)
                {
                    int c1 = b < nSB / 2 ? b + d : b - d;
                    if(c1 >= 0 && c1 < nSB && cal.fE[k][c1] > 0)
                    {
                        bb = c1;
                        break;
                    }
                }
                cal.fE[k][b] = cal.fE[k][bb];
                cal.sA[k][b] = cal.sA[k][bb];
                cal.c[k][b] = cal.c[k][bb];
            }
    }
    auto Gexp = [&](const Ev& e, int k)
    {
        auto it = cal.Gk[k].find(e.run);
        return (it != cal.Gk[k].end() ? it->second : cal.G0[k]) * cal.fE[k][sbin(e.seps)];
    };
    auto classify = [&](const Ev& e, int k, int meth, double* zOut = nullptr)
    {
        int b = sbin(e.seps);
        double G = Gexp(e, k);
        int best = -1;
        double bs = 1e30;
        for(int h = 0; h < nH; h++)
        {
            if(e.f.chi2[k][h] < 0 || e.f.A[k][h] <= 0)
                continue;
            double z = std::log(e.f.A[k][h] / G) / cal.sA[k][b];
            if(zOut)
                zOut[h] = z;
            double s = meth == 0 ? e.f.chi2[k][h] : (meth == 1 ? z * z : z * z + e.f.chi2[k][h] / cal.c[k][b]);
            if(s < bs)
            {
                bs = s;
                best = h;
            }
        }
        return best;
    };
    {
        both("\nCalibration on the 11Li D-truth (odd entries)\n");
        for(int k = 0; k < nK; k++)
        {
            double gmin = 1e30, gmax = 0;
            for(auto& [r, g] : cal.Gk[k])
            {
                gmin = std::min(gmin, g);
                gmax = std::max(gmax, g);
            }
            both(Form("  %s: G (|eps|<30) = %.1f charge/MeV, per run %.1f - %.1f (%zu runs)\n", kN[k], cal.G0[k], gmin, gmax,
                      cal.Gk[k].size()));
            both("     signed eps bin   N_cal   f(eps)   sigma_lnA   c=median chi2n(d)\n");
            for(int b = 0; b < nSB; b++)
                both(Form("     %4.0f,%4.0f   %6d   %6.3f   %6.3f     %.4f\n", sb[b], sb[b + 1], cal.nb[k][b], cal.fE[k][b],
                          cal.sA[k][b], cal.c[k][b]));
        }
    }
    // ---------------------------------------------------- amplitude ratios (check of SRIM, as in Step14)
    {
        both("\nAmplitude check: median zA of the hypothesis of each cut (PC), all even entries, RawTL >= 16.9\n");
        both("   (0 = the SRIM amplitude ratio is right; Step14 7Li: A_p/A_d = 1.26, A_t/A_d = 0.89)\n");
        const char* cn[3] {"p cut", "d cut", "t cut"};
        for(int c = 0; c < 3; c++)
        {
            std::vector<double> z[nH], ar[nH];
            for(auto& e : dat)
            {
                if(e.cal || e.rawTL < 16.9)
                    continue;
                bool in = c == 0 ? e.inP : (c == 1 ? e.inD : e.inT);
                if(!in)
                    continue;
                double zz[3] {};
                if(classify(e, 1, 2, zz) < 0)
                    continue;
                for(int h = 0; h < nH; h++)
                    z[h].push_back(zz[h]);
                if(e.f.A[1][1] > 0)
                {
                    ar[0].push_back(e.f.A[1][0] / e.f.A[1][1]);
                    ar[2].push_back(e.f.A[1][2] / e.f.A[1][1]);
                }
            }
            both(Form("   %s (%zu): zA_p %+6.2f  zA_d %+6.2f  zA_t %+6.2f ; A_p/A_d %.3f, A_t/A_d %.3f\n", cn[c], z[0].size(),
                      Median(z[0]), Median(z[1]), Median(z[2]), Median(ar[0]), Median(ar[2])));
        }
    }
    // ---------------------------------------------------- D-truth classification
    const std::vector<double> eB {0, 15, 30, 45, 60, 75};
    const int nEB = eB.size() - 1;
    auto ebin = [&](double e)
    {
        for(int i = 0; i < nEB; i++)
            if(e >= eB[i] && e < eB[i + 1])
                return i;
        return -1;
    };
    const char* mN[3] {"SHAPE", "AMPL", "COMB"};
    double fracOK[nK][3][6] {};
    {
        both("\nD-truth, even entries (evaluation): fraction (%) classified p / d / t, per |eps|\n");
        both("   |eps|      N   ");
        for(int k = nK - 1; k >= 0; k--)
            for(int mt = 0; mt < 3; mt++)
                both(Form(" %s-%s(p/d/t)     ", kN[k], mN[mt]));
        both("\n");
        for(int ib = 0; ib <= nEB; ib++)
        {
            long n = 0;
            long c[nK][3][3] {};
            for(auto& e : dat)
            {
                if(e.cal || e.truth != 1)
                    continue;
                int b = ebin(e.eps);
                if(ib < nEB && b != ib)
                    continue;
                n++;
                for(int k = 0; k < nK; k++)
                    for(int mt = 0; mt < 3; mt++)
                    {
                        int cl = classify(e, k, mt);
                        if(cl >= 0)
                            c[k][mt][cl]++;
                    }
            }
            both(Form("   %-8s %6ld ", ib < nEB ? Form("%2.0f-%2.0f", eB[ib], eB[ib + 1]) : "all", n));
            for(int k = nK - 1; k >= 0; k--)
                for(int mt = 0; mt < 3; mt++)
                {
                    double N = std::max(1L, n);
                    fracOK[k][mt][ib] = 100. * c[k][mt][1] / N;
                    both(Form(" %5.1f/%5.1f/%5.1f  ", 100. * c[k][mt][0] / N, 100. * c[k][mt][1] / N, 100. * c[k][mt][2] / N));
                }
            both("\n");
        }
    }
    // ---------------------------------------------------- final class (PC, COMB) and cut composition
    const double kRawMin = 16.9, kZok = 4, kZ2 = 5;
    auto fin = [&](const Ev& e, double* zo = nullptr) // 0 p, 1 d, 2 t, 3 Z=2, -1 rejected
    {
        if(e.rawTL < kRawMin)
            return -1;
        double z[3] {};
        int c = classify(e, 1, 2, z);
        if(zo)
            for(int h = 0; h < 3; h++)
                zo[h] = z[h];
        if(c == 2)
            return std::abs(z[2]) < kZ2 ? 2 : 3;
        if(c >= 0 && std::abs(z[c]) >= kZok)
            return -1;
        return c;
    };
    // kinematic arbitration for the t class: an event on the 11Li(d,d) elastic line (Ex(d,d) with the range of the d
    // fit within +-0.5 MeV) AND with the narrow heavy-angle signature of elastics (|dThEl - median| < 1.5 deg) is a
    // deuteron. Real tritons cannot sit there: in the t hypothesis that line is Ex(10Li) ~ -1.9 MeV, below the 10Li
    // g.s. Not applied to p: the heavy angle does not separate elastic d from (d,p) in 11Li (width 1.4-1.6 deg for
    // the p cut, 0.6 for elastics, but the (d,p) heavy also peaks at 0).
    CP::ExCalculator exDarb("11Li", "d", "d", "2H");
    auto onEl = [&](const Ev& e)
    {
        if(!e.okH || std::abs(e.dThEl - medT) >= kTh || e.f.rh[1][1] <= 0)
            return false;
        return std::abs(exDarb.Ex(e.f.rh[1][1], e.theta, e.rpx)) < kEx;
    };
    auto fin2 = [&](const Ev& e)
    {
        int f = fin(e);
        if(f == 2 && onEl(e))
            return 1;
        return f;
    };
    const char* fN[5] {"p", "d", "t", "Z=2", "rejected"};
    {
        both("\nComposition of the PostAnalysis cuts with the final class (PC, COMB, RawTL >= 16.9, |zA| < 4, Z=2 if |zA_t| >= 5)\n");
        both("   all entries (the class does not use the cut). Fractions in %, of the events with RawTL >= 16.9\n");
        const char* cn[4] {"p cut", "d cut", "t cut", "no cut"};
        for(int c = 0; c < 4; c++)
        {
            both(Form("   %s\n     |eps|      N      p      d      t    Z=2  rejected\n", cn[c]));
            for(int ib = 0; ib <= nEB; ib++)
            {
                long n = 0, k[5] {};
                for(auto& e : dat)
                {
                    bool in = c == 0 ? e.inP : (c == 1 ? e.inD : (c == 2 ? e.inT : !(e.inP || e.inD || e.inT)));
                    if(!in || e.rawTL < kRawMin)
                        continue;
                    if(ib < nEB && ebin(e.eps) != ib)
                        continue;
                    n++;
                    int f = fin(e);
                    k[f < 0 ? 4 : f]++;
                }
                double N = std::max(1L, n);
                both(Form("     %-8s %6ld  %5.1f  %5.1f  %5.1f  %5.1f  %5.1f\n", ib < nEB ? Form("%2.0f-%2.0f", eB[ib], eB[ib + 1]) : "all",
                          n, 100. * k[0] / N, 100. * k[1] / N, 100. * k[2] / N, 100. * k[3] / N, 100. * k[4] / N));
            }
        }
        // events classified t (Z=1) outside the t cut, and short tracks
        long tIn = 0, tOutD = 0, tOutP = 0, tOut = 0, nShort = 0;
        for(auto& e : dat)
        {
            if(e.rawTL < kRawMin)
            {
                nShort++;
                continue;
            }
            if(fin(e) != 2)
                continue;
            if(e.inT)
                tIn++;
            else if(e.inD)
                tOutD++;
            else if(e.inP)
                tOutP++;
            else
                tOut++;
        }
        both(Form("   classified t (Z=1): inside t cut %ld, inside d cut %ld, inside p cut %ld, outside every cut %ld\n", tIn,
                  tOutD, tOutP, tOut));
        both(Form("   RawTL < %.1f (not classified, outside the validated region): %ld (%.1f %%)\n", kRawMin, nShort,
                  100. * nShort / dat.size()));
    }
    // ---------------------------------------------------- elastic deuterons outside every PostAnalysis cut
    {
        both("\nElastic d OUTSIDE every PostAnalysis cut (RawTL >= 16.9, |Ex(d,d)| < 0.5 with TL, heavy window) vs D-truth\n");
        both("     |eps|    N_out  N_Dtruth   med zA_d(out)  med zA_d(Dtr)  Q/E_d out/Dtr   final class of 'out' p/d/t/Z2/rej   after arbitration t\n");
        for(int ib = 0; ib <= nEB; ib++)
        {
            std::vector<double> zo, zd, qo, qd;
            long k[5] {}, kt2 = 0, n = 0;
            for(auto& e : dat)
            {
                if(e.rawTL < kRawMin || !e.okH || std::abs(e.ExDd) >= kEx || std::abs(e.dThEl - medT) >= kTh)
                    continue;
                if(ib < nEB && ebin(e.eps) != ib)
                    continue;
                double z[3] {};
                if(classify(e, 1, 2, z) < 0)
                    continue;
                double ed = exDarb.EVertex(e.TL);
                bool out = !(e.inP || e.inD || e.inT);
                if(out)
                {
                    n++;
                    zo.push_back(z[1]);
                    qo.push_back(e.Qtot / ed);
                    int f = fin(e);
                    k[f < 0 ? 4 : f]++;
                    kt2 += fin2(e) == 2;
                }
                else if(e.truth == 1)
                {
                    zd.push_back(z[1]);
                    qd.push_back(e.Qtot / ed);
                }
            }
            double N = std::max(1L, n);
            both(Form("     %-8s %6ld  %7zu      %+6.2f         %+6.2f          %.3f        %4.1f/%4.1f/%4.1f/%4.1f/%4.1f        %4.1f\n",
                      ib < nEB ? Form("%2.0f-%2.0f", eB[ib], eB[ib + 1]) : "all", n, zd.size(), Median(zo), Median(zd),
                      Median(qo) / std::max(1e-9, Median(qd)), 100. * k[0] / N, 100. * k[1] / N, 100. * k[2] / N, 100. * k[3] / N,
                      100. * k[4] / N, 100. * kt2 / N));
        }
        long t1 = 0, t2 = 0, t1in = 0, t2in = 0;
        for(auto& e : dat)
        {
            if(e.rawTL < kRawMin)
                continue;
            int a = fin(e), b = fin2(e);
            t1 += a == 2;
            t2 += b == 2;
            t1in += a == 2 && e.inT;
            t2in += b == 2 && e.inT;
        }
        both(Form("   class t (Z=1): profile only %ld (in t cut %ld) -> after the elastic arbitration %ld (in t cut %ld)\n", t1, t1in,
                  t2, t2in));
        // the class t after arbitration, inside / outside the t cut: amplitude pull, heavy-angle residual, RawTL
        for(int in = 1; in >= 0; in--)
        {
            std::vector<double> z, th, rl;
            for(auto& e : dat)
            {
                if(e.rawTL < kRawMin || fin2(e) != 2 || e.inT != (bool)in)
                    continue;
                double zz[3] {};
                classify(e, 1, 2, zz);
                z.push_back(zz[2]);
                rl.push_back(e.rawTL);
                if(e.okH)
                    th.push_back(e.dThEl);
            }
            both(Form("   class t %s the t cut: N %zu, median zA_t %+.2f (width %.2f), heavy dThEl median %+.2f width %.2f deg "
                      "(elastic d: 0.62), median RawTL %.0f mm\n",
                      in ? "inside " : "outside", z.size(), Median(z), RRms(z), Median(th), RRms(th), Median(rl)));
        }
        // D-truth (even): fraction ending as t before / after arbitration
        long n = 0, a = 0, b = 0;
        for(auto& e : dat)
            if(!e.cal && e.truth == 1 && e.rawTL >= kRawMin)
            {
                n++;
                a += fin(e) == 2;
                b += fin2(e) == 2;
            }
        both(Form("   D-truth (even, RawTL >= 16.9): final class t %.1f %% -> %.1f %% after arbitration\n", 100. * a / std::max(1L, n),
                  100. * b / std::max(1L, n)));
    }

    // ---------------------------------------------------- Ex with the own reaction
    // p -> 11Li(d,p)12Li, d -> 11Li(d,d)11Li, t -> 11Li(d,t)10Li ; range = R_half of the chosen hypothesis (PC)
    CP::ExCalculator exP("11Li", "d", "p", "1H"), exD("11Li", "d", "d", "2H"), exT("11Li", "d", "t", "3H");
    CP::ExCalculator* exH[3] {&exP, &exD, &exT};
    TH1D* hExCut[3];
    TH1D* hExCls[3];
    TH1D* hExClsOut[3];
    const char* reac[3] {"^{11}Li(d,p)^{12}Li", "^{11}Li(d,d)^{11}Li", "^{11}Li(d,t)^{10}Li"};
    const double xlo[3] {-4, -3, -4}, xhi[3] {8, 8, 8};
    for(int h = 0; h < 3; h++)
    {
        hExCut[h] = new TH1D(Form("hExCut%d", h), "", 120, xlo[h], xhi[h]);
        hExCls[h] = new TH1D(Form("hExCls%d", h), "", 120, xlo[h], xhi[h]);
        hExClsOut[h] = new TH1D(Form("hExClsOut%d", h), "", 120, xlo[h], xhi[h]);
    }
    for(auto& e : dat)
    {
        if(e.rawTL < kRawMin)
            continue;
        bool inC[3] {e.inP, e.inD, e.inT};
        double exTL[3] {e.ExDp, e.ExDd, e.ExDt};
        for(int h = 0; h < 3; h++)
            if(inC[h])
                hExCut[h]->Fill(exTL[h]);
        int f = fin2(e);
        if(f >= 0 && f < 3 && e.f.rh[1][f] > 0)
        {
            double ex = exH[f]->Ex(e.f.rh[1][f], e.theta, e.rpx);
            hExCls[f]->Fill(ex);
            if(!inC[f])
                hExClsOut[f]->Fill(ex);
        }
    }
    {
        both("\nEx spectra (RawTL >= 16.9): PostAnalysis cut (range TL) vs profile class after the elastic arbitration (range R_half of its fit)\n");
        for(int h = 0; h < 3; h++)
            both(Form("   %-22s cut: %7.0f  class: %7.0f  (of which outside the cut %6.0f)\n", reac[h], hExCut[h]->Integral(),
                      hExCls[h]->Integral(), hExClsOut[h]->Integral()));
    }

    // ---------------------------------------------------- total Ex spectra by species and contamination windows
    // Every L1 is reconstructed with the three reactions (range = TL, as PostAnalysis). Species from the profile
    // (PC, COMB, after the elastic arbitration): p, d on the elastic line (|Ex(d,d)| < 0.5 with TL and heavy window),
    // other d, t, Z = 2 + rejected, and RawTL < 16.9 (not classified).
    const int nS = 6;
    const char* sN[nS] {"p", "d elastico", "d no elastico", "t", "Z=2 / rechazado", "RawTL < 16.9"};
    auto species = [&](const Ev& e)
    {
        if(e.rawTL < kRawMin)
            return 5;
        int f = fin2(e);
        if(f == 0)
            return 0;
        if(f == 1)
            return (e.okH && std::abs(e.ExDd) < kEx && std::abs(e.dThEl - medT) < kTh) ? 1 : 2;
        if(f == 2)
            return 3;
        return 4;
    };
    const char* rN[3] {"(d,p)^{12}Li", "(d,d)^{11}Li", "(d,t)^{10}Li"};
    const char* rT[3] {"11Li(d,p)12Li", "11Li(d,d)11Li", "11Li(d,t)10Li"};
    TH1D* hTot[3][nS];
    TH1D* hCut[3][nS];
    std::vector<double> vEx[3][nS], vExCut[3][nS];
    for(int r = 0; r < 3; r++)
        for(int s = 0; s < nS; s++)
        {
            hTot[r][s] = new TH1D(Form("hTot%d_%d", r, s), "", 150, -6, 9);
            hCut[r][s] = new TH1D(Form("hCutS%d_%d", r, s), "", 150, -6, 9);
        }
    for(auto& e : dat)
    {
        int s = species(e);
        double ex[3] {e.ExDp, e.ExDd, e.ExDt};
        bool inC[3] {e.inP, e.inD, e.inT};
        for(int r = 0; r < 3; r++)
        {
            if(!std::isfinite(ex[r]))
                continue;
            hTot[r][s]->Fill(ex[r]);
            vEx[r][s].push_back(ex[r]);
            if(inC[r])
            {
                hCut[r][s]->Fill(ex[r]);
                vExCut[r][s].push_back(ex[r]);
            }
        }
    }
    auto pct = [](std::vector<double> v, double q) -> double
    {
        if(v.empty())
            return (double)NAN;
        std::sort(v.begin(), v.end());
        return v[std::min(v.size() - 1, (size_t)(q * v.size()))];
    };
    auto mode = [](TH1D* h) -> double { return h->GetEntries() > 0 ? h->GetBinCenter(h->GetMaximumBin()) : (double)NAN; };
    both("\nTotal Ex spectra: every L1 with each reaction (range TL). Per species: N, 2/10/50 % percentiles and mode [MeV]\n");
    for(int r = 0; r < 3; r++)
    {
        both(Form("  %s, ALL L1\n", rT[r]));
        for(int s = 0; s < nS; s++)
            both(Form("     %-16s N %7zu   p2 %+6.2f  p10 %+6.2f  p50 %+6.2f   mode %+6.2f\n", sN[s], vEx[r][s].size(),
                      pct(vEx[r][s], 0.02), pct(vEx[r][s], 0.10), pct(vEx[r][s], 0.5), mode(hTot[r][s])));
        both(Form("  %s, inside the PostAnalysis %s cut\n", rT[r], hN[r]));
        for(int s = 0; s < nS; s++)
            both(Form("     %-16s N %7zu   p2 %+6.2f  p10 %+6.2f  p50 %+6.2f   mode %+6.2f\n", sN[s], vExCut[r][s].size(),
                      pct(vExCut[r][s], 0.02), pct(vExCut[r][s], 0.10), pct(vExCut[r][s], 0.5), mode(hCut[r][s])));
    }
    // contamination per Ex window inside each cut (fraction of wrong species), RawTL >= 16.9
    {
        both("\nInside each PostAnalysis cut (RawTL >= 16.9): wrong-species fraction per 0.5 MeV of Ex\n");
        for(int r = 0; r < 3; r++)
        {
            both(Form("  %s cut %s:  Ex-bin   N   right%%   d_el%%  d_other%%  p%%  t%%  Z2/rej%%\n", hN[r], rT[r]));
            for(double a = -3; a < 8; a += 0.5)
            {
                double n = 0, k[nS] {};
                for(int s = 0; s < 5; s++)
                    for(double x : vExCut[r][s])
                        if(x >= a && x < a + 0.5)
                        {
                            n++;
                            k[s]++;
                        }
                if(n < 20)
                    continue;
                double right = r == 0 ? k[0] : (r == 1 ? k[1] + k[2] : k[3]);
                both(Form("     %+5.1f %+5.1f %6.0f   %5.1f   %5.1f   %5.1f   %5.1f %5.1f   %5.1f\n", a, a + 0.5, n, 100 * right / n,
                          100 * k[1] / n, 100 * k[2] / n, 100 * k[0] / n, 100 * k[3] / n, 100 * k[4] / n));
            }
        }
    }
    // heavy-angle width of the elastic image vs the p-cut 4.1 MeV peak (is the (d,p) 4.1 MeV peak elastic d?)
    {
        std::vector<double> a, b, c2, e2;
        for(auto& e : dat)
        {
            if(!e.okH || e.rawTL < kRawMin)
                continue;
            if(e.truth == 1)
            {
                a.push_back(e.dThEl);
                e2.push_back(e.ExDp);
            }
            if(e.inP && e.ExDp > 3.8 && e.ExDp < 4.4)
                b.push_back(e.dThEl);
            if(e.inP && e.ExDp > 0 && e.ExDp < 3)
                c2.push_back(e.dThEl);
        }
        both(Form("\nElastic image in (d,p): D-truth reconstructed as (d,p): Ex mode region median %+.2f MeV, width (16-84) %.2f MeV\n",
                  Median(e2), RRms(e2)));
        both(Form("  heavy-angle residual (median / half 16-84): D-truth %+.2f / %.2f deg ; p cut 3.8-4.4 MeV %+.2f / %.2f ; p cut 0-3 MeV %+.2f / %.2f\n",
                  Median(a), RRms(a), Median(b), RRms(b), Median(c2), RRms(c2)));
    }
    // amplitude of the p-cut 4 MeV peak (elastic image region) vs the p-cut continuum vs elastic d
    {
        std::vector<double> zpk, zco, zdk, zdd;
        for(auto& e : dat)
        {
            if(e.rawTL < kRawMin)
                continue;
            double z[3] {};
            if(classify(e, 1, 2, z) < 0)
                continue;
            if(e.inP && e.ExDp > 3.8 && e.ExDp < 4.4)
            {
                zpk.push_back(z[0]);
                zdk.push_back(z[1]);
            }
            if(e.inP && e.ExDp > 0 && e.ExDp < 3)
                zco.push_back(z[0]);
            if(!e.cal && e.truth == 1)
                zdd.push_back(z[1]);
        }
        both(Form("  amplitude pull zA_p (median / width): p cut 3.8-4.4 MeV %+.2f / %.2f (zA_d %+.2f / %.2f) ; p cut 0-3 MeV %+.2f / %.2f ; "
                  "D-truth zA_d %+.2f / %.2f\n",
                  Median(zpk), RRms(zpk), Median(zdk), RRms(zdk), Median(zco), RRms(zco), Median(zdd), RRms(zdd)));
    }
    // figure: total spectra stacked by species (log), and inside the cut
    {
        int sc[nS] {kRed + 1, kBlue + 1, kAzure + 8, kGreen + 2, kMagenta + 1, kGray + 1};
        auto* c = new TCanvas("c19t", "", 1500, 900);
        c->Divide(3, 2);
        for(int row = 0; row < 2; row++)
            for(int r = 0; r < 3; r++)
            {
                c->cd(row * 3 + r + 1);
                gPad->SetLogy();
                gPad->SetGrid();
                auto* hs = new THStack(Form("hs%d_%d", row, r),
                                       Form("%s %s;E_{x} [MeV];cuentas / 100 keV", rN[r], row == 0 ? "todos los L1" : Form("dentro del corte %s", hN[r])));
                auto* lg = new TLegend(0.12, 0.58, 0.42, 0.89);
                lg->SetFillStyle(0);
                lg->SetBorderSize(0);
                for(int s = nS - 1; s >= 0; s--)
                {
                    auto* h = row == 0 ? hTot[r][s] : hCut[r][s];
                    h->SetFillColor(sc[s]);
                    h->SetLineColor(sc[s]);
                    hs->Add(h);
                }
                for(int s = 0; s < nS; s++)
                    lg->AddEntry(row == 0 ? hTot[r][s] : hCut[r][s], sN[s], "f");
                hs->SetMinimum(0.8);
                hs->Draw("hist");
                if(row == 0 && r == 0) // legend only in the first pad, top left (empty region of the (d,p) spectrum)
                    lg->Draw();
            }
        c->SaveAs("./Outputs/step19_ex_total.png");
    }

    // ==================================================== figures
    int col[4] {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1};
    // F1: calibration f(eps) and sigma_lnA, and D-truth fraction vs |eps|
    {
        auto* c = new TCanvas("c19a", "", 1500, 480);
        c->Divide(3, 1);
        c->cd(1);
        gPad->SetGrid();
        auto* fr = gPad->DrawFrame(-75, 0.3, 75, 1.3, "^{11}Li: f(#varepsilon) (d, A_{d}/G);#varepsilon con signo [deg];f(#varepsilon)");
        (void)fr;
        auto* lg = new TLegend(0.15, 0.15, 0.5, 0.3);
        for(int k = 0; k < nK; k++)
        {
            auto* g = new TGraph();
            for(int b = 0; b < nSB; b++)
                if(cal.nb[k][b] >= 20)
                    g->SetPoint(g->GetN(), 0.5 * (sb[b] + sb[b + 1]), cal.fE[k][b]);
            g->SetMarkerStyle(20 + 4 * k);
            g->SetMarkerColor(k ? kBlack : kGray + 1);
            g->SetLineColor(k ? kBlack : kGray + 1);
            g->Draw("PL same");
            lg->AddEntry(g, k ? "columna de pad" : "ActRoot", "pl");
        }
        lg->Draw();
        c->cd(2);
        gPad->SetGrid();
        gPad->DrawFrame(-75, 0, 75, 0.25, "^{11}Li: #sigma_{lnA} de los d;#varepsilon con signo [deg];#sigma_{lnA}");
        for(int k = 0; k < nK; k++)
        {
            auto* g = new TGraph();
            for(int b = 0; b < nSB; b++)
                if(cal.nb[k][b] >= 20)
                    g->SetPoint(g->GetN(), 0.5 * (sb[b] + sb[b + 1]), cal.sA[k][b]);
            g->SetMarkerStyle(20 + 4 * k);
            g->SetMarkerColor(k ? kBlack : kGray + 1);
            g->SetLineColor(k ? kBlack : kGray + 1);
            g->Draw("PL same");
        }
        auto* l1 = new TLine(-75, std::log(1.26) / 2.3, 75, std::log(1.26) / 2.3);
        (void)l1;
        c->cd(3);
        gPad->SetGrid();
        gPad->DrawFrame(0, 0, 75, 105, "^{11}Li: d elasticos bien identificados;|#varepsilon| [deg];%");
        auto* lg3 = new TLegend(0.15, 0.15, 0.6, 0.38);
        for(int k = 0; k < nK; k++)
            for(int mt = 0; mt < 3; mt++)
            {
                auto* g = new TGraph();
                for(int ib = 0; ib < nEB; ib++)
                    g->SetPoint(g->GetN(), 0.5 * (eB[ib] + eB[ib + 1]), fracOK[k][mt][ib]);
                g->SetMarkerStyle(20 + mt);
                g->SetLineStyle(k ? 1 : 2);
                int cc = mt == 0 ? kOrange + 7 : (mt == 1 ? kCyan + 2 : kBlack);
                g->SetMarkerColor(cc);
                g->SetLineColor(cc);
                g->Draw("PL same");
                lg3->AddEntry(g, Form("%s, %s", mN[mt], k ? "columna de pad" : "ActRoot"), "pl");
            }
        lg3->Draw();
        c->SaveAs("./Outputs/step19_calib.png");
    }
    // F2: PID plane by final class + zA_t distribution
    {
        auto* c = new TCanvas("c19b", "", 1500, 900);
        c->Divide(3, 2);
        TH2D* h[5];
        for(int f = 0; f < 5; f++)
            h[f] = new TH2D(Form("hPID19_%d", f), Form("clase %s;RawTL [mm];Q_{total}", fN[f]), 120, 0, 120, 150, 0, 3e5);
        TH1D* hz[3];
        const char* cn[3] {"corte p", "corte d", "corte t"};
        for(int i = 0; i < 3; i++)
            hz[i] = new TH1D(Form("hzt19_%d", i), "", 100, -15, 35);
        for(auto& e : dat)
        {
            double z[3] {};
            int f = fin(e, z);
            f = f == 2 && onEl(e) ? 1 : f;
            if(e.rawTL >= kRawMin)
                h[f < 0 ? 4 : f]->Fill(e.rawTL, e.Qtot);
            if(e.rawTL >= kRawMin && classify(e, 1, 2) >= 0)
            {
                if(e.inP)
                    hz[0]->Fill(z[2]);
                if(e.inD)
                    hz[1]->Fill(z[2]);
                if(e.inT)
                    hz[2]->Fill(z[2]);
            }
        }
        // PostAnalysis cuts
        std::vector<TCutG*> cuts;
        for(auto n : {"p", "d", "t"})
        {
            TFile f(Form("../../PostAnalysis/Cuts/pid_%s_l1_11Li.root", n));
            if(auto* g = f.Get<TCutG>("CUTG"))
            {
                auto* gg = (TCutG*)g->Clone(Form("cut19_%s", n));
                gg->SetLineColor(kBlack);
                gg->SetLineWidth(1);
                cuts.push_back(gg);
            }
        }
        for(int f = 0; f < 5; f++)
        {
            c->cd(f + 1);
            gPad->SetLogz();
            gPad->SetRightMargin(0.12);
            h[f]->Draw("colz");
            for(auto* g : cuts)
                g->Draw("same");
        }
        c->cd(6);
        gPad->SetLogy();
        gPad->SetGrid();
        hz[1]->SetTitle("pull de amplitud de la hipotesis t;z_{A,t} = ln(A_{t}/G)/#sigma_{lnA};eventos");
        auto* lg = new TLegend(0.55, 0.7, 0.89, 0.89);
        for(int i = 0; i < 3; i++)
        {
            hz[i]->SetLineColor(col[i]);
            hz[i]->SetLineWidth(2);
            hz[i]->Draw(i ? "hist same" : "hist");
            lg->AddEntry(hz[i], cn[i], "l");
        }
        hz[1]->Draw("hist same");
        lg->Draw();
        c->SaveAs("./Outputs/step19_pid_classes.png");
    }
    // F3: Ex spectra, cut vs class
    {
        auto* c = new TCanvas("c19c", "", 1500, 480);
        c->Divide(3, 1);
        for(int h = 0; h < 3; h++)
        {
            c->cd(h + 1);
            gPad->SetGrid();
            if(h == 1)
                gPad->SetLogy();
            hExCut[h]->SetTitle(Form("%s;E_{x} [MeV];cuentas / 100 keV", reac[h]));
            hExCut[h]->SetLineColor(kBlack);
            hExCut[h]->SetLineWidth(2);
            hExCls[h]->SetLineColor(col[h]);
            hExCls[h]->SetLineWidth(2);
            hExClsOut[h]->SetLineColor(col[h]);
            hExClsOut[h]->SetFillColorAlpha(col[h], 0.3);
            hExCut[h]->SetMaximum(1.25 * std::max(hExCut[h]->GetMaximum(), hExCls[h]->GetMaximum()));
            hExCut[h]->Draw("hist");
            hExCls[h]->Draw("hist same");
            hExClsOut[h]->Draw("hist same");
            auto* lg = new TLegend(0.45, 0.72, 0.89, 0.89);
            lg->AddEntry(hExCut[h], "corte de PostAnalysis (rango TL)", "l");
            lg->AddEntry(hExCls[h], Form("clase %s del perfil (R_{1/2})", hN[h]), "l");
            lg->AddEntry(hExClsOut[h], "  ... fuera del corte", "f");
            lg->Draw();
        }
        c->SaveAs("./Outputs/step19_ex.png");
    }
}
