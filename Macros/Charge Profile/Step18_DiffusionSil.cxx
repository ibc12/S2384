// =============================================================================
// Step18_DiffusionSil.cxx
// -----------------------------------------------------------------------------
// Check of Sec. 11.8 with the SILICON events: the transverse width estimator of
// Simulation/Macros/GetDiffusionParameters.cxx (and the r1 / r2 split of Step13) is
// applied to every light track of the preprocess tree, separately for
//   L1       (GATCONF == 8)
//   SilLat   (GATCONF == 1 || 2, lateral silicons)
//   SilFront (GATCONF == 4, front silicons)
// and per |eps| class. The diffusion is the same for all of them; only the drift range
// covered by each track changes. Two things are compared:
//   (a) the pol1 fit of <sigma^2> vs z_drift in [0, 250] mm (as GetDiffusionParameters):
//       slope and intercept per trigger and |eps| class;
//   (b) the ABSOLUTE width at a common drift window (95-125 mm, around the beam), which
//       does not need any lever arm, against the pad toy of Step13 for the different
//       true diffusions.
// Slices: 20 mm along s = (x - RP).u, >= 8 voxels, charge-weighted; z_drift = 110 + z_slice
// - z_RP; events with a slice outside [10, 246] removed; last 2 slices removed (all as in
// GetDiffusionParameters). Voxel z = (Z + fine part from GetZs()) * driftFactor.
//
// Usage: root -l -b -q 'Step18_DiffusionSil.cxx+(true)'   (filtered preprocess tree, default)
//        root -l -b -q 'Step18_DiffusionSil.cxx+(false)'  (non-filtered, as GetDiffusionParameters)
// Output: Outputs/step18_diffusion_sil[_nofilter].txt, Outputs/step18_diffusion_sil[_nofilter].png
// =============================================================================
#include "ActMergerData.h"
#include "ActModularData.h"
#include "ActTPCData.h"

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TMath.h"
#include "TProfile.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TTree.h"

#include <fstream>
#include <iostream>
#include <map>

#include "ChargeProfileUtils.h"

namespace S18
{
// same pad toy as Step13 (2D segment, 2 mm pads, threshold, saturation), returns measured sigma^2
double ToyRMS(TRandom3& rng, double sig, double lambda, double thr = 60, double sat = 3700)
{
    double a = rng.Uniform(0, TMath::Pi());
    double ux = std::cos(a), uy = std::sin(a);
    double x0 = rng.Uniform(0, 2), y0 = rng.Uniform(0, 2);
    std::map<std::pair<int, int>, double> pad;
    const double step = 0.1;
    auto erfI = [&](double lo, double hi, double m)
    { return 0.5 * (std::erf((hi - m) / (std::sqrt(2) * sig)) - std::erf((lo - m) / (std::sqrt(2) * sig))); };
    for(double s = -10; s < 10; s += step)
    {
        double px = x0 + s * ux, py = y0 + s * uy;
        int ix0 = (int)std::floor(px / 2), iy0 = (int)std::floor(py / 2);
        int nr = (int)std::ceil(5 * sig / 2) + 1;
        for(int ix = ix0 - nr; ix <= ix0 + nr; ix++)
        {
            double fx = erfI(2 * ix, 2 * ix + 2, px);
            if(fx < 1e-6)
                continue;
            for(int iy = iy0 - nr; iy <= iy0 + nr; iy++)
                pad[{ix, iy}] += lambda * step * fx * erfI(2 * iy, 2 * iy + 2, py);
        }
    }
    double sq = 0, sr2 = 0;
    for(auto& [k, q] : pad)
    {
        double cx = 2 * k.first + 1, cy = 2 * k.second + 1;
        if(std::abs((cx - x0) * ux + (cy - y0) * uy) > 8 || q < thr)
            continue;
        double qq = std::min(q, sat);
        double r = -(cx - x0) * uy + (cy - y0) * ux;
        sq += qq;
        sr2 += qq * r * r;
    }
    return sq > 0 ? sr2 / sq : -1;
}
double ToyMean(TRandom3& rng, double sig2, double lambda, int n = 600)
{
    double s = 0;
    int k = 0;
    for(int i = 0; i < n; i++)
    {
        double v = ToyRMS(rng, std::sqrt(sig2), lambda);
        if(v >= 0)
        {
            s += v;
            k++;
        }
    }
    return k ? s / k : -1;
}
} // namespace S18

void Step18_DiffusionSil(bool filtered = true, int skipFirst = 0)
{
    // skipFirst > 0: slices with s < skipFirst*20 mm (next to the RP / beam) are not used
    gStyle->SetOptStat(0);
    TString in = filtered ? "../../PostAnalysis/Outputs/tree_preprocess_F_7Li.root"
                          : "../../PostAnalysis/Outputs/tree_preprocess_7Li.root";
    TString tag = filtered ? "" : "_nofilter";
    if(skipFirst > 0)
        tag += Form("_skip%d", skipFirst);
    std::ofstream txt(Form("./Outputs/step18_diffusion_sil%s.txt", tag.Data()));
    auto both = [&](const std::string& s)
    {
        std::cout << s << std::flush;
        txt << s;
    };

    TFile fin(in);
    auto* t = (TTree*)fin.Get("PreProcessed_Tree");
    ActRoot::MergerData* m = nullptr;
    ActRoot::TPCData* tpc = nullptr;
    ActRoot::ModularData* mod = nullptr;
    t->SetBranchAddress("MergerData", &m);
    t->SetBranchAddress("TPCData", &tpc);
    t->SetBranchAddress("ModularData", &mod);

    // trigger classes x |eps| classes x variants (0: 3D r^2, 1: r1^2 horizontal, 2: r2^2)
    const int nT = 3, nC = 5, nV = 3;
    const char* tName[nT] {"L1", "SilLat", "SilFront"};
    const char* cName[nC] {"all", "eps 0-10", "eps 10-20", "eps 20-45", "eps 45-90"};
    const char* vName[nV] {"3D r^2", "r1^2", "r2^2"};
    TProfile* pr[nT][nC][nV];
    TProfile* prQ[nT][nC]; // charge per mm of slice vs z
    TH1D* hEps[nT];
    for(int a = 0; a < nT; a++)
    {
        hEps[a] = new TH1D(Form("hEps%d", a), "", 45, 0, 90);
        for(int c = 0; c < nC; c++)
        {
            prQ[a][c] = new TProfile(Form("prQ_%d_%d", a, c), "", 25, 0, 300);
            for(int v = 0; v < nV; v++)
                pr[a][c][v] = new TProfile(Form("pr_%d_%d_%d", a, c, v), "", 25, 0, 300);
        }
    }
    // window 95-125 mm: mean values (all slices, and only slices away from both track ends)
    const double wLo = 95, wHi = 125;
    double wS[nT][nC][nV + 1] {}, wN[nT][nC] {};
    long nEv[nT] {}, nKept[nT] {};

    const double ds = 20;
    const int nBins = 15;
    Long64_t nEntries = t->GetEntries();
    for(Long64_t i = 0; i < nEntries; i++)
    {
        t->GetEntry(i);
        int g = (int)mod->Get("GATCONF");
        int ty = g == 8 ? 0 : ((g == 1 || g == 2) ? 1 : (g == 4 ? 2 : -1));
        if(ty < 0 || m->fLightIdx < 0 || m->fLightIdx >= (int)tpc->fClusters.size())
            continue;
        if(ty == 0 && m->fLight.IsFilled())
            continue;
        nEv[ty]++;
        auto& cl = tpc->fClusters[m->fLightIdx];
        auto line = cl.GetLine();
        auto lp = line.GetPoint();
        auto ld = line.GetDirection();
        CP::XYZPoint p0(lp.X() * 2, lp.Y() * 2, lp.Z() * CP::kDriftFactor);
        CP::XYZVector u = CP::XYZVector(ld.X() * 2, ld.Y() * 2, ld.Z() * CP::kDriftFactor).Unit();
        CP::XYZPoint rp(m->fRP.X(), m->fRP.Y(), m->fRP.Z());
        if(!std::isfinite(u.X()) || !std::isfinite(u.Z()) || !std::isfinite(p0.X()))
            continue;
        double uxy = std::hypot(u.X(), u.Y());
        CP::XYZVector e1 = uxy > 1e-6 ? CP::XYZVector(-u.Y() / uxy, u.X() / uxy, 0) : CP::XYZVector(1, 0, 0);
        CP::XYZVector e2 = u.Cross(e1);
        double eps = std::asin(std::min(1.0, std::abs(u.Z()))) * TMath::RadToDeg();
        int cls = eps < 10 ? 1 : (eps < 20 ? 2 : (eps < 45 ? 3 : 4));
        // voxels in mm
        const auto& vox = cl.GetVoxels();
        std::vector<CP::XYZPoint> P;
        std::vector<double> Q;
        P.reserve(vox.size());
        for(auto& v : vox)
        {
            const auto& zs = v.GetZs();
            double f = 0;
            for(auto z : zs)
                f += z / 1e4;
            f = zs.empty() ? 0.5 : f / zs.size();
            auto pos = v.GetPosition();
            P.emplace_back((pos.X() + 0.5) * 2, (pos.Y() + 0.5) * 2, (pos.Z() + f) * CP::kDriftFactor);
            Q.push_back(v.GetCharge());
        }
        struct Sl
        {
            double z, s2[nV], qmm;
            int ib;
        };
        std::vector<Sl> sl;
        for(int ib = 0; ib < nBins; ib++)
        {
            double lo = ib * ds, hi = lo + ds;
            double sQ = 0, sR[nV] {}, sZ = 0;
            int n = 0;
            for(size_t j = 0; j < P.size(); j++)
            {
                double s = (P[j] - rp).Dot(u);
                if(s < lo || s >= hi)
                    continue;
                auto d = P[j] - p0;
                double par = d.Dot(u);
                double a1 = d.Dot(e1), a2 = d.Dot(e2);
                sQ += Q[j];
                sR[0] += Q[j] * (d.Mag2() - par * par);
                sR[1] += Q[j] * a1 * a1;
                sR[2] += Q[j] * a2 * a2;
                sZ += Q[j] * P[j].Z();
                n++;
            }
            if(n < 8 || sQ <= 0 || !std::isfinite(sR[0]))
                continue;
            Sl x;
            x.z = 110 + sZ / sQ - rp.Z();
            for(int v = 0; v < nV; v++)
                x.s2[v] = sR[v] / sQ;
            x.qmm = sQ / ds;
            x.ib = ib;
            sl.push_back(x);
        }
        bool okE = !sl.empty();
        for(auto& x : sl)
            if(x.z < 10 || x.z > 246)
                okE = false;
        if(!okE)
            continue;
        nKept[ty]++;
        hEps[ty]->Fill(eps);
        int nUse = (int)sl.size() - 2;
        for(int k = 0; k < nUse; k++)
        {
            if(sl[k].ib < skipFirst)
                continue;
            for(int c : {0, cls})
            {
                for(int v = 0; v < nV; v++)
                    pr[ty][c][v]->Fill(sl[k].z, sl[k].s2[v]);
                prQ[ty][c]->Fill(sl[k].z, sl[k].qmm);
                if(sl[k].z >= wLo && sl[k].z < wHi)
                {
                    for(int v = 0; v < nV; v++)
                        wS[ty][c][v] += sl[k].s2[v];
                    wS[ty][c][nV] += sl[k].qmm;
                    wN[ty][c]++;
                }
            }
        }
        if(i % 20000 == 0)
            std::cout << "\r entry " << i << " / " << nEntries << std::flush;
    }
    std::cout << "\n";

    both(Form("Step18: %s   skipFirst = %d (slices with s < %d mm not used)\n", in.Data(), skipFirst, 20 * skipFirst));
    for(int a = 0; a < nT; a++)
        both(Form("  %-9s events with light %7ld, kept (slices in [10,246]) %7ld, median |eps| %.1f deg\n", tName[a],
                  nEv[a], nKept[a], [&]{ double q = 0.5, x; if(hEps[a]->GetEntries() == 0) return 0.; hEps[a]->GetQuantiles(1, &x, &q); return x; }()));

    // ---------------------------------------------------------------- (a) fits
    both("\n(a) pol1 fit of <sigma^2> vs z_drift in [0,250] mm (GetDiffusionParameters estimator)\n");
    both("  trigger   class        variant   slices   z range(5-95%)    a [mm^2]          b [mm^2/mm]         D[um/sqrt(cm)]\n");
    double fa[nT][nC][nV], fb[nT][nC][nV];
    for(int a = 0; a < nT; a++)
        for(int c = 0; c < nC; c++)
            for(int v = 0; v < nV; v++)
            {
                auto* p = pr[a][c][v];
                fa[a][c][v] = fb[a][c][v] = NAN;
                if(p->GetEntries() < 200)
                    continue;
                // z range covered (from the profile entries)
                TH1D hz("hz", "", 25, 0, 300);
                for(int b = 1; b <= 25; b++)
                    hz.SetBinContent(b, p->GetBinEntries(b));
                double qs[2] {0.05, 0.95}, zr[2];
                hz.GetQuantiles(2, zr, qs);
                TF1 f("f", "pol1", 0, 250);
                p->Fit(&f, "QN0", "", 0, 250);
                fa[a][c][v] = f.GetParameter(0);
                fb[a][c][v] = f.GetParameter(1);
                both(Form("  %-9s %-11s  %-7s %8.0f   %4.0f-%4.0f mm   %6.3f +- %.3f   %8.5f +- %.5f   %5.0f\n", tName[a],
                          cName[c], vName[v], p->GetEntries(), zr[0], zr[1], f.GetParameter(0), f.GetParError(0),
                          f.GetParameter(1), f.GetParError(1),
                          f.GetParameter(1) > 0 ? 1e3 * std::sqrt(f.GetParameter(1) * 10.) : 0.));
            }

    // ---------------------------------------------------------------- (a2) same z window for everyone
    both("\n(a2) same pol1 fit restricted to the COMMON drift range 80-150 mm (r1^2 and 3D r^2)\n");
    both("  trigger   class         b(r1^2) [mm^2/mm]      b(3D r^2) [mm^2/mm]\n");
    double fb2[nT][nC];
    for(int a = 0; a < nT; a++)
        for(int c = 0; c < nC; c++)
        {
            fb2[a][c] = NAN;
            if(pr[a][c][1]->GetEntries() < 200)
                continue;
            TF1 f1("f1", "pol1", 80, 150), f0("f0", "pol1", 80, 150);
            pr[a][c][1]->Fit(&f1, "QN0", "", 80, 150);
            pr[a][c][0]->Fit(&f0, "QN0", "", 80, 150);
            fb2[a][c] = f1.GetParameter(1);
            both(Form("  %-9s %-11s   %8.5f +- %.5f     %8.5f +- %.5f\n", tName[a], cName[c], f1.GetParameter(1),
                      f1.GetParError(1), f0.GetParameter(1), f0.GetParError(1)));
        }
    both("\n  r1^2 profile (mean, entries) per 12 mm bin of z_drift\n  z     ");
    std::vector<std::pair<int, int>> sh {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 0}, {2, 0}};
    for(auto [a, c] : sh)
        both(Form(" %9s %-9s", tName[a], cName[c]));
    both("\n");
    for(int b = 1; b <= 25; b++)
    {
        both(Form("  %5.0f ", pr[0][0][1]->GetBinCenter(b)));
        for(auto [a, c] : sh)
            if(pr[a][c][1]->GetBinEntries(b) >= 50)
                both(Form("    %5.3f (%6.0f) ", pr[a][c][1]->GetBinContent(b), pr[a][c][1]->GetBinEntries(b)));
            else
                both("        -           ");
        both("\n");
    }

    // ---------------------------------------------------------------- (b) common window
    TRandom3 rng(18);
    both(Form("\n(b) absolute width in the common window z_drift = %.0f-%.0f mm (no lever arm needed)\n", wLo, wHi));
    both("  toy: same pad toy as Step13 (2 mm pads, thr 60, sat 3700) at the measured charge per mm and d = 110 mm\n");
    both("       true sigma_T^2:  A = 0.006 d (Step11/13)   B = 0.0036 d   C = 0.86 + 0.0036 d (GetDiffusionParameters as true)\n");
    both("  trigger   class        slices  q/mm   <3D r^2>  <r1^2>  <r2^2>  | toy r1^2:  A      B      C\n");
    const double d0 = 110;
    double toyA[nT][nC], toyB[nT][nC], toyC[nT][nC];
    for(int a = 0; a < nT; a++)
        for(int c = 0; c < nC; c++)
        {
            toyA[a][c] = toyB[a][c] = toyC[a][c] = NAN;
            if(wN[a][c] < 100)
                continue;
            double qmm = wS[a][c][nV] / wN[a][c];
            // the toy lambda is charge per mm of track; slices are charge per mm along s -> same
            toyA[a][c] = S18::ToyMean(rng, 0.006 * d0, qmm);
            toyB[a][c] = S18::ToyMean(rng, 0.0036 * d0, qmm);
            toyC[a][c] = S18::ToyMean(rng, 0.86 + 0.0036 * d0, qmm);
            both(Form("  %-9s %-11s %7.0f  %5.0f   %6.3f   %6.3f  %6.3f  |          %.3f  %.3f  %.3f\n", tName[a], cName[c],
                      wN[a][c], qmm, wS[a][c][0] / wN[a][c], wS[a][c][1] / wN[a][c], wS[a][c][2] / wN[a][c], toyA[a][c],
                      toyB[a][c], toyC[a][c]));
        }

    // ---------------------------------------------------------------- (c) joint scan through the toy
    // true sigma_T^2 = aT + bT d; the toy (pads, threshold, saturation) is run at the measured charge
    // per mm of each z bin, and compared with the r1^2 profile (bins with >= 200 slices in 40-220 mm,
    // 0.02 mm^2 added in quadrature as systematic). One extra free offset is NOT allowed: the toy has
    // to give the absolute width too.
    both("\n(c) chi2 scan: true sigma_T^2 = aT + bT d, toy at the measured q/mm of each z bin vs r1^2 profile\n");
    const std::vector<double> aGrid {0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.86};
    const std::vector<double> bGrid {0.0030, 0.0036, 0.0042, 0.0048, 0.0054, 0.0060, 0.0066};
    double chi[nT][7][7] {};
    int ndf[nT] {};
    for(int a = 0; a < nT; a++)
    {
        auto* p = pr[a][0][1];
        for(int b = 1; b <= p->GetNbinsX(); b++)
        {
            double z = p->GetBinCenter(b);
            if(p->GetBinEntries(b) < 200 || z < 40 || z > 220)
                continue;
            double qmm = prQ[a][0]->GetBinContent(b);
            double err2 = std::pow(p->GetBinError(b), 2) + 0.02 * 0.02;
            ndf[a]++;
            for(size_t ia = 0; ia < aGrid.size(); ia++)
                for(size_t ib = 0; ib < bGrid.size(); ib++)
                {
                    double pred = S18::ToyMean(rng, aGrid[ia] + bGrid[ib] * z, qmm, 300);
                    chi[a][ia][ib] += std::pow(p->GetBinContent(b) - pred, 2) / err2;
                }
        }
    }
    for(int a = 0; a <= nT; a++)
    {
        both(Form("  %s  (chi2/ndf, ndf = %d)\n      aT\\bT ", a < nT ? tName[a] : "ALL TRIGGERS",
                  a < nT ? ndf[a] : ndf[0] + ndf[1] + ndf[2]));
        for(double bb : bGrid)
            both(Form("  %7.4f", bb));
        both("\n");
        double best = 1e30, ba = 0, bb2 = 0;
        for(size_t ia = 0; ia < aGrid.size(); ia++)
        {
            both(Form("      %5.2f  ", aGrid[ia]));
            for(size_t ib = 0; ib < bGrid.size(); ib++)
            {
                double c2 = 0;
                int nd = 0;
                for(int k = 0; k < nT; k++)
                    if(a == nT || a == k)
                    {
                        c2 += chi[k][ia][ib];
                        nd += ndf[k];
                    }
                c2 /= std::max(1, nd);
                if(c2 < best)
                {
                    best = c2;
                    ba = aGrid[ia];
                    bb2 = bGrid[ib];
                }
                both(Form("  %7.1f", c2));
            }
            both("\n");
        }
        both(Form("      best: aT = %.2f mm^2, bT = %.4f mm^2/mm (chi2/ndf %.1f)\n", ba, bb2, best));
    }

    // ---------------------------------------------------------------- figure
    // bins with < 100 slices are not drawn
    auto clean = [](TProfile* p)
    {
        auto* q = (TProfile*)p->Clone();
        for(int b = 1; b <= q->GetNbinsX(); b++)
            if(q->GetBinEntries(b) < 100)
            {
                q->SetBinEntries(b, 0);
                q->SetBinContent(b, 0);
            }
        return q;
    };
    auto* c = new TCanvas("c18", "", 1400, 1000);
    c->Divide(2, 2);
    int col[nT] {kBlack, kRed + 1, kBlue + 1};
    // pad 1: replica (3D r^2), all eps, per trigger
    c->cd(1);
    gPad->SetGrid();
    gPad->SetLeftMargin(0.12);
    auto* fr = gPad->DrawFrame(0, 0, 260, 2.6, "Estimador de GetDiffusionParameters (r^{2} 3D);z_{drift} [mm];#LT#sigma^{2}#GT [mm^{2}]");
    fr->GetYaxis()->SetTitleOffset(1.2);
    auto* lg = new TLegend(0.14, 0.70, 0.70, 0.89);
    for(int a = 0; a < nT; a++)
    {
        auto* p = clean(pr[a][0][0]);
        p->SetLineColor(col[a]);
        p->SetMarkerColor(col[a]);
        p->SetMarkerStyle(20 + a);
        p->Draw("same");
        lg->AddEntry(p, Form("%s: %.2f + %.4f z", tName[a], fa[a][0][0], fb[a][0][0]), "p");
    }
    auto* fu = new TF1("fu18", "0.8596+0.003634*x", 0, 260);
    fu->SetLineColor(kOrange + 7);
    fu->SetLineWidth(2);
    fu->Draw("same");
    lg->AddEntry(fu, "GetDiffusionParameters: 0.86 + 0.0036 z", "l");
    lg->Draw();
    // pad 2: r1^2 per trigger, with toy for the combined best (aT, bT) and for (0.86, 0.0036)
    c->cd(2);
    gPad->SetGrid();
    gPad->SetLeftMargin(0.12);
    fr = gPad->DrawFrame(0, 0, 260, 2.6, "Componente horizontal r_{1}^{2} y toy de pads;z_{drift} [mm];#LT r_{1}^{2}#GT [mm^{2}]");
    fr->GetYaxis()->SetTitleOffset(1.2);
    auto* lg2 = new TLegend(0.14, 0.62, 0.80, 0.89);
    for(int a = 0; a < nT; a++)
    {
        auto* p = clean(pr[a][0][1]);
        p->SetLineColor(col[a]);
        p->SetMarkerColor(col[a]);
        p->SetMarkerStyle(20 + a);
        p->Draw("same");
        lg2->AddEntry(p, Form("%s: %.2f + %.4f z", tName[a], fa[a][0][1], fb[a][0][1]), "p");
        auto* gb = new TGraph();
        auto* gu = new TGraph();
        for(int b = 1; b <= p->GetNbinsX(); b++)
        {
            if(pr[a][0][1]->GetBinEntries(b) < 100)
                continue;
            double z = p->GetBinCenter(b), qmm = prQ[a][0]->GetBinContent(b);
            gb->SetPoint(gb->GetN(), z, S18::ToyMean(rng, 0.2 + 0.0048 * z, qmm, 400));
            gu->SetPoint(gu->GetN(), z, S18::ToyMean(rng, 0.86 + 0.0036 * z, qmm, 400));
        }
        gb->SetLineColor(col[a]);
        gb->SetLineWidth(2);
        gb->Draw("L same");
        gu->SetLineColor(col[a]);
        gu->SetLineStyle(2);
        gu->Draw("L same");
        if(a == 0)
        {
            lg2->AddEntry(gb, "toy, #sigma_{T}^{2} = 0.2 + 0.0048 d (cada trigger con su q/mm)", "l");
            lg2->AddEntry(gu, "toy, #sigma_{T}^{2} = 0.86 + 0.0036 d", "l");
        }
    }
    lg2->Draw();
    // pad 3: common window
    c->cd(3);
    gPad->SetGrid();
    gPad->SetLeftMargin(0.12);
    gPad->SetBottomMargin(0.16);
    std::vector<std::pair<int, int>> cases;
    for(int a = 0; a < nT; a++)
        for(int cc = 1; cc < nC; cc++)
            if(wN[a][cc] >= 100)
                cases.push_back({a, cc});
    int nc = cases.size();
    auto* hf = new TH1D("hf18", Form("r_{1}^{2} a z_{drift} = %.0f-%.0f mm: datos y toy;;#LT r_{1}^{2}#GT [mm^{2}]", wLo, wHi), nc, 0, nc);
    hf->SetMinimum(0);
    hf->SetMaximum(2.2);
    for(int k = 0; k < nc; k++)
        hf->GetXaxis()->SetBinLabel(k + 1, Form("%s %s", tName[cases[k].first], cName[cases[k].second] + 4));
    hf->GetXaxis()->SetLabelSize(0.045);
    hf->SetLineColor(0);
    hf->Draw();
    auto* gD = new TGraph();
    auto* gA = new TGraph();
    auto* gB = new TGraph();
    auto* gC = new TGraph();
    for(int k = 0; k < nc; k++)
    {
        int a = cases[k].first, cc = cases[k].second;
        if(wN[a][cc] < 100)
            continue;
        gD->SetPoint(gD->GetN(), k + 0.5, wS[a][cc][1] / wN[a][cc]);
        gA->SetPoint(gA->GetN(), k + 0.5, toyA[a][cc]);
        gB->SetPoint(gB->GetN(), k + 0.5, toyB[a][cc]);
        gC->SetPoint(gC->GetN(), k + 0.5, toyC[a][cc]);
    }
    gD->SetMarkerStyle(20);
    gD->SetMarkerSize(1.3);
    gA->SetMarkerStyle(25);
    gA->SetMarkerColor(kGreen + 2);
    gB->SetMarkerStyle(26);
    gB->SetMarkerColor(kMagenta + 1);
    gC->SetMarkerStyle(27);
    gC->SetMarkerColor(kOrange + 7);
    for(auto* g : {gA, gB, gC})
        g->SetMarkerSize(1.5);
    for(auto* g : {gD, gA, gB, gC})
        if(g->GetN() > 0)
            g->Draw("P same");
    auto* lg3 = new TLegend(0.14, 0.70, 0.62, 0.89);
    lg3->AddEntry(gD, "datos", "p");
    lg3->AddEntry(gA, "toy, #sigma_{T}^{2} = 0.006 d", "p");
    lg3->AddEntry(gB, "toy, #sigma_{T}^{2} = 0.0036 d", "p");
    lg3->AddEntry(gC, "toy, #sigma_{T}^{2} = 0.86 + 0.0036 d", "p");
    lg3->Draw();
    // pad 4: chi2/ndf map, all triggers together, with the best point of each trigger
    c->cd(4);
    gPad->SetRightMargin(0.14);
    gPad->SetLeftMargin(0.12);
    gPad->SetLogz();
    auto* hc = new TH2D("hc18", ";b_{T} [mm^{2}/mm];a_{T} [mm^{2}]", bGrid.size(),
                        bGrid.front() - 0.0003, bGrid.back() + 0.0003, aGrid.size(), -0.5, aGrid.size() - 0.5);
    for(size_t ia = 0; ia < aGrid.size(); ia++)
    {
        hc->GetYaxis()->SetBinLabel(ia + 1, Form("%.2f", aGrid[ia]));
        for(size_t ib = 0; ib < bGrid.size(); ib++)
        {
            double c2 = (chi[0][ia][ib] + chi[1][ia][ib] + chi[2][ia][ib]) / std::max(1, ndf[0] + ndf[1] + ndf[2]);
            hc->SetBinContent(ib + 1, ia + 1, c2);
        }
    }
    hc->SetMinimum(1);
    hc->GetYaxis()->SetLabelSize(0.05);
    hc->Draw("colz text");
    gStyle->SetPaintTextFormat(".0f");
    auto* lg4 = new TLegend(0.12, 0.905, 0.86, 0.995);
    lg4->SetNColumns(3);
    lg4->SetTextSize(0.03);
    for(int a = 0; a < nT; a++)
    {
        double best = 1e30;
        int ba = 0, bb = 0;
        for(size_t ia = 0; ia < aGrid.size(); ia++)
            for(size_t ib = 0; ib < bGrid.size(); ib++)
                if(chi[a][ia][ib] < best)
                {
                    best = chi[a][ia][ib];
                    ba = ia;
                    bb = ib;
                }
        auto* g = new TGraph();
        g->SetPoint(0, bGrid[bb], ba);
        g->SetMarkerStyle(29);
        g->SetMarkerSize(2.5);
        g->SetMarkerColor(col[a] == kBlack ? kWhite : col[a]);
        g->Draw("P same");
        lg4->AddEntry(g, Form("mejor %s: %.2f + %.4f d", tName[a], aGrid[ba], bGrid[bb]), "p");
    }
    lg4->SetFillColor(kWhite);
    // stars: white L1, red SilLat, blue SilFront (explained in the caption)
    c->SaveAs(Form("./Outputs/step18_diffusion_sil%s.png", tag.Data()));
}
