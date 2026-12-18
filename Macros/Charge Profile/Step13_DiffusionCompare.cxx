// =============================================================================
// Step13_DiffusionCompare.cxx
// -----------------------------------------------------------------------------
// Why does the transverse diffusion of Step11 (sigma_T^2 = 0.006 d, D_T ~ 245 um/sqrt(cm),
// no constant) differ from Simulation/Macros/GetDiffusionParameters.cxx
// (sigma^2 = 0.8596 + 0.003634 d)?
//
// Part A (data, all L1 events of the filtered skim): the estimator of
//   GetDiffusionParameters is reproduced step by step and then changed one ingredient
//   at a time:
//     V0  replica: 20 mm slices along s = (x - RP).u, >= 8 voxels, charge-weighted mean of
//         r^2 = 3D distance^2 to the fitted line (mm, fine z), zDrift = 110 + zSlice - zRP,
//         events with any slice outside [10, 246] removed, last 2 slices removed,
//         TProfile of sigma^2 vs z (25 bins 0-300), pol1 fit in [0, 250]
//     V1  only the HORIZONTAL transverse component r1 = (x - p0).e1,
//         e1 = (-u_y, u_x, 0)/|u_xy|  (pure pad-plane coordinate = what diffusion moves)
//     V2  only the other transverse component r2 = (x - p0).e2, e2 = u x e1
//         (r^2 = r1^2 + r2^2; r2 mixes xy and z = peak time of the pad)
//     V0..V2 are also given per |eps| class.
//     V3  V1 with the drift measured from the pad plane of each run (zPad(run), Step11a)
//
// Part B (toy, pads only): what does the measured charge-weighted RMS give for a known
//   true sigma_T^2 = gB d ? A 20 mm straight segment with random xy orientation and offset,
//   2D Gaussian spread sigma_T, 2x2 mm pads, threshold 60 and saturation 3700 on the pad
//   amplitude, linear charge density lambda (plateau ~ mid track, Bragg ~ end of track).
//   Fitting measured sigma^2 vs d gives the APPARENT slope/intercept for the true gB.
// Output: Outputs/step13_diffusion.txt, Outputs/step13_diffusion.png
// =============================================================================
#include "ActMergerData.h"

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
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
#include <sstream>

#include "ChargeProfileUtils.h"

namespace S13
{
// measured RMS of a straight segment for true sigma (toy, part B)
double ToyRMS(TRandom3& rng, double sig, double lambda, double thr = 60, double sat = 3700, bool doSat = true)
{
    double a = rng.Uniform(0, TMath::Pi());
    double ux = std::cos(a), uy = std::sin(a);
    double x0 = rng.Uniform(0, 2), y0 = rng.Uniform(0, 2);
    // deposits along 20 mm, step 0.1 mm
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
            {
                double fy = erfI(2 * iy, 2 * iy + 2, py);
                pad[{ix, iy}] += lambda * step * fx * fy;
            }
        }
    }
    // only the central 16 mm of the segment (avoid end effects): pads whose centre projects there
    double sq = 0, sr2 = 0;
    for(auto& [k, q] : pad)
    {
        double cx = 2 * k.first + 1, cy = 2 * k.second + 1;
        double par = (cx - x0) * ux + (cy - y0) * uy;
        if(std::abs(par) > 8)
            continue;
        if(q < thr)
            continue;
        double qq = doSat ? std::min(q, sat) : q;
        double r = -(cx - x0) * uy + (cy - y0) * ux;
        sq += qq;
        sr2 += qq * r * r;
    }
    return sq > 0 ? sr2 / sq : -1; // sigma^2
}
} // namespace S13

void Step13_DiffusionCompare(bool unfiltered = false)
{
    // unfiltered = true: same Part A on the NON-filtered skim (Step0_SkimL1(false)), text output only
    gStyle->SetOptStat(0);
    std::map<int, double> zPad;
    {
        std::ifstream f("../L1PID/Outputs/zDrift_cut_perRun.dat");
        std::string line;
        while(std::getline(f, line))
        {
            if(line.empty() || line[0] == '#')
                continue;
            std::istringstream is(line);
            int r;
            double ms, ss, me, se;
            if(is >> r >> ms >> ss >> me >> se)
                zPad[r] = ms;
        }
    }
    std::ofstream txt(unfiltered ? "./Outputs/step13_diffusion_nofilter.txt" : "./Outputs/step13_diffusion.txt");
    auto both = [&](const std::string& s)
    {
        std::cout << s;
        txt << s;
    };

    // ------------------------------------------------------------ part A: data
    TFile fin(unfiltered ? "./Outputs/L1_skim_7Li.root" : CP::kSkimFile);
    auto* t = (TTree*)fin.Get("L1");
    ActRoot::MergerData* m = nullptr;
    std::vector<float>*vx = 0, *vy = 0, *vz = 0, *vzf = 0, *vq = 0, *lp = 0, *ld = 0;
    std::vector<bool>* vs = 0;
    t->SetBranchAddress("MergerData", &m);
    t->SetBranchAddress("vx", &vx);
    t->SetBranchAddress("vy", &vy);
    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("vzf", &vzf);
    t->SetBranchAddress("vq", &vq);
    t->SetBranchAddress("vsat", &vs);
    t->SetBranchAddress("linePoint", &lp);
    t->SetBranchAddress("lineDir", &ld);

    const int nV = 4;  // V0 3D, V1 r1 (xy), V2 r2, V3 r1 with zPad
    const int nC = 4;  // all, eps 0-20, 20-45, 45-90
    const double cE[nC + 1] {0, 20, 45, 90};
    const char* vName[nV] {"V0 replica (3D r^{2})", "V1 horizontal r_{1}^{2} only", "V2 other component r_{2}^{2}",
                           "V3 r_{1}^{2}, drift from pad plane"};
    TProfile* pr[nV][nC];
    TH2D* h2[nV];
    for(int v = 0; v < nV; v++)
    {
        h2[v] = new TH2D(Form("h2_%d", v), "", 25, 0, 300, 500, 0, 25);
        for(int c = 0; c < nC; c++)
            pr[v][c] = new TProfile(Form("pr_%d_%d", v, c), "", 25, 0, 300);
    }
    // r2 split by slice saturation, and per-slice voxel count
    const double sMin = 0, sMax = 300, ds = 20;
    const int nBins = 15;
    long nEv = 0, nEvKept = 0;
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        if(vx->size() < 3)
            continue;
        nEv++;
        CP::XYZPoint p0(lp->at(0) * 2, lp->at(1) * 2, lp->at(2) * CP::kDriftFactor);
        CP::XYZVector u = CP::XYZVector(ld->at(0) * 2, ld->at(1) * 2, ld->at(2) * CP::kDriftFactor).Unit();
        CP::XYZPoint rp(m->fRP.X(), m->fRP.Y(), m->fRP.Z());
        if(!std::isfinite(u.X()) || !std::isfinite(u.Y()) || !std::isfinite(u.Z()) || !std::isfinite(p0.X()))
            continue;
        double uxy = std::hypot(u.X(), u.Y());
        CP::XYZVector e1 = uxy > 1e-6 ? CP::XYZVector(-u.Y() / uxy, u.X() / uxy, 0) : CP::XYZVector(1, 0, 0);
        CP::XYZVector e2 = u.Cross(e1);
        double eps = std::asin(std::min(1.0, std::abs(u.Z()))) * TMath::RadToDeg();
        // NOTE: as in GetDiffusionParameters, u is NOT oriented: s = (x-RP).u may be negative
        // for half of the events -> those voxels fall outside [0,300) and are lost. Replicated.
        struct Sl
        {
            double z, s2[nV];
        };
        std::vector<Sl> sl;
        for(int ib = 0; ib < nBins; ib++)
        {
            double lo = sMin + ib * ds, hi = lo + ds;
            double sQ = 0, sR[3] {}, sZ = 0;
            int n = 0;
            for(size_t j = 0; j < vx->size(); j++)
            {
                CP::XYZPoint p(((*vx)[j] + 0.5) * 2, ((*vy)[j] + 0.5) * 2, ((*vz)[j] + (*vzf)[j]) * CP::kDriftFactor);
                double s = (p - rp).Dot(u);
                if(s < lo || s >= hi)
                    continue;
                double q = (*vq)[j];
                auto d = p - p0;
                double par = d.Dot(u);
                double r2 = d.Mag2() - par * par;
                double a1 = d.Dot(e1), a2 = d.Dot(e2);
                sQ += q;
                sR[0] += q * r2;
                sR[1] += q * a1 * a1;
                sR[2] += q * a2 * a2;
                sZ += q * p.Z();
                n++;
            }
            if(n < 8 || sQ <= 0 || !std::isfinite(sR[0]))
                continue;
            Sl x;
            x.z = 110 + sZ / sQ - rp.Z();
            x.s2[0] = sR[0] / sQ;
            x.s2[1] = sR[1] / sQ;
            x.s2[2] = sR[2] / sQ;
            x.s2[3] = x.s2[1];
            sl.push_back(x);
        }
        bool okE = true;
        for(auto& x : sl)
            if(x.z < 10 || x.z > 246)
                okE = false;
        if(!okE || sl.empty())
            continue;
        nEvKept++;
        auto it = zPad.find(m->fRun);
        double zp = it != zPad.end() ? it->second : -8.8;
        int nUse = (int)sl.size() - 2;
        for(int k = 0; k < nUse; k++)
        {
            int cls = eps < 20 ? 1 : (eps < 45 ? 2 : 3);
            for(int v = 0; v < nV; v++)
            {
                double z = v == 3 ? sl[k].z - zp : sl[k].z;
                h2[v]->Fill(z, sl[k].s2[v]);
                pr[v][0]->Fill(z, sl[k].s2[v]);
                pr[v][cls]->Fill(z, sl[k].s2[v]);
            }
        }
    }
    both(Form(unfiltered ? "Part A: data, L1 skim (NOT filtered). events %ld, kept (slices in [10,246]) %ld\n" : "Part A: data, L1 skim (filtered). events %ld, kept (slices in [10,246]) %ld\n", nEv, nEvKept));
    both("  fit sigma^2 = a + b z, pol1 on the TProfile in [0, 250] mm (as GetDiffusionParameters)\n");
    both("  variant                          class        a [mm^2]        b [mm^2/mm]      D [um/sqrt(cm)]\n");
    const char* cName[nC] {"all", "eps 0-20", "eps 20-45", "eps 45-90"};
    double fitA[nV][nC], fitB[nV][nC];
    for(int v = 0; v < nV; v++)
        for(int c = 0; c < nC; c++)
        {
            TF1 f("f", "pol1", 0, 250);
            pr[v][c]->Fit(&f, "QN0", "", 0, 250);
            fitA[v][c] = f.GetParameter(0);
            fitB[v][c] = f.GetParameter(1);
            both(Form("  %-32s %-10s %6.3f +- %.3f   %.5f +- %.5f   %5.0f\n", vName[v], cName[c], f.GetParameter(0),
                      f.GetParError(0), f.GetParameter(1), f.GetParError(1),
                      1e3 * std::sqrt(std::max(0., f.GetParameter(1))) * std::sqrt(10.)));
        }

    if(unfiltered)
        return;
    // ------------------------------------------------------------ part B: toy
    TRandom3 rng(13);
    both("\nPart B: pad toy. measured charge-weighted sigma^2 for true sigma_T^2 = gB d (gA = 0)\n");
    both("  lambda = pad-amplitude units per mm of track; plateau ~ mid track, Bragg ~ last third (saturates)\n");
    const std::vector<double> dV {10, 30, 50, 75, 100, 125, 150, 175, 200, 225, 250};
    struct Cfg
    {
        double gB, lam;
        bool sat;
        double thr;
        const char* name;
    };
    std::vector<Cfg> cfgs {{0.006, 800, true, 60, "gB=0.006, plateau (800/mm)"},
                           {0.006, 3000, true, 60, "gB=0.006, Bragg (3000/mm)"},
                           {0.006, 3000, false, 60, "gB=0.006, Bragg, no saturation"},
                           {0.006, 800, false, 0, "gB=0.006, plateau, no thr, no sat (pads only)"},
                           {0.0036, 800, true, 60, "gB=0.0036, plateau"},
                           {0.0036, 3000, true, 60, "gB=0.0036, Bragg"}};
    std::vector<TGraph*> gT;
    for(auto& cf : cfgs)
    {
        auto* g = new TGraph();
        for(double d : dV)
        {
            double sig = std::sqrt(cf.gB * d);
            double s = 0;
            int n = 0;
            for(int i = 0; i < 400; i++)
            {
                double v = S13::ToyRMS(rng, sig, cf.lam, cf.thr, 3700, cf.sat);
                if(v >= 0)
                {
                    s += v;
                    n++;
                }
            }
            g->SetPoint(g->GetN(), d, s / n);
        }
        TF1 f("ft", "pol1", 0, 250);
        g->Fit(&f, "QN0", "", 0, 250);
        both(Form("  %-48s apparent: a = %.3f mm^2, b = %.5f mm^2/mm (true %.4f, ratio %.2f); sigma^2 at 20/120/240 mm: "
                  "%.2f %.2f %.2f (true %.2f %.2f %.2f)\n",
                  cf.name, f.GetParameter(0), f.GetParameter(1), cf.gB, f.GetParameter(1) / cf.gB, g->Eval(20),
                  g->Eval(120), g->Eval(240), cf.gB * 20, cf.gB * 120, cf.gB * 240));
        gT.push_back(g);
    }

    // ------------------------------------------------------------ figure
    auto* c = new TCanvas("c13", "", 1500, 500);
    c->Divide(3, 1);
    c->cd(1);
    gPad->SetGrid();
    gPad->SetLeftMargin(0.13);
    auto* fr = gPad->DrawFrame(0, 0, 300, 3.0, "data, all L1: replica of GetDiffusionParameters;z_{drift} = 110 + #Deltaz [mm];#LT#sigma^{2}#GT [mm^{2}]");
    fr->GetYaxis()->SetTitleOffset(1.3);
    int col[nV] {kBlack, kBlue + 1, kRed + 1, kGreen + 2};
    auto* lg = new TLegend(0.15, 0.66, 0.88, 0.89);
    for(int v = 0; v < 3; v++)
    {
        pr[v][0]->SetLineColor(col[v]);
        pr[v][0]->SetMarkerColor(col[v]);
        pr[v][0]->SetMarkerStyle(20 + v);
        pr[v][0]->Draw("same");
        auto* f = new TF1(Form("fl%d", v), "pol1", 0, 250);
        f->SetParameters(fitA[v][0], fitB[v][0]);
        f->SetLineColor(col[v]);
        f->SetLineStyle(2);
        f->Draw("same");
        lg->AddEntry(pr[v][0], Form("%s: %.2f + %.4f z", vName[v], fitA[v][0], fitB[v][0]), "p");
    }
    auto* fu = new TF1("fuser", "0.8596+0.003634*x", 0, 300);
    fu->SetLineColor(kOrange + 7);
    fu->SetNpx(200);
    fu->SetLineStyle(1);
    fu->SetLineWidth(2);
    fu->Draw("same");
    lg->AddEntry(fu, "GetDiffusionParameters: 0.86 + 0.0036 z", "l");
    lg->Draw();
    c->cd(2);
    gPad->SetGrid();
    gPad->SetLeftMargin(0.13);
    fr = gPad->DrawFrame(0, 0, 300, 3.0, "data: per |#varepsilon| class;z_{drift} [mm];#LT#sigma^{2}#GT [mm^{2}]");
    fr->GetYaxis()->SetTitleOffset(1.3);
    auto* lg2 = new TLegend(0.15, 0.62, 0.88, 0.89);
    int cc[nC] {0, kBlue + 1, kMagenta + 1, kRed + 1};
    for(int cl = 1; cl < nC; cl++)
        for(int v : {0, 1})
        {
            auto* p = pr[v][cl];
            p->SetLineColor(cc[cl]);
            p->SetMarkerColor(cc[cl]);
            p->SetMarkerStyle(v == 0 ? 24 : 20);
            p->Draw("same");
            lg2->AddEntry(p, Form("%s %s: %.2f + %.4f z", v == 0 ? "3D r^{2}" : "r_{1}^{2}", cName[cl], fitA[v][cl], fitB[v][cl]),
                          "p");
        }
    lg2->Draw();
    c->cd(3);
    gPad->SetGrid();
    gPad->SetLeftMargin(0.13);
    fr = gPad->DrawFrame(0, 0, 260, 2.6, "pad toy: measured vs true;drift d [mm];#sigma^{2} [mm^{2}]");
    fr->GetYaxis()->SetTitleOffset(1.3);
    auto* lg3 = new TLegend(0.38, 0.13, 0.89, 0.42);
    auto* ftrue = new TF1("ftrue", "0.006*x", 0, 260);
    ftrue->SetLineColor(kGray + 2);
    ftrue->Draw("same");
    lg3->AddEntry(ftrue, "true #sigma_{T}^{2} = 0.006 d", "l");
    int tc[6] {kBlue + 1, kRed + 1, kOrange + 7, kGreen + 2, kCyan + 2, kMagenta + 1};
    for(size_t k = 0; k < gT.size(); k++)
    {
        if(k == 4)
            continue;
        gT[k]->SetMarkerStyle(20 + k);
        gT[k]->SetMarkerColor(tc[k]);
        gT[k]->SetLineColor(tc[k]);
        gT[k]->Draw("PL same");
        lg3->AddEntry(gT[k], cfgs[k].name, "pl");
    }
    lg3->Draw();
    c->SaveAs("./Outputs/step13_diffusion.png");
}
