// ChargeCollectionDiagonal.C
// ---------------------------------------------------------------------------
// Pad crossed along its DIAGONAL in the pad plane (horizontal azimuth
// alpha = 45 deg, fixed), adding a vertical inclination eps (elevation of the
// track above the pad plane, 0 = parallel to the pad plane, 90 = vertical).
//
//   direction = ( cos(eps) cos(alpha), cos(eps) sin(alpha), sin(eps) )
//   x = beam, y = horizontal transverse, z = vertical (drift)
//
// The horizontal chord stays at pad*sqrt(2) = 2.83 mm for every eps, so the
// vertical inclination can only ADD track length inside the pad:
//   horizontal chord     = pad * sqrt(2)                (constant)
//   3D length in the pad = pad * sqrt(2) / cos(eps)
//   vertical extent      = pad * sqrt(2) * tan(eps)
//   DeltaT (no diffusion)= vertical extent / v_drift    (entry-exit definition)
//
// In the (theta, phi) convention of ActRoot, dir = (cos th, sin th sin ph, sin th cos ph):
//   cos(theta) = cos(eps) cos(alpha) ,  phi = atan2( dy , dz )
// (so theta is NOT fixed to 45 deg here: it grows with eps; the printout gives
//  the equivalent theta, phi for every eps).
//
// The track crosses the pad through its centre (the diagonal).
//
// With diffusion (Monte Carlo): sigma = diff*sqrt(z) [mm], transverse =
// longitudinal, z = distance to the pad plane; only electrons landing on the
// pad are kept; quoted time = sqrt(12)*RMS(arrival time) (= full width of the
// equivalent uniform distribution; equals DeltaT without diffusion). With
// diffusion the profile along the track is no longer flat (the corners of the
// pad lose electrons), so this width can come out slightly below the
// no-diffusion value at low h.
//
// Towards the pads or towards the cathode is equivalent at a given height h.
//
// Usage:  root -l ChargeCollectionDiagonal.C
//         root -l 'ChargeCollectionDiagonal.C(45., 1.0, 8.876, 2.0, 256., 110., 0.06, 200000)'
// units: mm, us
// ---------------------------------------------------------------------------

#include "TAxis.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TPad.h"
#include "TRandom3.h"
#include "TStyle.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace CCol
{
double tPeak = 1.0;
double v = 8.876;   // mm/us
double pad = 2.0;   // mm
double H = 256.;    // mm
double diff = 0.06; // mm/sqrt(mm)
TRandom3 rng(12345);
const double deg = TMath::DegToRad();
} // namespace CCol

// Collection time over one pad [us] for a unit direction (dx,dy,dz), track
// through the pad centre at distance h from the pad plane. -1 if no electrons.
double CollTimeDir(double dx, double dy, double dz, double h, bool withDiff, int N)
{
    using namespace CCol;
    const double hn = std::sqrt(dx * dx + dy * dy);
    const bool vertical = hn < 1e-9;

    double ux = 0, uy = 0, slope = 0, chord = 0;
    double zlo = 0, zhi = H;
    if(!vertical)
    {
        ux = dx / hn;
        uy = dy / hn;
        slope = dz / hn;
        chord = pad / std::max(std::fabs(ux), std::fabs(uy));
        const double half = 0.5 * chord * std::fabs(slope);
        zlo = std::max(0., h - half);
        zhi = std::min(H, h + half);
    }

    if(!withDiff)
        return (zhi - zlo) / v;

    const double sigMax = diff * std::sqrt(H);
    double ulo = 0, uhi = 0;
    if(!vertical)
    {
        const double U = 0.5 * chord + 4. * sigMax;
        ulo = -U;
        uhi = U;
        if(std::fabs(slope) > 1e-12)
        {
            const double u1 = (0. - h) / slope, u2 = (H - h) / slope;
            ulo = std::max(ulo, std::min(u1, u2));
            uhi = std::min(uhi, std::max(u1, u2));
        }
        if(uhi <= ulo)
            return -1.;
    }

    double n = 0, s1 = 0, s2 = 0;
    for(int i = 0; i < N; ++i)
    {
        double z, px = 0, py = 0;
        if(vertical)
        {
            z = rng.Uniform(0., H);
        }
        else
        {
            const double u = rng.Uniform(ulo, uhi);
            z = h + u * slope;
            px = u * ux;
            py = u * uy;
        }
        const double s = diff * std::sqrt(std::max(z, 0.));
        const double x = px + s * rng.Gaus();
        const double y = py + s * rng.Gaus();
        if(std::fabs(x) > 0.5 * pad || std::fabs(y) > 0.5 * pad)
            continue;
        const double t = ((z - h) + s * rng.Gaus()) / v;
        n += 1;
        s1 += t;
        s2 += t * t;
    }
    if(n < 50)
        return -1.;
    const double mean = s1 / n;
    const double var = std::max(0., s2 / n - mean * mean);
    return std::sqrt(12. * var);
}

double CrossAngle(const TGraph* g, double level)
{
    for(int i = 0; i < g->GetN() - 1; ++i)
    {
        double x1, y1, x2, y2;
        g->GetPoint(i, x1, y1);
        g->GetPoint(i + 1, x2, y2);
        if(y1 < level && y2 >= level)
            return x1 + (level - y1) * (x2 - x1) / (y2 - y1);
    }
    return -1.;
}

void ChargeCollection(double alphaDeg = 45., // horizontal azimuth of the track in the pad plane
                              double tPeak = 1.0, double vDrift = 8.876, double pad = 2.0, double H = 256.,
                              double hRef = 110., double diff = 0.06, int N = 200000)
{
    CCol::tPeak = tPeak;
    CCol::v = vDrift;
    CCol::pad = pad;
    CCol::H = H;
    CCol::diff = diff;
    const double deg = CCol::deg;
    const double al = alphaDeg * deg;

    const std::vector<double> heights = {20., hRef, 250.};
    const int hcol[3] = {kAzure + 1, kGreen + 2, kMagenta + 1};

    auto dir = [&](double epsDeg, double& dx, double& dy, double& dz)
    {
        const double e = epsDeg * deg;
        dx = std::cos(e) * std::cos(al);
        dy = std::cos(e) * std::sin(al);
        dz = std::sin(e);
    };

    TGraph *gCh = new TGraph(), *gL3 = new TGraph(), *gDz = new TGraph();
    TGraph* g0 = new TGraph();
    TGraph* gd[3] = {new TGraph(), new TGraph(), new TGraph()};

    // horizontal chord of the track through the pad centre
    const double chordH = pad / std::max(std::fabs(std::cos(al)), std::fabs(std::sin(al)));

    int i = 0;
    for(double eps = 0.5; eps <= 89.6; eps += 1., ++i)
    {
        double dx, dy, dz;
        dir(eps, dx, dy, dz);
        gCh->SetPoint(i, eps, chordH);
        gL3->SetPoint(i, eps, chordH / std::cos(eps * deg));
        gDz->SetPoint(i, eps, chordH * std::tan(eps * deg));
        g0->SetPoint(i, eps, CollTimeDir(dx, dy, dz, hRef, false, 0));
        for(int k = 0; k < 3; ++k)
            gd[k]->SetPoint(i, eps, CollTimeDir(dx, dy, dz, heights[k], true, N));
    }

    printf(
        "\n=== Pad crossed along azimuth alpha = %.0f deg (horizontal chord = %.2f mm), vertical inclination eps ===\n",
        alphaDeg, chordH);
    printf(" v_drift=%.4f mm/us  pad=%.1f mm  H=%.0f mm  diff=%.3f mm/sqrt(mm)  t_peak=%.2f us\n\n", vDrift, pad, H,
           diff, tPeak);
    printf(" eps  | theta   phi  | 3D length | vert.ext | DeltaT no-diff | diff h=%.0f | h=%.0f | h=%.0f   [deg, mm, "
           "us]\n",
           heights[0], heights[1], heights[2]);
    const double tab[] = {0.5, 10, 20, 30, 45, 60, 70, 75, 80};
    for(double eps : tab)
    {
        double dx, dy, dz;
        dir(eps, dx, dy, dz);
        const double th = std::acos(dx) / deg;
        const double ph = std::atan2(dy, dz) / deg;
        printf(" %4.1f | %5.1f %5.1f |   %6.2f  |  %6.2f  |     %6.3f     |   %6.3f   | %6.3f | %6.3f\n", eps, th, ph,
               chordH / std::cos(eps * deg), chordH * std::tan(eps * deg), CollTimeDir(dx, dy, dz, hRef, false, 0),
               CollTimeDir(dx, dy, dz, heights[0], true, N), CollTimeDir(dx, dy, dz, heights[1], true, N),
               CollTimeDir(dx, dy, dz, heights[2], true, N));
    }
    printf("\n Critical inclination (DeltaT = t_peak): no diffusion %.1f deg", CrossAngle(g0, tPeak));
    for(int k = 0; k < 3; ++k)
        printf(" | diff h=%.0f: %.1f deg", heights[k], CrossAngle(gd[k], tPeak));
    printf("\n\n");

    gStyle->SetOptStat(0);
    TCanvas* c = new TCanvas("cDiag", "Diagonal crossing", 1500, 620);
    c->Divide(2, 1);

    // ---- left: geometry
    c->cd(1);
    gPad->SetGrid();
    TH1F* f1 = new TH1F("frDiagGeo",
                        Form("Track inside one pad, azimuth %.0f#circ;vertical inclination #epsilon [deg]  (0 = "
                             "parallel to pad plane);length inside the pad [mm]",
                             alphaDeg),
                        100, 0, 80);
    f1->SetMinimum(0);
    f1->SetMaximum(18.);
    f1->Draw("axis");
    gCh->SetLineColor(kBlue + 1);
    gCh->SetLineWidth(3);
    gCh->Draw("L same");
    gL3->SetLineColor(kBlack);
    gL3->SetLineWidth(3);
    gL3->Draw("L same");
    gDz->SetLineColor(kRed + 1);
    gDz->SetLineWidth(3);
    gDz->Draw("L same");
    TLegend* l1 = new TLegend(0.14, 0.68, 0.62, 0.88);
    l1->SetBorderSize(0);
    l1->SetFillStyle(0);
    l1->AddEntry(gL3, "3D length inside the pad", "l");
    l1->AddEntry(gCh, "horizontal chord (diagonal, constant)", "l");
    l1->AddEntry(gDz, "vertical extent (entry-exit)", "l");
    l1->Draw();

    // ---- right: collection time
    c->cd(2);
    gPad->SetGrid();
    gPad->SetLogy();
    TH1F* f2 = new TH1F("frDiagDT",
                        Form("Collection time over one pad, azimuth %.0f#circ;vertical inclination #epsilon [deg]  (0 "
                             "= parallel to pad plane, 90 = vertical);#DeltaT [#mus]",
                             alphaDeg),
                        100, 0, 90);
    f2->SetMinimum(0.01);
    f2->SetMaximum(40.);
    f2->Draw("axis");
    g0->SetLineColor(kBlack);
    g0->SetLineWidth(3);
    g0->SetLineStyle(2);
    g0->Draw("L same");
    for(int k = 0; k < 3; ++k)
    {
        gd[k]->SetLineColor(hcol[k]);
        gd[k]->SetLineWidth(3);
        gd[k]->Draw("L same");
    }
    TLine* lp = new TLine(0, tPeak, 90, tPeak);
    lp->SetLineColor(kRed + 1);
    lp->SetLineStyle(7);
    lp->SetLineWidth(2);
    lp->Draw();
    TLegend* l2 = new TLegend(0.14, 0.60, 0.62, 0.88);
    l2->SetBorderSize(0);
    l2->SetFillStyle(0);
    l2->AddEntry(g0, "no diffusion  (z_{entry} - z_{exit}) / v_{drift}", "l");
    for(int k = 0; k < 3; ++k)
        l2->AddEntry(gd[k], Form("diffusion, h = %.0f mm", heights[k]), "l");
    l2->AddEntry(lp, Form("GET peaking time = %.1f #mus", tPeak), "l");
    l2->Draw();

    c->SaveAs("ChargeCollection_diagonal_vs_inclination.png");
}