// =============================================================================
// Step5_SimulateGETResponse.cxx
// -----------------------------------------------------------------------------
// Toy simulation of the ACTAR/GET signal chain for L1 protons and deuterons to
// identify WHY inclined tracks (eps = elevation over the pad plane, i.e. phi far
// from +-90 deg) have bad charge profiles and lose charge.
//
// Track: range R = 100 mm (p and d), from z0 = 110 mm, random azimuth, elevation
// eps, going up or down. SRIM dE/dx deposited in 0.2 mm steps; transverse and
// longitudinal diffusion sigma(z) = sqrt(0.8596 + 0.003634 z) mm (fit of
// Simulation/Macros/GetDiffusionParameters). 2 x 2 mm pads.
// Each pad gives ONE voxel (as in the data, reduced GET format):
//   V0 "ideal"     : q = integrated charge, z = charge-weighted mean (continuous)
//   V1 "+Zquant"   : V0 with z quantised to the RebinZ=4 bin (2.84 mm)
//   V2 "+GET peak" : q = peak height of the shaped signal (GET response, peaking
//                    1 us, sampled every 80 ns), z = peak time, quantised
//   V3 "+sat"      : V2 + ADC saturation at 3700 (calibrated units)
//   V4 "fine z"    : V3 but z quantised to one GET time bucket (0.71 mm), i.e. the
//                    information ActRoot keeps in Voxel::fZs
// NOTE (one time bucket per pad): in this experiment each pad keeps ONE sample
// (peak height + peak time of the shaped signal, GET reduced/partial readout), so the
// voxel charge is an AMPLITUDE, not the integral of the samples. V2-V4 model exactly
// that: the shaper (1 us) integrates the current, and the single sample kept is the
// maximum. Two extra variants test how strongly the result depends on this:
//   V5 "1 tb literal": q = charge whose arrival time falls in the best single 80 ns
//                    bucket (no shaping integration) + saturation -> upper bound of the loss
//   V6 / V7        : V3 with a shorter GET peaking time, 0.502 us / 0.232 us
// Gain is fixed so that a parallel proton gives a Bragg-peak pad of ~3000, as
// measured in the data (Step 5 printout). Threshold 60.
// For each variant and eps: roughness of the ActRoot and pad-column profiles,
// Q_total / Q_total(eps=0), fraction of saturated pads, and the (d/p) charge ratio.
// Output: ./Outputs/step5_*.png, ./Outputs/step5.root
// =============================================================================
#include "TCanvas.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TRandom3.h"
#include "TStyle.h"

#include <iostream>
#include <map>

#include "../../PrettyStyle.C"
#include "ChargeProfileUtils.h"

namespace SimGET
{
const double kSatADC {3700};
const double kThr {60};
const double kZStart {110};
TRandom3 rng(4242);

struct PadSignal
{
    std::vector<double> t, w; // arrival times (us) and charges
};

// response convolved with longitudinal-diffusion gaussian, tabulated
struct Resp
{
    double dt {0.002}, tmax {12};
    std::vector<double> v;
    double tPeakResp {};
    Resp(const CP::GETResponse& get, double sigmaT)
    {
        int n = int(tmax / dt);
        std::vector<double> h(n);
        for(int i = 0; i < n; i++)
            h[i] = get.Response(i * dt);
        // convolution with gaussian (allow negative times: shift by 5 sigma)
        int off = int(5 * sigmaT / dt) + 1;
        v.assign(n + off, 0);
        double norm = 0;
        std::vector<double> g(2 * off + 1);
        for(int k = -off; k <= off; k++)
        {
            g[k + off] = std::exp(-0.5 * std::pow(k * dt / sigmaT, 2));
            norm += g[k + off];
        }
        for(auto& x : g)
            x /= norm;
        for(int i = 0; i < n + off; i++)
        {
            double s = 0;
            for(int k = -off; k <= off; k++)
            {
                int j = i - off - k; // h index
                if(j >= 0 && j < n)
                    s += g[k + off] * h[j];
            }
            v[i] = s;
        }
        // normalise peak to 1 -> a point charge q gives peak height q
        double mx = *std::max_element(v.begin(), v.end());
        int im = std::max_element(v.begin(), v.end()) - v.begin();
        for(auto& x : v)
            x /= mx;
        tPeakResp = im * dt - off * dt;
        fOff = off;
    }
    int fOff {};
    double operator()(double t) const
    {
        double fi = t / dt + fOff;
        int i = (int)fi;
        if(i < 0 || i + 1 >= (int)v.size())
            return 0;
        double w = fi - i;
        return v[i] * (1 - w) + v[i + 1] * w;
    }
};

constexpr int kNV {8};
struct SimResult
{
    double Qtot[kNV] {}, roughAR[kNV] {}, roughPC[kNV] {}, fsat {};
};

SimResult SimulateTrack(ActPhysics::SRIM& srim, const std::string& key, double R, double epsDeg, double gain,
                        const Resp& resp, double& maxPadV0, const Resp* resp05 = nullptr,
                        const Resp* resp023 = nullptr)
{
    SimResult res;
    const double deg = TMath::DegToRad();
    double az = rng.Uniform(0, 2 * TMath::Pi());
    double sgn = rng.Uniform() < 0.5 ? 1 : -1;
    CP::XYZVector u(std::cos(epsDeg * deg) * std::cos(az), std::cos(epsDeg * deg) * std::sin(az),
                    sgn * std::sin(epsDeg * deg));
    CP::XYZPoint rp(rng.Uniform(100, 102), rng.Uniform(100, 102), kZStart);
    std::map<std::pair<int, int>, PadSignal> pads;
    double E = srim.EvalEnergy(key, R);
    const double step = 0.2;
    for(double s = 0; s < R + 1; s += step)
    {
        double Epost = srim.Slow(key, E, step);
        if(Epost < 0 || !std::isfinite(Epost))
            Epost = 0;
        double dE = E - Epost;
        E = Epost;
        if(dE <= 0)
            break;
        CP::XYZPoint p = rp + (s + 0.5 * step) * u;
        double z = p.Z();
        double sig = std::sqrt(0.8596 + 0.003634 * z);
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
                auto& ps = pads[{ix, iy}];
                ps.t.push_back(z / CP::kVDrift);
                ps.w.push_back(w);
            }
        }
        if(Epost <= 0)
            break;
    }
    // build voxels for each variant
    double tbPhase = rng.Uniform(0, CP::kTB);
    std::vector<CP::Track> trk(kNV);
    const double sigT = std::sqrt(0.8596 + 0.003634 * kZStart) / CP::kVDrift; // longitudinal diffusion [us]
    int nsat = 0, npads = 0;
    for(auto& [k, ps] : pads)
    {
        double W = 0, Wt = 0, tmin = 1e9, tmax = -1e9;
        for(size_t i = 0; i < ps.t.size(); i++)
        {
            W += ps.w[i];
            Wt += ps.w[i] * ps.t[i];
            tmin = std::min(tmin, ps.t[i]);
            tmax = std::max(tmax, ps.t[i]);
        }
        double tMean = Wt / W;
        maxPadV0 = std::max(maxPadV0, W);
        // GET: sampled shaped signal, peak height and time
        double best = -1, tBest = 0;
        int n0 = (int)std::floor((tmin - 0.6 - tbPhase) / CP::kTB), n1 = (int)std::ceil((tmax + 3.0 - tbPhase) / CP::kTB);
        for(int n = n0; n <= n1; n++)
        {
            double tt = n * CP::kTB + tbPhase;
            double sgl = 0;
            for(size_t i = 0; i < ps.t.size(); i++)
                sgl += ps.w[i] * resp(tt - ps.t[i]);
            if(sgl > best)
            {
                best = sgl;
                tBest = tt - resp.tPeakResp; // corrected for the response delay
            }
        }
        // peak of the sampled signal for another response (shorter peaking time)
        auto peakWith = [&](const Resp* r, double& tB)
        {
            double b = -1;
            tB = 0;
            if(!r)
                return b;
            int m0 = (int)std::floor((tmin - 0.6 - tbPhase) / CP::kTB), m1 = (int)std::ceil((tmax + 3.0 - tbPhase) / CP::kTB);
            for(int n = m0; n <= m1; n++)
            {
                double tt = n * CP::kTB + tbPhase, sg = 0;
                for(size_t i = 0; i < ps.t.size(); i++)
                    sg += ps.w[i] * (*r)(tt - ps.t[i]);
                if(sg > b)
                {
                    b = sg;
                    tB = tt - r->tPeakResp;
                }
            }
            return b;
        };
        double t05, t023;
        double best05 = peakWith(resp05, t05), best023 = peakWith(resp023, t023);
        // V5: literal "one time bucket": charge (diffused in time) arriving inside the best 80 ns bucket
        double best1tb = 0, t1tb = 0;
        {
            int m0 = (int)std::floor((tmin - 4 * sigT - tbPhase) / CP::kTB), m1 = (int)std::ceil((tmax + 4 * sigT - tbPhase) / CP::kTB);
            for(int n = m0; n <= m1; n++)
            {
                double a = n * CP::kTB + tbPhase, b = a + CP::kTB, sg = 0;
                for(size_t i = 0; i < ps.t.size(); i++)
                    sg += ps.w[i] * 0.5 * (TMath::Erf((b - ps.t[i]) / (std::sqrt(2) * sigT)) - TMath::Erf((a - ps.t[i]) / (std::sqrt(2) * sigT)));
                if(sg > best1tb)
                {
                    best1tb = sg;
                    t1tb = 0.5 * (a + b);
                }
            }
        }
        CP::XYZPoint padC((k.first + 0.5) * CP::kPad, (k.second + 0.5) * CP::kPad, 0);
        auto quant = [](double z) { return (std::floor(z / CP::kDriftFactor) + 0.5) * CP::kDriftFactor; };
        auto quantTB = [](double z) { return (std::floor(z / (CP::kDriftFactor / 4)) + 0.5) * CP::kDriftFactor / 4; };
        double qv[kNV] {W, W, best, std::min(best, kSatADC), std::min(best, kSatADC), std::min(best1tb, kSatADC),
                        std::min(best05, kSatADC), std::min(best023, kSatADC)};
        double zv[kNV] {tMean * CP::kVDrift, quant(tMean * CP::kVDrift), quant(tBest * CP::kVDrift),
                        quant(tBest * CP::kVDrift), quantTB(tBest * CP::kVDrift), quant(t1tb * CP::kVDrift),
                        quant(t05 * CP::kVDrift), quant(t023 * CP::kVDrift)};
        bool sat = best >= kSatADC;
        for(int v = 0; v < kNV; v++)
        {
            if(qv[v] < kThr)
                continue;
            trk[v].pos.push_back(CP::XYZPoint(padC.X(), padC.Y(), zv[v]));
            trk[v].q.push_back(qv[v]);
            trk[v].sat.push_back(v >= 3 && qv[v] >= kSatADC);
        }
        if(best >= kThr)
        {
            npads++;
            nsat += sat;
        }
    }
    res.fsat = npads ? double(nsat) / npads : 0;
    for(int v = 0; v < kNV; v++)
    {
        auto& t = trk[v];
        t.rp = rp;
        t.rpOnLine = rp;
        t.u = u;
        t.eps = epsDeg;
        double Q = 0;
        for(double x : t.q)
            Q += x;
        res.Qtot[v] = Q;
        auto hA = CP::ActRootProfile(t);
        auto hP = CP::PadColumnProfile(t, 1.0, nullptr);
        res.roughAR[v] = CP::Roughness(hA);
        res.roughPC[v] = CP::Roughness(hP);
    }
    return res;
}
} // namespace SimGET

void Step5_SimulateGETResponse(int nTracks = 60)
{
    using namespace SimGET;
    PrettyStyle(false, true);
    ActPhysics::SRIM srim;
    srim.ReadTable("p", CP::kSRIMDir + "1H_900mb_CF4_95-5.txt");
    srim.ReadTable("d", CP::kSRIMDir + "2H_900mb_CF4_95-5.txt");
    CP::GETResponse get;
    Resp resp(get, std::sqrt(0.8596 + 0.003634 * kZStart) / CP::kVDrift);
    CP::GETResponse get05(0.502), get023(0.232);
    Resp resp05(get05, std::sqrt(0.8596 + 0.003634 * kZStart) / CP::kVDrift);
    Resp resp023(get023, std::sqrt(0.8596 + 0.003634 * kZStart) / CP::kVDrift);
    std::cout << "GET tau = " << get.Tau() << " us, response peak (with diffusion) at " << resp.tPeakResp << " us\n";

    // ---- gain calibration: max pad peak height of a parallel proton ~ 3000 (data)
    double gain = 1;
    {
        double sumMax = 0;
        for(int i = 0; i < 40; i++)
        {
            double dummy = 0;
            // V2 max pad = max peak height: compute through a track and take the maximum voxel
            auto r = SimulateTrack(srim, "p", 100, 0, 1.0, resp, dummy);
            (void)r;
            sumMax += dummy;
        }
        // the integrated-charge maximum is >= the peak height (deficit ~1 for eps=0)
        gain = 3000. / (sumMax / 40);
        std::cout << "Gain (au / MeV) = " << gain << "\n";
    }

    std::vector<double> epsV;
    for(double e = 0; e <= 75.1; e += 5)
        epsV.push_back(e);
    const int nV = kNV;
    const char* vname[nV] {"V0 ideal (integrated q, continuous z)", "V1 + z quantised (RebinZ 4)",
                           "V2 + GET peak height / peak time", "V3 + ADC saturation", "V4 = V3 with z per time bucket",
                           "V5 literal 1 time bucket (80 ns)", "V6 = V3, peaking 0.50 #mus", "V7 = V3, peaking 0.23 #mus"};
    int vcol[nV] {kGray + 2, kGreen + 2, kAzure + 2, kRed + 1, kMagenta + 2, kOrange + 7, kCyan + 2, kViolet + 1};
    TGraphErrors *gRA[nV], *gRP[nV], *gQp[nV], *gQd[nV], *gRatio[nV];
    for(int v = 0; v < nV; v++)
    {
        gRA[v] = new TGraphErrors();
        gRP[v] = new TGraphErrors();
        gQp[v] = new TGraphErrors();
        gQd[v] = new TGraphErrors();
        gRatio[v] = new TGraphErrors();
    }
    auto* gSatP = new TGraphErrors();
    auto* gSatD = new TGraphErrors();
    double Q0p[nV] {}, Q0d[nV] {};
    for(size_t ie = 0; ie < epsV.size(); ie++)
    {
        double e = epsV[ie];
        double sRA[nV] {}, sRP[nV] {}, sQp[nV] {}, sQd[nV] {}, sQp2[nV] {}, sQd2[nV] {}, fsP = 0, fsD = 0;
        for(int i = 0; i < nTracks; i++)
        {
            double dm = 0;
            auto rp = SimulateTrack(srim, "p", 100, e, gain, resp, dm, &resp05, &resp023);
            auto rd = SimulateTrack(srim, "d", 100, e, gain, resp, dm, &resp05, &resp023);
            fsP += rp.fsat;
            fsD += rd.fsat;
            for(int v = 0; v < nV; v++)
            {
                sRA[v] += rp.roughAR[v];
                sRP[v] += rp.roughPC[v];
                sQp[v] += rp.Qtot[v];
                sQd[v] += rd.Qtot[v];
                sQp2[v] += rp.Qtot[v] * rp.Qtot[v];
                sQd2[v] += rd.Qtot[v] * rd.Qtot[v];
            }
        }
        for(int v = 0; v < nV; v++)
        {
            double qp = sQp[v] / nTracks, qd = sQd[v] / nTracks;
            if(ie == 0)
            {
                Q0p[v] = qp;
                Q0d[v] = qd;
            }
            gRA[v]->SetPoint(ie, e, sRA[v] / nTracks);
            gRP[v]->SetPoint(ie, e, sRP[v] / nTracks);
            gQp[v]->SetPoint(ie, e, qp / Q0p[v]);
            gQd[v]->SetPoint(ie, e, qd / Q0d[v]);
            gRatio[v]->SetPoint(ie, e, qd / qp);
        }
        gSatP->SetPoint(ie, e, fsP / nTracks);
        gSatD->SetPoint(ie, e, fsD / nTracks);
        std::cout << "eps " << std::setw(3) << e << " | rough AR V0..V4: ";
        for(int v = 0; v < nV; v++)
            std::cout << std::setw(5) << std::setprecision(3) << sRA[v] / nTracks << " ";
        std::cout << "| Qd/Qd0 V5 " << sQd[5] / nTracks / Q0d[5] << " V6 " << sQd[6] / nTracks / Q0d[6] << " V7 "
                  << sQd[7] / nTracks / Q0d[7] << " | Qp/Qp0 V2 " << sQp[2] / nTracks / Q0p[2] << " V3 " << sQp[3] / nTracks / Q0p[3] << " | Qd/Qd0 V2 "
                  << sQd[2] / nTracks / Q0d[2] << " V3 " << sQd[3] / nTracks / Q0d[3] << " | d/p V0 "
                  << sQd[0] / sQp[0] << " V3 " << sQd[3] / sQp[3] << " | fsat p " << fsP / nTracks << " d "
                  << fsD / nTracks << '\n';
    }

    auto style = [&](TGraphErrors* g, int v, int ms)
    {
        g->SetLineColor(vcol[v]);
        g->SetMarkerColor(vcol[v]);
        g->SetMarkerStyle(ms);
        g->SetLineWidth(2);
    };
    auto* c1 = new TCanvas("c1", "sim roughness", 1500, 600);
    c1->Divide(2, 1);
    c1->cd(1);
    auto* fr1 = gPad->DrawFrame(0, 0, 80, 12, "Simulated p, ActRoot profile;#varepsilon [#circ];Roughness");
    (void)fr1;
    auto* l1 = new TLegend(0.15, 0.62, 0.65, 0.9);
    l1->SetTextSize(0.033);
    for(int v = 0; v < 5; v++)
    {
        style(gRA[v], v, 20 + v);
        gRA[v]->Draw("lp");
        l1->AddEntry(gRA[v], vname[v], "lp");
    }
    l1->Draw();
    c1->cd(2);
    gPad->DrawFrame(0, 0, 80, 12, "Simulated p, pad-column profile;#varepsilon [#circ];Roughness");
    for(int v = 0; v < 5; v++)
    {
        style(gRP[v], v, 20 + v);
        gRP[v]->Draw("lp");
    }
    c1->SaveAs("./Outputs/step5_sim_roughness.png");

    auto* c2 = new TCanvas("c2", "sim charge", 1500, 600);
    c2->Divide(2, 1);
    c2->cd(1);
    gPad->DrawFrame(0, 0.0, 80, 1.15, "Simulation;#varepsilon [#circ];Q_{total} / Q_{total}(#varepsilon=0)");
    auto* l2 = new TLegend(0.13, 0.13, 0.62, 0.5);
    l2->SetTextSize(0.03);
    for(int v : {2, 3, 5, 6, 7})
    {
        style(gQp[v], v, 20);
        style(gQd[v], v, 24);
        gQd[v]->SetLineStyle(2);
        gQp[v]->Draw("lp");
        gQd[v]->Draw("lp");
        l2->AddEntry(gQp[v], TString::Format("p, %s", vname[v]), "lp");
        l2->AddEntry(gQd[v], TString::Format("d, %s", vname[v]), "lp");
    }
    l2->Draw();
    c2->cd(2);
    gPad->DrawFrame(0, 0.9, 80, 1.45, "Simulation, same range (100 mm);#varepsilon [#circ];Q_{total}(d) / Q_{total}(p)");
    for(int v : {0, 2, 3})
    {
        style(gRatio[v], v, 20 + v);
        gRatio[v]->Draw("lp");
    }
    auto* l3 = new TLegend(0.15, 0.15, 0.6, 0.35);
    l3->SetTextSize(0.033);
    for(int v : {0, 2, 3})
        l3->AddEntry(gRatio[v], vname[v], "lp");
    l3->Draw();
    c2->SaveAs("./Outputs/step5_sim_charge.png");

    TFile fout("./Outputs/step5.root", "recreate");
    for(int v = 0; v < nV; v++)
    {
        gRA[v]->Write(TString::Format("gRoughAR_V%d", v));
        gRP[v]->Write(TString::Format("gRoughPC_V%d", v));
        gQp[v]->Write(TString::Format("gQp_V%d", v));
        gQd[v]->Write(TString::Format("gQd_V%d", v));
        gRatio[v]->Write(TString::Format("gRatio_V%d", v));
    }
    gSatP->Write("gSatP");
    gSatD->Write("gSatD");
}
