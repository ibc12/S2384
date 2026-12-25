// Figures for the document on the GET implementation (variants getTrigger, voxThr, getReadout of do_simuL1_variants).
// It includes do_simuL1_variants.cxx, so the GET response, the deposition and the readout are the same functions.
//   fig 1: GET response h(t): continuous and sampled every 80 ns (fine time bucket = 0.71 mm of drift)
//   fig 2: one pad, flat and inclined track: charge per time bucket and GET signal (amplitude vs integral)
//   fig 3: amplitude / integral of a pad vs the drift length covered by its charge (uniform deposit)
//   fig 4: pads of simulated L1 events (protons g0-like and deuterons (d,d)-like): amplitude vs integral (x kCalib),
//          with trigger threshold (3e4 e x gain), zero suppression (60) and saturation (3700); ratio vs |u_z|
//   fig 6: longitudinal diffusion (variant diffL, sigma_L = sigma_T): pulse of a flat pad with and without it,
//          A/Q vs drift distance, and <A/Q> vs |u_z| and pad counts for L1 tracks with and without it
// Usage: root -l -b -q PlotGETImplementation.cxx+
#include "do_simuL1_variants.cxx"

#include "TGraph.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMultiGraph.h"
#include "TProfile.h"
#include "TStyle.h"

namespace PGI
{
// pads of one track: (integrated charge, GET amplitude) in e x gain, outside the exclusion zone
struct PadVal
{
    double q, a;
};
std::vector<PadVal> Pads(const FineMap& fm)
{
    std::map<std::pair<int, int>, std::map<int, double>> series;
    std::map<std::pair<int, int>, double> integ;
    for(const auto& [k, q] : fm)
    {
        int iy = std::get<1>(k);
        if(iy >= yMinExclusionZone && iy <= yMaxExclusionZone)
            continue;
        series[{std::get<0>(k), iy}][std::get<2>(k)] += q;
        integ[{std::get<0>(k), iy}] += q;
    }
    std::vector<PadVal> out;
    for(auto& [p, s] : series)
        out.push_back({integ[p], GETPeak(s).first});
    return out;
}
} // namespace PGI

void PlotGETImplementation()
{
    using namespace PGI;
    gStyle->SetOptStat(0);
    gRandom->SetSeed(4321);
    PolyaGen().seed(4321);
    gOpts = ParseOpts("baseline");
    const std::string odir {"Outputs/analysis/"};

    // ---------------- fig 1: GET response ----------------
    const auto& g = GetGET();
    double xBest {}, yBest {-1};
    for(double x = 0.01; x < 5; x += 1e-5)
    {
        double y = std::exp(-3 * x) * std::sin(x) * x * x * x;
        if(y > yBest)
        {
            yBest = y;
            xBest = x;
        }
    }
    double tau = kTPeak / xBest;
    std::cout << "GET: x_peak = " << xBest << "  tau = " << tau << " us; samples = " << g.h.size()
              << "  iPeak = " << g.iPeak << " (t = " << g.iPeak * kTB << " us), h[iPeak] = " << g.h[g.iPeak]
              << "  sum(h) = ";
    double sumH {};
    for(auto v : g.h)
        sumH += v;
    std::cout << sumH << " buckets; last non-zero sample t = ";
    int last {};
    for(size_t k = 0; k < g.h.size(); k++)
        if(g.h[k] > 0)
            last = k;
    std::cout << last * kTB << " us\n";
    auto* c1 = new TCanvas("c1", "GET response", 900, 500);
    auto* gc = new TGraph();
    for(double t = 0; t < 4; t += 0.005)
    {
        double x = t / tau;
        gc->AddPoint(t, x > TMath::Pi() ? 0 : std::exp(-3 * x) * std::sin(x) * x * x * x / yBest);
    }
    auto* gs = new TGraph();
    for(size_t k = 0; k < g.h.size() && k * kTB < 4; k++)
        gs->AddPoint(k * kTB, g.h[k]);
    gc->SetTitle("Respuesta GET h(t) = e^{-3x} sin(x) x^{3}, x = t/#tau, pico en 1 #mus;t [#mus];h (normalizada a 1)");
    gc->SetLineWidth(2);
    gc->Draw("AL");
    gs->SetMarkerStyle(20);
    gs->SetMarkerSize(0.6);
    gs->SetMarkerColor(kRed);
    gs->Draw("P same");
    auto* ax2 = new TLatex();
    ax2->SetNDC();
    ax2->SetTextSize(0.035);
    ax2->DrawLatex(0.5, 0.8, Form("#tau = %.3f #mus, muestreo 80 ns (0.71 mm de deriva)", tau));
    ax2->DrawLatex(0.5, 0.74, Form("1 #mus = %.1f mm = %.1f buckets = %.1f bins RebinZ", kVDrift, 1 / kTB, kVDrift / voxelSizeZ));
    ax2->DrawLatex(0.5, 0.68, Form("#Sigma h = %.1f buckets (integral / amplitud de un deposito puntual)", sumH));
    c1->SaveAs((odir + "get_impl_response.png").c_str());

    // ---------------- fig 2: one pad, flat vs inclined ----------------
    auto* c2 = new TCanvas("c2", "pad example", 1200, 900);
    gStyle->SetPadLeftMargin(0.13);
    c2->Divide(2, 2);
    std::vector<std::pair<std::string, double>> cases {{"traza plana (carga en 2 buckets)", 1.4}, {"traza inclinada (carga en 12 mm de deriva)", 12.}};
    for(int ic = 0; ic < 2; ic++)
    {
        c2->cd(ic + 1);
        // uniform charge Q = 1e5 over L mm of drift starting at bucket 100
        const double Q {1e5};
        double L = cases[ic].second;
        int nb = std::max(1, (int)std::round(L / kDzFine));
        std::map<int, double> s;
        for(int i = 0; i < nb; i++)
            s[100 + i] += Q / nb;
        auto [amp, izPeak] = GETPeak(s);
        // full signal
        auto* hq = new TH1D(Form("hq%d", ic), "", 80, 88, 168);
        auto* hs = new TH1D(Form("hs%d", ic), "", 80, 88, 168);
        for(auto& [m, q] : s)
            hq->Fill(m + 0.5, q);
        for(auto& [m, q] : s)
            for(size_t k = 0; k < g.h.size(); k++)
                hs->Fill(m + k + 0.5, q * g.h[k]);
        hs->SetTitle(Form("%s;time bucket (80 ns = 0.71 mm);carga [e #times gain]", cases[ic].first.c_str()));
        hs->SetLineColor(kRed);
        hs->SetLineWidth(2);
        hq->SetFillColor(kAzure - 9);
        hs->SetMaximum(1.15 * std::max(hs->GetMaximum(), hq->GetMaximum()));
        hs->Draw("hist");
        hq->Draw("hist same");
        hs->Draw("hist same");
        auto* l = new TLegend(0.45, 0.62, 0.89, 0.88);
        l->AddEntry(hq, "carga por bucket (mapa fino)", "f");
        l->AddEntry(hs, "senal GET = carga #otimes h", "l");
        l->AddEntry((TObject*)nullptr, Form("integral = %.0f", Q), "");
        l->AddEntry((TObject*)nullptr, Form("amplitud = %.0f  (A/Q = %.2f)", amp, amp / Q), "");
        l->AddEntry((TObject*)nullptr, Form("z del pico - retardo = bucket %d (deposito 100-%d)", izPeak, 100 + nb - 1), "");
        l->Draw();

        // same deposit as seen by the original simulation (do_simuL1): coarse voxels of 2.84 mm (4 buckets),
        // one voxel per coarse bin with its integrated charge, no threshold; the trigger uses the sum
        c2->cd(ic + 3);
        std::map<int, double> coarse;
        for(auto& [m, q] : s)
            coarse[m / 4] += q;
        auto* hc = new TH1D(Form("hc%d", ic), "", 20, 88, 168); // bins of 4 buckets aligned with RebinZ
        double zw {};
        for(auto& [cb, q] : coarse)
        {
            hc->Fill(4 * cb + 2, q);
            zw += q * (4 * cb + 2);
        }
        zw /= Q;
        auto* hq2 = (TH1D*)hq->Clone(Form("hq2_%d", ic));
        hq2->SetFillStyle(0);
        hq2->SetLineColor(kAzure + 2);
        hq2->SetLineStyle(2);
        hc->SetTitle(Form("Tu simulacion: %s;time bucket (1 bin = 4 buckets = 2.84 mm);carga [e #times gain]", cases[ic].first.c_str()));
        hc->SetFillColor(kGreen - 8);
        hc->SetLineColor(kGreen + 3);
        hc->SetLineWidth(2);
        hc->SetMaximum(hs->GetMaximum());
        hc->SetMarkerSize(1.0);
        gStyle->SetPaintTextFormat(".0f");
        hc->Draw("hist text30");
        hq2->Draw("hist same");
        auto* l2 = new TLegend(0.45, 0.55, 0.89, 0.88);
        l2->AddEntry(hc, "voxeles RebinZ (carga integrada en el bin)", "f");
        l2->AddEntry(hq2, "carga por bucket (misma deposicion)", "l");
        l2->AddEntry((TObject*)nullptr, Form("%zu %s en el cluster, sin umbral", coarse.size(), coarse.size() == 1 ? "voxel" : "voxeles"), "");
        l2->AddEntry((TObject*)nullptr, Form("trigger: suma = %.0f > 3e4 #rightarrow pad ON", Q), "");
        l2->AddEntry((TObject*)nullptr, Form("z media ponderada = bucket %.1f", zw - 0.5), "");
        l2->AddEntry((TObject*)nullptr, "sin forma temporal: la carga no se convoluciona", "");
        l2->Draw();
        std::cout << "pad example " << ic << ": coarse voxels";
        for(auto& [cb, q] : coarse)
            std::cout << " [" << cb << ": " << q << "]";
        std::cout << "  weighted z (bucket) = " << zw - 0.5 << "  GET amp = " << amp << " zpeak = " << izPeak << '\n';
    }
    c2->SaveAs((odir + "get_impl_pad_example.png").c_str());

    // ---------------- fig 3: A/Q vs drift length of the charge in a pad ----------------
    auto* c3 = new TCanvas("c3", "A/Q", 800, 500);
    auto* gr = new TGraph();
    for(double L = 0.3; L <= 40; L += 0.3)
    {
        int nb = std::max(1, (int)std::round(L / kDzFine));
        std::map<int, double> s;
        for(int i = 0; i < nb; i++)
            s[i] += 1. / nb;
        gr->AddPoint(nb * kDzFine, GETPeak(s).first);
    }
    gr->SetTitle("Amplitud / integral de un pad con carga uniforme en una longitud de deriva #Deltaz;#Deltaz de la carga en el pad [mm];A / Q");
    gr->SetLineWidth(2);
    gr->Draw("AL");
    gr->GetYaxis()->SetRangeUser(0, 1.05);
    auto* tl = new TLatex();
    tl->SetTextSize(0.035);
    tl->DrawLatex(12, 0.9, "#Deltaz por pad #approx 2 mm #times |u_{z}| / #sqrt{u_{x}^{2}+u_{y}^{2}} (sin difusion longitudinal)");
    c3->SaveAs((odir + "get_impl_AoverQ.png").c_str());

    // ---------------- fig 4: simulated pads ----------------
    auto* srim {new ActPhysics::SRIM};
    std::string path {"../../../Calibrations/SRIM/"};
    std::string gas {"900mb_CF4_95-5"};
    srim->ReadTable("p", path + "1H_" + gas + ".txt");
    srim->ReadTable("d", path + "2H_" + gas + ".txt");
    srim->ReadTable("light", path + "1H_" + gas + ".txt");
    kCalib = CalibrateGain(srim) * kQScale;
    std::cout << "kCalib = " << kCalib << "  trigger threshold 3e4 e x gain = " << 3e4 * kCalib << " units\n";
    // g0-like protons: theta_lab 130-170 deg, T from 7Li(d,p) at ~52.9 MeV beam; (d,d)-like deuterons: 76-84 deg
    ActPhysics::Kinematics kp {"7Li", "2H", "1H", "8Li", 52.906, 0};
    ActPhysics::Kinematics kd {"7Li", "2H", "2H", "7Li", 52.906, 0};
    auto* c4 = new TCanvas("c4", "pads", 1300, 900);
    c4->Divide(2, 2);
    const double thrU {3e4 * kCalib};
    for(int ip = 0; ip < 2; ip++)
    {
        auto* h2 = new TH2D(Form("h2_%d", ip),
                            Form("%s;carga integrada del pad #times kCalib;amplitud GET #times kCalib", ip == 0 ? "protones tipo g0 (#theta_{lab} 130-170#circ)" : "deuterones tipo (d,d) (#theta_{lab} 76-84#circ)"),
                            200, 0, 6000, 200, 0, 6000);
        auto* pr = new TProfile(Form("pr_%d", ip), Form("%s;|u_{z}| de la traza;<A/Q> por pad", ip == 0 ? "protones" : "deuterones"), 20, 0, 1);
        int nCountQ {}, nCountA {}, nThrQ {}, nThrA {}, nEv {};
        double sumDiffPads {};
        for(int ev = 0; ev < 3000; ev++)
        {
            auto& kin = ip == 0 ? kp : kd;
            double thLab {}, T {};
            // invert kinematics by scanning theta_CM
            for(int it = 0; it < 100; it++)
            {
                double thCM = gRandom->Uniform(0, TMath::Pi());
                kin.ComputeRecoilKinematics(thCM, 0);
                thLab = kin.GetTheta3Lab() * TMath::RadToDeg();
                T = kin.GetT3Lab();
                if((ip == 0 && thLab > 130 && thLab < 170) || (ip == 1 && thLab > 76 && thLab < 84))
                    break;
                T = -1;
            }
            if(T <= 0)
                continue;
            double ph = gRandom->Uniform(16, 160) * TMath::DegToRad() * (gRandom->Uniform() < 0.5 ? 1 : -1);
            double th = thLab * TMath::DegToRad();
            XYZVector dir {std::cos(th), std::sin(th) * std::sin(ph), std::sin(th) * std::cos(ph)};
            XYZPoint vtx {gRandom->Uniform(30, 220), 128, 110};
            double R = srim->EvalRange(ip == 0 ? "p" : "d", T);
            std::map<voxelKey, ActRoot::Voxel> vm;
            std::vector<XYZPoint> dummy;
            FineMap fm;
            DivideTrackInSegments(srim, R, dir, vtx, 2.0, 5, vm, dummy, tpc, ip == 0 ? "p" : "d", &fm);
            auto pads = Pads(fm);
            if(pads.empty())
                continue;
            nEv++;
            int nq {}, na {};
            double uz = std::abs(dir.Z());
            for(auto& p : pads)
            {
                h2->Fill(p.q * kCalib, p.a * kCalib);
                pr->Fill(uz, p.a / p.q);
                if(p.q > 3e4)
                    nq++;
                if(p.a > 3e4)
                    na++;
                if(p.q * kCalib >= kThrVoxel)
                    nThrQ++;
                if(std::min(p.a * kCalib, kSatADC) >= kThrVoxel)
                    nThrA++;
            }
            nCountQ += nq;
            nCountA += na;
            sumDiffPads += nq - na;
        }
        std::cout << (ip == 0 ? "p" : "d") << ": events " << nEv << "  <pads trigger integrated> = " << double(nCountQ) / nEv
                  << "  <pads trigger amplitude> = " << double(nCountA) / nEv << "  <diff> = " << sumDiffPads / nEv
                  << " | pads >= 60: integrated " << double(nThrQ) / nEv << " amplitude " << double(nThrA) / nEv << '\n';
        c4->cd(1 + ip);
        gPad->SetLogz();
        h2->Draw("colz");
        auto* ld = new TLine(0, 0, 6000, 6000);
        ld->SetLineStyle(2);
        ld->Draw();
        auto* ls = new TLine(0, kSatADC, 6000, kSatADC);
        ls->SetLineColor(kRed);
        ls->Draw();
        auto* lt = new TLatex();
        lt->SetTextSize(0.035);
        lt->SetTextColor(kRed);
        lt->DrawLatex(300, kSatADC + 120, "saturacion 3700 (solo lectura)");
        lt->SetTextColor(kBlack);
        lt->DrawLatex(300, 5500, Form("umbral trigger 3#upoint10^{4} e#times g = %.0f u.; umbral voxel 60 u.", thrU));
        c4->cd(3 + ip);
        pr->SetMinimum(0);
        pr->SetMaximum(1.05);
        pr->SetMarkerStyle(20);
        pr->Draw();
    }
    c4->SaveAs((odir + "get_impl_pads.png").c_str());

    // ---------------- fig 6: longitudinal diffusion ----------------
    auto* c6 = new TCanvas("c6", "diffL", 1300, 900);
    c6->Divide(2, 2);
    // (a) flat pad, Q = 1e5 deposited at one drift distance, with and without sigma_L (electrons smeared in z)
    {
        c6->cd(1);
        const double zDep {235}, Q {1e5};
        const int nEl {20000};
        double sL = gDiffT * std::sqrt(zDep);
        std::map<int, double> s0, s1;
        for(int e = 0; e < nEl; e++)
        {
            double z0 = zDep + gRandom->Uniform(-0.7, 0.7); // flat track: about 2 buckets
            s0[(int)std::floor(z0 / kDzFine)] += Q / nEl;
            s1[(int)std::floor(gRandom->Gaus(z0, sL) / kDzFine)] += Q / nEl;
        }
        int m0 = s0.begin()->first - 10;
        auto mk = [&](const std::map<int, double>& sr, const char* n, bool sig)
        {
            auto* h = new TH1D(n, "", 70, 0, 70);
            for(auto& [m, q] : sr)
                if(!sig)
                    h->Fill(m - m0 + 0.5, q);
                else
                    for(size_t k = 0; k < g.h.size(); k++)
                        h->Fill(m - m0 + k + 0.5, q * g.h[k]);
            return h;
        };
        auto* q0 = mk(s0, "q0", false);
        auto* q1 = mk(s1, "q1", false);
        auto* g0 = mk(s0, "g0", true);
        auto* g1 = mk(s1, "g1", true);
        double a0 = GETPeak(s0).first, a1 = GETPeak(s1).first;
        g0->SetTitle(Form("Traza plana a z = %.0f mm del plano de pads (#sigma_{L} = %.2f mm);time bucket relativo (0.71 mm);carga [e #times gain]", zDep, sL));
        g0->SetLineColor(kRed);
        g0->SetLineWidth(2);
        g1->SetLineColor(kMagenta + 2);
        g1->SetLineWidth(2);
        g1->SetLineStyle(2);
        q0->SetFillColor(kAzure - 9);
        q1->SetLineColor(kGreen + 3);
        q1->SetLineWidth(2);
        g0->SetMaximum(1.15 * g0->GetMaximum());
        g0->Draw("hist");
        q0->Draw("hist same");
        q1->Draw("hist same");
        g0->Draw("hist same");
        g1->Draw("hist same");
        auto* l = new TLegend(0.5, 0.55, 0.89, 0.88);
        l->AddEntry(q0, "carga por bucket, #sigma_{L} = 0", "f");
        l->AddEntry(q1, "carga por bucket, #sigma_{L} = #sigma_{T}", "l");
        l->AddEntry(g0, Form("senal GET, #sigma_{L} = 0: A/Q = %.3f", a0 / Q), "l");
        l->AddEntry(g1, Form("senal GET, #sigma_{L} = #sigma_{T}: A/Q = %.3f", a1 / Q), "l");
        l->Draw();
        std::cout << "diffL flat pad z = " << zDep << ": A/Q " << a0 / Q << " -> " << a1 / Q << '\n';
    }
    // (b) A/Q vs drift distance for a flat pad and for pads with dz = 4 and 10 mm, sigma_L = 0.06 sqrt(z)
    {
        c6->cd(2);
        auto* mg = new TMultiGraph();
        std::vector<std::pair<double, int>> cfg {{1.4, kRed}, {4, kBlue}, {10, kGreen + 2}};
        auto* l = new TLegend(0.15, 0.42, 0.6, 0.66);
        for(auto [dz, col] : cfg)
        {
            for(int withL = 0; withL < 2; withL++)
            {
                auto* gg = new TGraph();
                for(double z = 10; z <= 260; z += 10)
                {
                    double sL = withL ? gDiffT * std::sqrt(z) : 0;
                    std::map<int, double> sr;
                    const int nEl {40000};
                    for(int e = 0; e < nEl; e++)
                    {
                        double z0 = z + gRandom->Uniform(-dz / 2, dz / 2);
                        sr[(int)std::floor((sL > 0 ? gRandom->Gaus(z0, sL) : z0) / kDzFine)] += 1. / nEl;
                    }
                    gg->AddPoint(z, GETPeak(sr).first);
                }
                gg->SetLineColor(col);
                gg->SetLineWidth(2);
                gg->SetLineStyle(withL ? 1 : 2);
                mg->Add(gg, "L");
                l->AddEntry(gg, Form("#Deltaz = %.1f mm, %s", dz, withL ? "#sigma_{L} = #sigma_{T}" : "#sigma_{L} = 0"), "l");
            }
        }
        mg->SetTitle("A/Q de un pad frente a la distancia de deriva;z (distancia al plano de pads) [mm];A / Q");
        mg->Draw("A");
        mg->GetYaxis()->SetRangeUser(0.7, 1.01);
        l->Draw();
    }
    // (c, d) L1 tracks with and without sigma_L: <A/Q> vs |u_z| and pad counts (kCalib from the GET amplitude)
    for(int ip = 0; ip < 2; ip++)
    {
        c6->cd(3 + ip);
        auto& kin = ip == 0 ? kp : kd;
        std::vector<TProfile*> prs;
        for(int withL = 0; withL < 2; withL++)
        {
            gOpts.diffL = withL;
            gOpts.calibAmp = true;
            double kc = CalibrateGain(srim, 3000) * kQScale;
            gOpts.calibAmp = false;
            double kcInt = CalibrateGain(srim, 3000) * kQScale;
            auto* pr = new TProfile(Form("prL_%d_%d", ip, withL), "", 20, 0, 1);
            gRandom->SetSeed(777 + ip); // same tracks with and without sigma_L (paired comparison)
            PolyaGen().seed(777 + ip);
            int nA {}, nQ {}, n60 {}, n60int {}, nEv {};
            for(int ev = 0; ev < 3000; ev++)
            {
                double thLab {}, T {-1};
                for(int it = 0; it < 100; it++)
                {
                    kin.ComputeRecoilKinematics(gRandom->Uniform(0, TMath::Pi()), 0);
                    thLab = kin.GetTheta3Lab() * TMath::RadToDeg();
                    T = kin.GetT3Lab();
                    if((ip == 0 && thLab > 130 && thLab < 170) || (ip == 1 && thLab > 76 && thLab < 84))
                        break;
                    T = -1;
                }
                if(T <= 0)
                    continue;
                double ph = gRandom->Uniform(16, 160) * TMath::DegToRad() * (gRandom->Uniform() < 0.5 ? 1 : -1);
                double th = thLab * TMath::DegToRad();
                XYZVector dir {std::cos(th), std::sin(th) * std::sin(ph), std::sin(th) * std::cos(ph)};
                XYZPoint vtx {gRandom->Uniform(30, 220), 128, 110};
                double R = srim->EvalRange(ip == 0 ? "p" : "d", T);
                std::map<voxelKey, ActRoot::Voxel> vm;
                std::vector<XYZPoint> dummy;
                FineMap fm;
                DivideTrackInSegments(srim, R, dir, vtx, 2.0, 5, vm, dummy, tpc, ip == 0 ? "p" : "d", &fm);
                auto pads = Pads(fm);
                if(pads.empty())
                    continue;
                nEv++;
                for(auto& p : pads)
                {
                    pr->Fill(std::abs(dir.Z()), p.a / p.q);
                    nA += p.a > 3e4;
                    nQ += p.q > 3e4;
                    n60 += std::min(p.a * kc, kSatADC) >= kThrVoxel;
                    n60int += std::min(p.a * kcInt, kSatADC) >= kThrVoxel;
                }
            }
            std::cout << "diffL " << withL << (ip == 0 ? " p" : " d") << ": kCalib(amp) = " << kc << " kCalib(int) = " << kcInt
                      << " | <pads> trigger integrated " << double(nQ) / nEv << " amplitude " << double(nA) / nEv
                      << " | pads >= 60 (amplitude, kCalib amp) " << double(n60) / nEv << " (kCalib int) " << double(n60int) / nEv
                      << " | <A/Q> all pads " << pr->GetMean(2) << '\n';
            prs.push_back(pr);
        }
        gOpts.diffL = false;
        prs[0]->SetTitle(Form("%s;|u_{z}| de la traza;<A/Q> por pad", ip == 0 ? "protones tipo g0 (#theta_{lab} 130-170#circ), vertice a z = 110 mm" : "deuterones tipo (d,d) (#theta_{lab} 76-84#circ), vertice a z = 110 mm"));
        prs[0]->SetMinimum(0.7);
        prs[0]->SetMaximum(1.02);
        prs[0]->SetMarkerStyle(24);
        prs[0]->Draw();
        prs[1]->SetMarkerStyle(20);
        prs[1]->SetMarkerColor(kMagenta + 2);
        prs[1]->SetLineColor(kMagenta + 2);
        prs[1]->Draw("same");
        auto* l = new TLegend(0.15, 0.15, 0.45, 0.27);
        l->AddEntry(prs[0], "#sigma_{L} = 0", "p");
        l->AddEntry(prs[1], "#sigma_{L} = #sigma_{T}", "p");
        l->Draw();
    }
    c6->SaveAs((odir + "get_impl_diffL.png").c_str());
}
