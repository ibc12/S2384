#include "ActMergerData.h"

#include "ROOT/RDataFrame.hxx"

#include "TLine.h"
#include "TROOT.h"

#include "FitInterface.h"
#include "FitModel.h"
#include "FitRunner.h"
#include "FitUtils.h"
#include "Interpolators.h"

#include <cmath>
#include <string>
#include <vector>

#include "../../Fits/Histos.h"
#include "../../PrettyStyle.C"

void ScanCountsDependencyOnAngleInInterval()
{
    PrettyStyle(false, false);
    ROOT::EnableImplicitMT();

    // Analysis
    ROOT::RDataFrame df {"Final_Tree", "../../PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root"};
    auto def {df.Filter([](ActRoot::MergerData& m) { return m.fLight.IsFilled() == true; }, {"MergerData"})};

    // ---- Configuración ----
    const double thetaMin {29};
    const double thetaMax {64};
    const double thetaStep {10};
    const double exLow {-0.5}; // ventana en Ex alrededor del pico (MeV)
    const double exUp {0.5};
    const double dTheta {1}; // subintervalo para el histograma de cuentas (grados)

    // Intervalos angulares (el último se recorta a thetaMax)
    std::vector<std::pair<double, double>> ints;
    for(double lo = thetaMin; lo < thetaMax; lo += thetaStep)
        ints.push_back({lo, std::min(lo + thetaStep, thetaMax)});

    // ---- Booking (todo lazy) ----
    auto hEx {def.Histo1D(S2384Fit::Exdp_7Li, "Ex")};

    // Eventos dentro de la ventana de Ex
    auto defPeak {def.Filter(Form("Ex >= %f && Ex <= %f", exLow, exUp))};

    std::vector<ROOT::RDF::RResultPtr<TH1D>> hsEx; // Ex por intervalo angular
    std::vector<ROOT::RDF::RResultPtr<TH1D>> hsTh; // cuentas vs ThetaCM (bines de 1 deg)
    for(int i = 0; i < (int)ints.size(); i++)
    {
        auto [lo, hi] {ints[i]};

        // Espectro de Ex en el intervalo (mismo binning que el global)
        auto model {S2384Fit::Exdp_7Li};
        model.fName = Form("hEx_%d", i);
        model.fTitle = Form("Ex, #theta_{CM} #in [%.0f, %.0f);E_{x} [MeV];Counts", lo, hi);
        hsEx.push_back(def.Filter(Form("ThetaCM >= %f && ThetaCM < %f", lo, hi)).Histo1D(model, "Ex"));

        // Cuentas del pico por subintervalo de 1 grado
        int nbins {(int)std::round((hi - lo) / dTheta)};
        hsTh.push_back(defPeak.Histo1D(
            {Form("hTh_%d", i),
             Form("Ex #in [%.1f, %.1f] MeV, #theta_{CM} #in [%.0f, %.0f);#theta_{CM} [#circ];Counts / %.0f#circ", exLow,
                  exUp, lo, hi, dTheta),
             nbins, lo, hi},
            "ThetaCM"));
    }

    // ---- Plots ----
    // 1) Espectro global
    auto* c0 {new TCanvas("c0", "Ex total")};
    hEx->SetTitle(";E_{x} [MeV];Counts");
    hEx->DrawClone();

    // 2) Ex por intervalo angular
    auto* c1 {new TCanvas("c1", "Ex por intervalo angular", 1400, 900)};
    c1->DivideSquare(ints.size());
    for(int i = 0; i < (int)hsEx.size(); i++)
    {
        c1->cd(i + 1);
        hsEx[i]->DrawClone();
    }

    // 3) Cuentas del pico vs ThetaCM, un histograma por intervalo
    auto* c2 {new TCanvas("c2", "Cuentas en [-0.5, 0.5] MeV vs ThetaCM", 1400, 900)};
    c2->DivideSquare(ints.size());
    for(int i = 0; i < (int)hsTh.size(); i++)
    {
        c2->cd(i + 1);
        auto* h {(TH1D*)hsTh[i]->DrawClone("E")}; // barras de error ~ sqrt(N)
        h->SetMinimum(0);

        // Línea punteada en el valor medio de cuentas por bin
        double mean {h->Integral() / h->GetNbinsX()};
        auto* line {new TLine(h->GetXaxis()->GetXmin(), mean, h->GetXaxis()->GetXmax(), mean)};
        line->SetLineStyle(3); // 2 = discontinua, 3 = punteada
        line->SetLineWidth(2);
        line->SetLineColor(kRed);
        line->Draw("same");

        std::cout << "[" << ints[i].first << ", " << ints[i].second << ") deg -> " << hsTh[i]->GetEntries()
                  << " cuentas en Ex in [" << exLow << ", " << exUp << "], media/bin = " << mean << '\n';
    }

    Interpolators::Efficiency eff;
    eff.Add("g0", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_0_pPS_0.root", "effCMside");
    eff.Scale(0.946);
    eff.Draw();
    // 4) Eficiencia por intervalo angular, en un solo canvas
    auto* teff {eff.GetTEfficiency("g0")};

    auto* c3 {new TCanvas("c3", "Eficiencia por intervalo angular", 1400, 900)};
    c3->DivideSquare(ints.size());
    for(int i = 0; i < (int)ints.size(); i++)
    {
        auto [lo, hi] {ints[i]};
        double center {0.5 * (lo + hi)};
        double effCenter {teff->GetEfficiency(teff->FindFixBin(center))};

        // Gráfica de la eficiencia (con sus errores) y rango en Y a partir de los puntos del intervalo
        auto* g {teff->CreateGraph()};
        double ymax {0};
        for(int p = 0; p < g->GetN(); p++)
        {
            double x, y;
            g->GetPoint(p, x, y);
            if(x >= lo && x <= hi)
                ymax = std::max(ymax, y + g->GetErrorYhigh(p));
        }

        c3->cd(i + 1);
        gPad->DrawFrame(
            lo, 0, hi, 1.2 * ymax,
            Form("#theta_{CM} #in [%.0f, %.0f), #varepsilon(%.1f#circ) = %.3f;#theta_{CM} [#circ];Efficiency", lo, hi,
                 center, effCenter));
        g->Draw("P same");

        // Línea roja en la eficiencia del valor central del intervalo
        auto* line {new TLine(lo, effCenter, hi, effCenter)};
        line->SetLineColor(kRed);
        line->SetLineWidth(2);
        line->Draw();
    }
}