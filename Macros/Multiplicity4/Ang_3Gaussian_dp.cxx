#include "ROOT/RDataFrame.hxx"

#include "TCanvas.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TMath.h"
#include "TMultiGraph.h"
#include "TROOT.h"
#include "TString.h"

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "../../Fits/Histos.h"
#include "../../PrettyStyle.C"

// Distribucion angular (cuentas vs ThetaCM) de los 3 picos del espectro 7Li(d,p) en M4, solo eventos de silicio.
// 1) Ajuste global a 3 gaussianas -> medias y sigmas
// 2) En cada intervalo de ThetaCM se ajusta el Ex con medias y sigmas fijas; solo las amplitudes libres
// NOTA: son cuentas, sin corregir por eficiencia ni normalizar a seccion eficaz
namespace
{
TF1* Build3G(const TString& name, double fitMin, double fitMax)
{
    auto* f {new TF1(name, "gaus(0) + gaus(3) + gaus(6)", fitMin, fitMax)};
    for(int i = 0; i < 3; i++)
    {
        f->SetParName(3 * i, TString::Format("Amp%d", i));
        f->SetParName(3 * i + 1, TString::Format("Mean%d", i));
        f->SetParName(3 * i + 2, TString::Format("Sigma%d", i));
    }
    return f;
}
} // namespace

void Ang_3Gaussian_dp(double thetaMin = 40, double thetaMax = 90, double thetaStep = 12.5, double fitMin = 5.8,
                      double fitMax = 9.0, bool savePlots = true)
{
    PrettyStyle(false);

    std::string beam {"7Li"};
    std::string target {"d"};
    std::string light {"p"};

    TString infile = TString::Format("./Outputs/ExM4_%s_%s_%s.root", beam.c_str(), target.c_str(), light.c_str());
    ROOT::RDataFrame df("Final_Tree", infile.Data());
    auto dfSil = df.Filter([](const std::string& layer) { return layer != "L1"; }, {"Layer"});

    // ---- 1) Ajuste global ----
    auto hGlobal {dfSil.Histo1D(S2384Fit::Exdp_7Li, "Ex")};
    const double binW {hGlobal->GetBinWidth(1)};
    auto* fg {Build3G("fGlobal", fitMin, fitMax)};
    const double meansInit[3] {6.7, 7.4, 8.2};
    for(int i = 0; i < 3; i++)
    {
        fg->SetParameter(3 * i, hGlobal->GetBinContent(hGlobal->FindBin(meansInit[i])));
        fg->SetParLimits(3 * i, 0, 1e4);
        fg->SetParameter(3 * i + 1, meansInit[i]);
        fg->SetParLimits(3 * i + 1, meansInit[i] - 0.4, meansInit[i] + 0.4);
        fg->SetParameter(3 * i + 2, 0.25);
        fg->SetParLimits(3 * i + 2, 0.05, 0.8);
    }
    hGlobal->Fit(fg, "LRQ0");
    double means[3], sigmas[3];
    std::cout << "---- Global fit ----\n";
    for(int i = 0; i < 3; i++)
    {
        means[i] = fg->GetParameter(3 * i + 1);
        sigmas[i] = fg->GetParameter(3 * i + 2);
        std::cout << "Peak " << i << ": Ex = " << means[i] << " MeV, sigma = " << sigmas[i] << " MeV\n";
    }

    // ---- 2) Intervalos en ThetaCM ----
    std::vector<double> thetaLow;
    for(double t = thetaMin; t < thetaMax - 1e-6; t += thetaStep)
        thetaLow.push_back(t);
    const int nIv {(int)thetaLow.size()};

    std::vector<ROOT::RDF::RResultPtr<TH1D>> hIvs;
    for(int j = 0; j < nIv; j++)
    {
        double lo {thetaLow[j]};
        double hi {lo + thetaStep};
        auto model {S2384Fit::Exdp_7Li};
        model.fName = TString::Format("hEx_iv%d", j);
        model.fTitle = TString::Format("#theta_{CM} #in [%.1f, %.1f)#circ;E_{x} [MeV];Counts / %.0f keV", lo, hi,
                                       binW * 1000);
        hIvs.push_back(dfSil.Filter([lo, hi](double theta) { return lo <= theta && theta < hi; }, {"ThetaCM"})
                           .Histo1D(model, "Ex"));
    }

    std::vector<TGraphErrors*> gs(3);
    int colors[3] {kRed, kBlue, kGreen + 2};
    for(int i = 0; i < 3; i++)
    {
        gs[i] = new TGraphErrors;
        gs[i]->SetTitle(TString::Format("E_{x} = %.2f MeV", means[i]));
        gs[i]->SetMarkerStyle(20 + i);
        gs[i]->SetMarkerColor(colors[i]);
        gs[i]->SetLineColor(colors[i]);
        gs[i]->SetLineWidth(2);
    }

    auto* cIvs {new TCanvas("cAngIvs", "Ex fits per ThetaCM interval", 1200, 800)};
    cIvs->DivideSquare(nIv);
    std::ofstream out(
        TString::Format("./Outputs/Ang_3Gaussian_M4_%s_%s_%s.dat", beam.c_str(), target.c_str(), light.c_str()).Data());
    out << "# ThetaCM_center  ThetaCM_halfWidth  N0  eN0  N1  eN1  N2  eN2  (counts, no efficiency correction)\n";
    std::cout << "---- Angular distribution (counts) ----\n";
    for(int j = 0; j < nIv; j++)
    {
        auto* h {(TH1D*)hIvs[j]->Clone()};
        auto* f {Build3G(TString::Format("f_iv%d", j), fitMin, fitMax)};
        for(int i = 0; i < 3; i++)
        {
            f->SetParameter(3 * i, std::max(1., h->GetBinContent(h->FindBin(means[i]))));
            f->SetParLimits(3 * i, 0, 1e4);
            f->FixParameter(3 * i + 1, means[i]);
            f->FixParameter(3 * i + 2, sigmas[i]);
        }
        h->Fit(f, "LRQ0");

        double center {thetaLow[j] + thetaStep / 2};
        out << center << " " << thetaStep / 2;
        std::cout << "ThetaCM = " << center << " deg:";
        for(int i = 0; i < 3; i++)
        {
            double norm {sigmas[i] * TMath::Sqrt(2 * TMath::Pi()) / binW};
            double N {f->GetParameter(3 * i) * norm};
            double eN {f->GetParError(3 * i) * norm};
            gs[i]->SetPoint(j, center, N);
            gs[i]->SetPointError(j, thetaStep / 2, eN);
            out << " " << N << " " << eN;
            std::cout << "  N" << i << " = " << N << " +/- " << eN;
        }
        out << '\n';
        std::cout << '\n';

        cIvs->cd(j + 1);
        h->GetXaxis()->SetRangeUser(4, 10);
        h->Draw("e");
        f->SetLineColor(kMagenta);
        f->SetNpx(500);
        f->DrawClone("same");
        for(int i = 0; i < 3; i++)
        {
            auto* g {new TF1(TString::Format("g_iv%d_%d", j, i), "gaus", fitMin, fitMax)};
            g->SetParameters(f->GetParameter(3 * i), means[i], sigmas[i]);
            g->SetLineColor(colors[i]);
            g->SetLineStyle(2);
            g->SetNpx(500);
            g->Draw("same");
        }
    }
    out.close();

    auto* mg {new TMultiGraph};
    mg->SetTitle("^{7}Li(d,p) M4, silicon events;#theta_{CM} [#circ];Counts");
    for(auto* g : gs)
        mg->Add(g, "pe");
    auto* cAng {new TCanvas("cAng", "Angular distribution 3 peaks", 800, 600)};
    mg->Draw("a");
    mg->SetMinimum(0);
    cAng->BuildLegend(0.65, 0.7, 0.88, 0.88);

    if(savePlots)
    {
        cIvs->SaveAs(TString::Format("../../Figures/ang_ivs_sil_M4_3gaus_%s_%s_%s.png", beam.c_str(), target.c_str(),
                                     light.c_str()));
        cAng->SaveAs(TString::Format("../../Figures/ang_sil_M4_3gaus_%s_%s_%s.png", beam.c_str(), target.c_str(),
                                     light.c_str()));
    }
}
