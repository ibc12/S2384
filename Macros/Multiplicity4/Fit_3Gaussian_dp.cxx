#include "ROOT/RDataFrame.hxx"

#include "TCanvas.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TROOT.h"
#include "TString.h"

#include <iostream>
#include <string>

#include "../../Fits/Histos.h"
#include "../../PrettyStyle.C"

// Ajuste a 3 gaussianas del espectro de Ex de 7Li(d,p) en multiplicidad 4,
// usando solo los eventos de silicio (layers l0, r0, f0; se excluye L1)
void Fit_3Gaussian_dp(double fitMin = 5.8, double fitMax = 9.0, bool savePlots = true)
{
    PrettyStyle(false);

    std::string beam {"7Li"};
    std::string target {"d"};
    std::string light {"p"};

    TString infile = TString::Format("./Outputs/ExM4_%s_%s_%s.root", beam.c_str(), target.c_str(), light.c_str());
    ROOT::RDataFrame df("Final_Tree", infile.Data());

    // Solo eventos de silicio
    auto dfSil = df.Filter([](const std::string& layer) { return layer != "L1"; }, {"Layer"});
    auto hEx {dfSil.Histo1D(S2384Fit::Exdp_7Li, "Ex")};
    auto* h {(TH1D*)hEx->Clone("hExSilM4")};
    h->SetTitle("^{7}Li(d,p) M4, silicon events");
    std::cout << "Silicon events: " << h->GetEntries() << '\n';

    // Funcion: suma de 3 gaussianas [amp, mean, sigma] x 3
    auto* f {new TF1("f3g", "gaus(0) + gaus(3) + gaus(6)", fitMin, fitMax)};
    const double means[3] {6.7, 7.4, 8.2};
    const double sigmaInit {0.25};
    for(int i = 0; i < 3; i++)
    {
        f->SetParameter(3 * i, h->GetBinContent(h->FindBin(means[i])));
        f->SetParLimits(3 * i, 0, 1e4);
        f->SetParameter(3 * i + 1, means[i]);
        f->SetParLimits(3 * i + 1, means[i] - 0.4, means[i] + 0.4);
        f->SetParameter(3 * i + 2, sigmaInit);
        f->SetParLimits(3 * i + 2, 0.05, 0.8);
        f->SetParName(3 * i, TString::Format("Amp%d", i));
        f->SetParName(3 * i + 1, TString::Format("Mean%d", i));
        f->SetParName(3 * i + 2, TString::Format("Sigma%d", i));
    }
    // Likelihood: pocas cuentas por bin
    auto res {h->Fit(f, "LRS0")};

    // Componentes
    int colors[3] {kRed, kBlue, kGreen + 2};
    TF1* comps[3];
    auto* leg {new TLegend(0.15, 0.6, 0.45, 0.88)};
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    const double binW {h->GetBinWidth(1)};
    std::cout << "---- Results ----\n";
    for(int i = 0; i < 3; i++)
    {
        comps[i] = new TF1(TString::Format("g%d", i), "gaus", fitMin, fitMax);
        for(int p = 0; p < 3; p++)
            comps[i]->SetParameter(p, f->GetParameter(3 * i + p));
        comps[i]->SetLineColor(colors[i]);
        comps[i]->SetLineStyle(2);
        double amp {f->GetParameter(3 * i)};
        double sig {f->GetParameter(3 * i + 2)};
        double counts {amp * sig * TMath::Sqrt(2 * TMath::Pi()) / binW};
        std::cout << "Peak " << i << ": Ex = " << f->GetParameter(3 * i + 1) << " +/- " << f->GetParError(3 * i + 1)
                  << " MeV, sigma = " << sig << " +/- " << f->GetParError(3 * i + 2) << " MeV, counts ~ " << counts
                  << '\n';
        leg->AddEntry(comps[i], TString::Format("E_{x} = %.2f MeV", f->GetParameter(3 * i + 1)), "l");
    }
    std::cout << "chi2/ndf = " << f->GetChisquare() << "/" << f->GetNDF() << '\n';

    auto* c {new TCanvas("cFit3G", "Ex dp M4 silicon, 3 gaussians", 800, 600)};
    h->GetXaxis()->SetRangeUser(-1, 10);
    h->Draw("e");
    f->SetLineColor(kMagenta);
    f->SetNpx(1000);
    f->Draw("same");
    for(auto* g : comps)
    {
        g->SetNpx(1000);
        g->Draw("same");
    }
    leg->AddEntry(f, "Total", "l");
    leg->Draw();

    if(savePlots)
        c->SaveAs(TString::Format("../../Figures/ex_sil_M4_3gaus_%s_%s_%s.png", beam.c_str(), target.c_str(),
                                  light.c_str()));
}
