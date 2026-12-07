// ============================================================================
// TestGammaConvolutionLDependent.C  (version corregida)
//
// CAMBIOS respecto a la version anterior:
//  1. InitGammaL: la penetrabilidad usa Er - s (energia de la resonancia medida
//     desde el umbral), igual que Ed = Ex - s. Ahora Gamma(Er) = Gamma0.
//     Antes, con Er = 6 y l = 2, Gamma(Er) era ~0.42*Gamma0.
//  2. Convolucion manual: la gaussiana solo pesa en +-6 sigma, asi que se integra
//     solo en esa ventana (antes: 15000 puntos sobre todo el rango en cada x).
//  3. TF1Convolution: se construye UNA vez (antes se creaban un TF1, un
//     TF1Convolution y una FFT de 20000 puntos por cada x, sin delete) y se
//     evalua en todos los x. Rango ampliado a [-2, 12] porque Emax llegaba a 9
//     y la FFT tiene artefactos en el borde del rango.
//  4. Voigt(Gamma(E)): se anula bajo el umbral. TMath::Voigt con lg = 0
//     devuelve una gaussiana centrada en Er, que daba cuentas espurias justo
//     bajo el umbral. Ya no se llama "INCORRECT": es una aproximacion
//     (anchura congelada en el punto de evaluacion), valida lejos del umbral.
//  5. Titulos con el valor real de l (decian l=1 con l=2).
//  6. Tiempos por metodo con TStopwatch. Includes que faltaban.
//
// Uso:  root -l TestGammaConvolutionLDependent.C+
// ============================================================================
#include "TCanvas.h"
#include "TF1.h"
#include "TF1Convolution.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TMultiGraph.h"
#include "TStopwatch.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <vector>

// ============================================================================
// Gamma(E) dependiente de l (factor de penetrabilidad)
//   Ex : energia de excitacion donde se evalua
//   Er : posicion del pico en Ex (absoluta); internamente se usa Er - s
// ============================================================================
std::function<double(double, double)> InitGammaL(int l, double s, double mu, double R)
{
    std::function<double(double, double)> ret;
    const double hbar = 197.3269804; // MeV*fm

    if(l == 0)
    {
        ret = [s](double Ex, double Er)
        {
            const double Ed = Ex - s;
            if(Ed <= 0)
                return 0.0; // Debajo del threshold
            const double Erd = Er - s;
            if(Erd <= 0)
                throw std::runtime_error("InitGammaL(): Er must be above threshold");
            return std::pow(Ed / Erd, 0.5);
        };
    }
    else if(l == 1)
    {
        ret = [hbar, s, mu, R](double Ex, double Er)
        {
            const double Ed = Ex - s;
            if(Ed <= 0)
                return 0.0;
            const double Erd = Er - s;
            if(Erd <= 0)
                throw std::runtime_error("InitGammaL(): Er must be above threshold");

            return std::pow(Ed / Erd, 1.5) * (2 * Ed / (Erd + Ed)) * (1. + (2. * mu * Erd * R * R) / (hbar * hbar)) /
                   (1. + (2. * mu * Ed * R * R) / (hbar * hbar));
        };
    }
    else if(l == 2)
    {
        ret = [hbar, s, mu, R](double Ex, double Er)
        {
            const double Ed = Ex - s;
            if(Ed <= 0)
                return 0.0;
            const double Erd = Er - s;
            if(Erd <= 0)
                throw std::runtime_error("InitGammaL(): Er must be above threshold");

            return std::pow(Ed / Erd, 2.5) * (2 * Ed / (Erd + Ed)) *
                   (9. + (6. * mu * Erd * R * R) / (hbar * hbar) +
                    std::pow((2. * mu * Erd * R * R) / (hbar * hbar), 2)) /
                   (9. + (6. * mu * Ed * R * R) / (hbar * hbar) + std::pow((2. * mu * Ed * R * R) / (hbar * hbar), 2));
        };
    }
    else
    {
        throw std::runtime_error("InitGammaL(): only l = 0, 1, 2 implemented");
    }
    return ret;
}

// ============================================================================
// Breit-Wigner con threshold y Gamma(E)   (Gamma = FWHM)
// ============================================================================
double
EvalBreitWigner(double Ex, double Er, double Gamma0, double s, const std::function<double(double, double)>& gammaFunc)
{
    const double Ed = Ex - s;

    // Si estamos debajo del threshold, BW = 0
    if(Ed <= 0)
        return 0.0;

    // Gamma dependiente de energia (evaluada en Ex)
    const double Gamma = Gamma0 * gammaFunc(Ex, Er);

    const double denominator = std::pow(Ex - Er, 2) + std::pow(Gamma / 2.0, 2);
    return (Gamma / (2.0 * TMath::Pi())) / denominator;
}

// ============================================================================
// Convolucion manual BW(Gamma(E')) (x) Gauss, integrando solo en +-6 sigma
// ============================================================================
double EvalCorrectConvolution(double x, double Er, double sigma, double Gamma0, double s,
                              const std::function<double(double, double)>& gammaFunc)
{
    const double nSig = 6.0;    // la gaussiana no pesa fuera de +-6 sigma
    const double dxMax = 0.001; // MeV; bajar si Gamma0 < ~0.02 MeV

    // El BW es 0 bajo el umbral, no hace falta integrar ahi
    const double lo = std::max(s, x - nSig * sigma);
    const double hi = x + nSig * sigma;
    if(hi <= lo)
        return 0.0;

    const int n = static_cast<int>(std::ceil((hi - lo) / dxMax));
    const double dx = (hi - lo) / n;

    double result = 0.0;
    for(int i = 0; i < n; i++)
    {
        const double xPrime = lo + (i + 0.5) * dx;
        const double bw = EvalBreitWigner(xPrime, Er, Gamma0, s, gammaFunc);
        const double gauss = TMath::Gaus(x, xPrime, sigma, true); // normalizada
        result += bw * gauss * dx;
    }
    return result;
}

// ============================================================================
// Aproximacion: Voigt con Gamma(x) "congelada" en el punto de evaluacion.
// Se anula bajo el umbral (TMath::Voigt con lg = 0 devolveria una gaussiana).
// ============================================================================
double EvalVoigtGammaE(double x, double Er, double sigma, double Gamma0, double s,
                       const std::function<double(double, double)>& gammaFunc)
{
    if(x - s <= 0)
        return 0.0;
    const double gamma = Gamma0 * gammaFunc(x, Er);
    return TMath::Voigt(x - Er, sigma, gamma);
}

// ============================================================================
// MAIN MACRO
// ============================================================================
void TestGammaConvolutionLDependent()
{
    std::cout << "\n========================================" << std::endl;
    std::cout << "Comparing manual vs ROOT vs Voigt(Gamma(E))" << std::endl;
    std::cout << "for Gamma(E) dependent resonance" << std::endl;
    std::cout << "========================================\n" << std::endl;

    // Parámetros físicos para 7Li(d,p)
    const double Sn = 2.03262;                                             // MeV - threshold energy
    const double Er = 3.;                                                  // MeV - resonance energy (Ex)
    const double Gamma0 = 1.24;                                            // MeV - width at the peak
    const double sigma = 0.14;                                             // MeV - experimental resolution
    const double mu = 7 * 1. / (7 + 1) * 931.5;                            // MeV/c^2 - reduced mass
    const double R = (std::pow(7, 1. / 3.) + std::pow(1, 1. / 3.)) * 1.25; // fm - interaction radius
    const int l = 2;                                                       // angular momentum

    std::cout << "Physical parameters:" << std::endl;
    std::cout << "  Sn (threshold) = " << Sn << " MeV" << std::endl;
    std::cout << "  Er (resonance) = " << Er << " MeV" << std::endl;
    std::cout << "  Gamma0         = " << Gamma0 << " MeV" << std::endl;
    std::cout << "  sigma          = " << sigma << " MeV" << std::endl;
    std::cout << "  l              = " << l << std::endl;
    std::cout << "  mu             = " << mu << " MeV/c^2" << std::endl;
    std::cout << "  R              = " << R << " fm" << std::endl;

    auto gammaFunc = InitGammaL(l, Sn, mu, R);
    std::cout << "  Gamma(Er)/Gamma0 = " << gammaFunc(Er, Er) << "  (must be 1)" << std::endl;

    // ------------------------------------------------------------------------
    // TF1Convolution: se construye UNA vez
    // ------------------------------------------------------------------------
    const double xMin = -2., xMax = 12.;

    auto bwLambda = [Er, Gamma0, Sn, &gammaFunc](double* xVal, double* /*par*/) -> double
    { return EvalBreitWigner(xVal[0], Er, Gamma0, Sn, gammaFunc); };
    auto gaussLambda = [sigma](double* xVal, double* /*par*/) -> double
    { return TMath::Gaus(xVal[0], 0.0, sigma, true); }; // centrada en 0, normalizada

    TF1 fBW("fBW_conv", bwLambda, xMin, xMax, 0);
    TF1 fGauss("fGauss_conv", gaussLambda, xMin, xMax, 0);
    TF1Convolution fConv(&fBW, &fGauss);
    fConv.SetRange(xMin, xMax);
    fConv.SetNofPointsFFT(28000);
    TF1 fRoot("fRoot_conv", fConv, xMin, xMax, 0);

    TStopwatch swBuild, swManual, swRoot, swVoigt;
    swBuild.Start();
    fRoot.Eval(Er); // la primera evaluacion dispara la FFT
    swBuild.Stop();

    // Rango de energía para graficar
    const double Emin = 1.0;
    const double Emax = Er + 3.0;
    const int nPoints = 100;
    const double dE = (Emax - Emin) / nPoints;

    std::vector<double> energy;
    std::vector<double> gamma_values;     // Valores de Gamma(E)
    std::vector<double> bw_gamma_e;       // BW con Gamma(E) sin convolución
    std::vector<double> correct_method;   // BW(Gamma(E)) ⊗ Gauss (manual)
    std::vector<double> root_method;      // BW(Gamma(E)) ⊗ Gauss (ROOT TF1Convolution)
    std::vector<double> incorrect_method; // Voigt(Gamma(E)) (aproximacion)
    std::vector<double> voigt_constant;   // Referencia: Voigt con Gamma constante

    std::cout << "\nCalculating functions..." << std::endl;

    for(int i = 0; i < nPoints; i++)
    {
        const double E = Emin + (i + 0.5) * dE;
        energy.push_back(E);

        gamma_values.push_back(Gamma0 * gammaFunc(E, Er));
        bw_gamma_e.push_back(EvalBreitWigner(E, Er, Gamma0, Sn, gammaFunc));

        swManual.Start(kFALSE);
        correct_method.push_back(EvalCorrectConvolution(E, Er, sigma, Gamma0, Sn, gammaFunc));
        swManual.Stop();

        swRoot.Start(kFALSE);
        root_method.push_back(fRoot.Eval(E));
        swRoot.Stop();

        swVoigt.Start(kFALSE);
        incorrect_method.push_back(EvalVoigtGammaE(E, Er, sigma, Gamma0, Sn, gammaFunc));
        swVoigt.Stop();

        voigt_constant.push_back(TMath::Voigt(E - Er, sigma, Gamma0));
    }

    printf("\nTiempos (%d puntos):\n", nPoints);
    printf("  manual (ventana)        : %8.2f ms\n", 1e3 * swManual.RealTime());
    printf("  TF1Convolution, FFT     : %8.2f ms (una vez)\n", 1e3 * swBuild.RealTime());
    printf("  TF1Convolution, Eval    : %8.2f ms\n", 1e3 * swRoot.RealTime());
    printf("  Voigt(Gamma(E))         : %8.2f ms\n", 1e3 * swVoigt.RealTime());

    std::cout << "Creating graphs..." << std::endl;

    TGraph* gr_gamma = new TGraph(nPoints, energy.data(), gamma_values.data());
    gr_gamma->SetLineColor(kOrange + 1);
    gr_gamma->SetLineWidth(2);

    TGraph* gr_bw = new TGraph(nPoints, energy.data(), bw_gamma_e.data());
    gr_bw->SetLineColor(kBlue);
    gr_bw->SetLineWidth(2);
    gr_bw->SetLineStyle(2);

    TGraph* gr_correct = new TGraph(nPoints, energy.data(), correct_method.data());
    gr_correct->SetLineColor(kGreen + 2);
    gr_correct->SetLineWidth(3);

    TGraph* gr_root = new TGraph(nPoints, energy.data(), root_method.data());
    gr_root->SetLineColor(kCyan + 2);
    gr_root->SetLineWidth(2);

    TGraph* gr_incorrect = new TGraph(nPoints, energy.data(), incorrect_method.data());
    gr_incorrect->SetLineColor(kRed);
    gr_incorrect->SetLineWidth(2);
    gr_incorrect->SetLineStyle(7);

    TGraph* gr_voigt_const = new TGraph(nPoints, energy.data(), voigt_constant.data());
    gr_voigt_const->SetLineColor(kMagenta);
    gr_voigt_const->SetLineWidth(2);
    gr_voigt_const->SetLineStyle(3);

    TCanvas* c1 = new TCanvas("c1", "Gamma(E) Methods Comparison", 1800, 1200);
    c1->Divide(3, 3);

    // ========================================================================
    // Panel 1: Gamma(E) vs E
    // ========================================================================
    c1->cd(1);
    gPad->SetGridy();
    gr_gamma->Draw("AL");
    gr_gamma->GetXaxis()->SetTitle("E_{x} (MeV)");
    gr_gamma->GetYaxis()->SetTitle("#Gamma(E) (MeV)");
    gr_gamma->SetTitle(Form("#Gamma(E) for l=%d", l));
    gr_gamma->GetXaxis()->SetRangeUser(Emin, Emax);

    TLine* line_sn1 = new TLine(Sn, 0, Sn, *std::max_element(gamma_values.begin(), gamma_values.end()) * 1.1);
    line_sn1->SetLineColor(kBlack);
    line_sn1->SetLineStyle(2);
    line_sn1->SetLineWidth(2);
    line_sn1->Draw();

    TLatex* tex1 = new TLatex(0.15, 0.85, Form("l = %d, S_{n} = %.3f MeV", l, Sn));
    tex1->SetNDC();
    tex1->SetTextSize(0.04);
    tex1->Draw();

    // ========================================================================
    // Panel 2: BW con Gamma(E) (sin convolución)
    // ========================================================================
    c1->cd(2);
    gPad->SetGridy();
    gr_bw->Draw("AL");
    gr_bw->GetXaxis()->SetTitle("E_{x} (MeV)");
    gr_bw->GetYaxis()->SetTitle("Amplitude (a.u.)");
    gr_bw->SetTitle("BW with #Gamma(E) - NO convolution");
    gr_bw->GetXaxis()->SetRangeUser(Emin, Emax);

    TLine* line_sn2 = new TLine(Sn, 0, Sn, gr_bw->GetYaxis()->GetXmax() * 0.9);
    line_sn2->SetLineColor(kBlack);
    line_sn2->SetLineStyle(2);
    line_sn2->SetLineWidth(2);
    line_sn2->Draw();

    // ========================================================================
    // Panel 3: Comparación TODOS los métodos
    // ========================================================================
    c1->cd(3);
    gPad->SetGridy();
    TMultiGraph* mg_all = new TMultiGraph();
    mg_all->Add(gr_correct, "L");
    mg_all->Add(gr_root, "L");
    mg_all->Add(gr_incorrect, "L");
    mg_all->Add(gr_voigt_const, "L");
    mg_all->Draw("A");
    mg_all->SetTitle("All Methods Comparison;E_{x} (MeV);Amplitude (a.u.)");
    mg_all->GetXaxis()->SetRangeUser(Emin, Emax);

    TLegend* leg3 = new TLegend(0.40, 0.55, 0.88, 0.88);
    leg3->SetTextSize(0.030);
    leg3->AddEntry(gr_correct, "Manual convolution", "l");
    leg3->AddEntry(gr_root, "ROOT TF1Convolution", "l");
    leg3->AddEntry(gr_incorrect, "Voigt(#Gamma(E))", "l");
    leg3->AddEntry(gr_voigt_const, "Voigt(#Gamma_{0})", "l");
    leg3->Draw();

    TLine* line_sn3 = new TLine(Sn, 0, Sn, mg_all->GetYaxis()->GetXmax() * 0.9);
    line_sn3->SetLineColor(kBlack);
    line_sn3->SetLineStyle(2);
    line_sn3->SetLineWidth(2);
    line_sn3->Draw();

    // ========================================================================
    // Panel 4: Zoom cerca del threshold - Manual vs ROOT vs BW sin convolución
    // ========================================================================
    c1->cd(4);
    gPad->SetGridy();
    TMultiGraph* mg_zoom = new TMultiGraph();
    mg_zoom->Add((TGraph*)gr_correct->Clone(), "L");
    mg_zoom->Add((TGraph*)gr_root->Clone(), "L");
    mg_zoom->Add((TGraph*)gr_bw->Clone(), "L");
    mg_zoom->Draw("A");
    mg_zoom->SetTitle("Zoom near threshold;E_{x} (MeV);Amplitude (a.u.)");
    mg_zoom->GetXaxis()->SetRangeUser(Sn - 0.3, Sn + 0.8);

    TLegend* leg4 = new TLegend(0.45, 0.65, 0.88, 0.88);
    leg4->SetTextSize(0.035);
    leg4->AddEntry(gr_correct, "Manual", "l");
    leg4->AddEntry(gr_root, "ROOT", "l");
    leg4->AddEntry(gr_bw, "BW (no conv)", "l");
    leg4->Draw();

    TLine* line_sn4 = new TLine(Sn, 0, Sn, mg_zoom->GetYaxis()->GetXmax());
    line_sn4->SetLineColor(kBlack);
    line_sn4->SetLineStyle(2);
    line_sn4->SetLineWidth(2);
    line_sn4->Draw();

    // ========================================================================
    // Panel 5: Ratio Manual / ROOT (verificación)
    // ========================================================================
    c1->cd(5);
    gPad->SetGridy();
    std::vector<double> ratio_manual_root;
    for(size_t i = 0; i < correct_method.size(); i++)
    {
        if(root_method[i] > 1e-10)
            ratio_manual_root.push_back(correct_method[i] / root_method[i]);
        else
            ratio_manual_root.push_back(1.0);
    }

    TGraph* gr_ratio_mr = new TGraph(nPoints, energy.data(), ratio_manual_root.data());
    gr_ratio_mr->SetLineColor(kBlue);
    gr_ratio_mr->SetLineWidth(2);
    gr_ratio_mr->Draw("AL");
    gr_ratio_mr->SetTitle("Ratio: Manual / ROOT;E_{x} (MeV);Ratio");
    gr_ratio_mr->GetXaxis()->SetRangeUser(Emin, Emax);

    TLine* line_unity1 = new TLine(Emin, 1.0, Emax, 1.0);
    line_unity1->SetLineColor(kRed);
    line_unity1->SetLineStyle(2);
    line_unity1->Draw();

    TLine* line_sn5 = new TLine(Sn, gr_ratio_mr->GetYaxis()->GetXmin(), Sn, gr_ratio_mr->GetYaxis()->GetXmax());
    line_sn5->SetLineColor(kBlack);
    line_sn5->SetLineStyle(2);
    line_sn5->SetLineWidth(2);
    line_sn5->Draw();

    // ========================================================================
    // Panel 6: Ratio Manual / Voigt(Gamma(E))
    // ========================================================================
    c1->cd(6);
    gPad->SetGridy();
    std::vector<double> ratio_methods;
    for(size_t i = 0; i < correct_method.size(); i++)
    {
        if(incorrect_method[i] > 1e-10)
            ratio_methods.push_back(correct_method[i] / incorrect_method[i]);
        else
            ratio_methods.push_back(1.0);
    }

    TGraph* gr_ratio = new TGraph(nPoints, energy.data(), ratio_methods.data());
    gr_ratio->SetLineColor(kBlack);
    gr_ratio->SetLineWidth(2);
    gr_ratio->Draw("AL");
    gr_ratio->SetTitle("Ratio: Manual / Voigt(#Gamma(E));E_{x} (MeV);Ratio");
    gr_ratio->GetXaxis()->SetRangeUser(Emin, Emax);

    TLine* line_unity2 = new TLine(Emin, 1.0, Emax, 1.0);
    line_unity2->SetLineColor(kRed);
    line_unity2->SetLineStyle(2);
    line_unity2->Draw();

    TLine* line_sn6 = new TLine(Sn, gr_ratio->GetYaxis()->GetXmin(), Sn, gr_ratio->GetYaxis()->GetXmax());
    line_sn6->SetLineColor(kBlack);
    line_sn6->SetLineStyle(2);
    line_sn6->SetLineWidth(2);
    line_sn6->Draw();

    // ========================================================================
    // Panel 7: Diferencia absoluta Manual - ROOT
    // ========================================================================
    c1->cd(7);
    gPad->SetGridy();
    std::vector<double> diff_manual_root;
    for(size_t i = 0; i < correct_method.size(); i++)
        diff_manual_root.push_back(correct_method[i] - root_method[i]);

    TGraph* gr_diff_mr = new TGraph(nPoints, energy.data(), diff_manual_root.data());
    gr_diff_mr->SetLineColor(kCyan + 2);
    gr_diff_mr->SetLineWidth(2);
    gr_diff_mr->Draw("AL");
    gr_diff_mr->SetTitle("Difference: Manual - ROOT;E_{x} (MeV);#Delta Amplitude");
    gr_diff_mr->GetXaxis()->SetRangeUser(Emin, Emax);

    TLine* line_zero1 = new TLine(Emin, 0, Emax, 0);
    line_zero1->SetLineColor(kRed);
    line_zero1->SetLineStyle(2);
    line_zero1->Draw();

    TLine* line_sn7 = new TLine(Sn, gr_diff_mr->GetYaxis()->GetXmin(), Sn, gr_diff_mr->GetYaxis()->GetXmax());
    line_sn7->SetLineColor(kBlack);
    line_sn7->SetLineStyle(2);
    line_sn7->SetLineWidth(2);
    line_sn7->Draw();

    // ========================================================================
    // Panel 8: Diferencia absoluta Manual - Voigt(Gamma(E))
    // ========================================================================
    c1->cd(8);
    gPad->SetGridy();
    std::vector<double> diff_absolute;
    for(size_t i = 0; i < correct_method.size(); i++)
        diff_absolute.push_back(correct_method[i] - incorrect_method[i]);

    TGraph* gr_diff = new TGraph(nPoints, energy.data(), diff_absolute.data());
    gr_diff->SetLineColor(kBlue);
    gr_diff->SetLineWidth(2);
    gr_diff->Draw("AL");
    gr_diff->SetTitle("Difference: Manual - Voigt(#Gamma(E));E_{x} (MeV);#Delta Amplitude");
    gr_diff->GetXaxis()->SetRangeUser(Emin, Emax);

    TLine* line_zero2 = new TLine(Emin, 0, Emax, 0);
    line_zero2->SetLineColor(kRed);
    line_zero2->SetLineStyle(2);
    line_zero2->Draw();

    TLine* line_sn8 = new TLine(Sn, gr_diff->GetYaxis()->GetXmin(), Sn, gr_diff->GetYaxis()->GetXmax());
    line_sn8->SetLineColor(kBlack);
    line_sn8->SetLineStyle(2);
    line_sn8->SetLineWidth(2);
    line_sn8->Draw();

    // ========================================================================
    // Panel 9: Zoom en el pico - Manual vs ROOT vs Voigt(Gamma(E))
    // ========================================================================
    c1->cd(9);
    gPad->SetGridy();
    TMultiGraph* mg_peak = new TMultiGraph();
    mg_peak->Add((TGraph*)gr_correct->Clone(), "L");
    mg_peak->Add((TGraph*)gr_root->Clone(), "L");
    mg_peak->Add((TGraph*)gr_incorrect->Clone(), "L");
    mg_peak->Draw("A");
    mg_peak->SetTitle("Zoom at resonance peak;E_{x} (MeV);Amplitude (a.u.)");
    mg_peak->GetXaxis()->SetRangeUser(Er - 0.5, Er + 0.5);

    TLegend* leg9 = new TLegend(0.45, 0.70, 0.88, 0.88);
    leg9->SetTextSize(0.035);
    leg9->AddEntry(gr_correct, "Manual", "l");
    leg9->AddEntry(gr_root, "ROOT", "l");
    leg9->AddEntry(gr_incorrect, "Voigt(#Gamma(E))", "l");
    leg9->Draw();

    c1->Update();
    c1->SaveAs("comparison_all_methods.pdf");

    std::cout << "\n========================================" << std::endl;
    std::cout << "Comparison completed!" << std::endl;
    std::cout << "Output: comparison_all_methods.pdf" << std::endl;
    std::cout << "========================================\n" << std::endl;

    // ========================================================================
    // Print numerical comparison
    // ========================================================================
    std::cout << "\nNumerical comparison at key energies:" << std::endl;
    std::cout << "E (MeV) | Manual    | ROOT      | Voigt(G(E)) | M/R Ratio | Diff(M-R)% | M/V Ratio | Diff(M-V)%"
              << std::endl;
    std::cout << "--------|-----------|-----------|-------------|-----------|------------|-----------|------------"
              << std::endl;

    std::vector<double> test_energies = {Sn - 0.2, Sn, Sn + 0.3, Er - 0.5, Er, Er + 0.5, Er + 1.0};
    for(double E : test_energies)
    {
        const int idx = static_cast<int>((E - Emin) / dE);
        if(idx >= 0 && idx < nPoints)
        {
            const double ratio_mr = (root_method[idx] > 1e-10) ? correct_method[idx] / root_method[idx] : 1.0;
            const double diff_mr_pct =
                (root_method[idx] > 1e-10) ? 100.0 * (correct_method[idx] - root_method[idx]) / root_method[idx] : 0.0;
            const double ratio_mi = (incorrect_method[idx] > 1e-10) ? correct_method[idx] / incorrect_method[idx] : 1.0;
            const double diff_mi_pct =
                (incorrect_method[idx] > 1e-10)
                    ? 100.0 * (correct_method[idx] - incorrect_method[idx]) / incorrect_method[idx]
                    : 0.0;
            printf("%6.3f  | %9.6f | %9.6f | %11.6f | %9.6f | %9.4f%% | %9.6f | %9.4f%%\n", E, correct_method[idx],
                   root_method[idx], incorrect_method[idx], ratio_mr, diff_mr_pct, ratio_mi, diff_mi_pct);
        }
    }
}