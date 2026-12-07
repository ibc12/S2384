// ============================================================================
// ScanGammaConvolution.C
//
// Compara, para BW con Gamma(E) dependiente de l (+ umbral) convolucionado con
// una gaussiana de resolucion sigma:
//
//   T : convolucion "verdadera"  BW(E', Gamma(E')) (x) Gauss        (referencia)
//   V : aproximacion             Voigt(E - Er, sigma, Gamma(E))      (0 bajo umbral)
//   B : BW(E, Gamma(E)) sin convolucionar                            (linea base)
//
// Uso (compilar con ACLiC, el modo interpretado seria muy lento):
//   root -l
//   [0] .L ScanGammaConvolution.C+
//   [1] CheckAgainstROOT();          // valida T contra TF1Convolution y mide tiempos
//   [2] ScanGammaConvolution();      // mapas 2D en (Er, Gamma0) para l = 0, 1, 2
//
// Salida del escaneo: scan_gamma_conv.pdf y scan_gamma_conv.root. Columnas:
//   1) L1 de V frente a T     = sum|V-T| / sum T
//   2) L1 de B frente a T     (linea base: "no hacer nada")
//   3) (area V - area T)/area T
//   4) posicion del maximo de V menos la de T, en keV
// Lineas de referencia: Er = Sn + 3 sigma (vertical) y Gamma0 = sigma (horizontal).
//
// Convenciones:
//   * Er es la posicion del pico en Ex, y la penetrabilidad usa Er - Sn, de modo
//     que Gamma(Er) = Gamma0 (igual que la InitLambda corregida de FitModel).
//   * Gamma es la FWHM de la lorentziana (igual que el tercer argumento de
//     TMath::Voigt).
//   * La convolucion "verdadera" suma BW * Gauss solo en +-6 sigma (la gaussiana
//     no pesa fuera), sobre una rejilla fina de 1 keV. Valida para Gamma0 >~ 0.02.
// ============================================================================
#include "TCanvas.h"
#include "TColor.h"
#include "TF1.h"
#include "TF1Convolution.h"
#include "TFile.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMath.h"
#include "TStopwatch.h"
#include "TStyle.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace GC
{
constexpr double kHbar = 197.3269804; // MeV fm
constexpr double kDEout = 0.01;       // MeV, paso de la rejilla de salida
constexpr double kDxFine = 0.001;     // MeV, paso de la rejilla fina de integracion
constexpr double kNSigKernel = 6.0;   // semiancho de la ventana gaussiana (en sigma)

// ----------------------------------------------------------------------------
// Resonancia: Gamma(E) y Breit-Wigner con umbral
// ----------------------------------------------------------------------------
struct Res
{
    double Er; // MeV, posicion del pico en Ex
    double G0; // MeV, anchura en el pico: Gamma(Er) = G0
    double s;  // MeV, umbral (Sn)
    double mu; // MeV/c^2
    double R;  // fm
    int l;

    double Gamma(double Ex) const
    {
        const double Ed = Ex - s;
        if(Ed <= 0)
            return 0.;
        const double Erd = Er - s; // energia de la resonancia medida desde el umbral
        if(Erd <= 0)
            throw std::runtime_error("Res::Gamma(): Er must be above threshold");
        const double k = 2. * mu * R * R / (kHbar * kHbar);
        const double xr = k * Erd;
        const double xd = k * Ed;
        double f = 0.;
        switch(l)
        {
            case 0: f = std::sqrt(Ed / Erd); break;
            case 1: f = std::pow(Ed / Erd, 1.5) * (2. * Ed / (Erd + Ed)) * (1. + xr) / (1. + xd); break;
            case 2:
                f = std::pow(Ed / Erd, 2.5) * (2. * Ed / (Erd + Ed)) * (9. + 3. * xr + xr * xr) /
                    (9. + 3. * xd + xd * xd);
                break;
            default: throw std::runtime_error("Res::Gamma(): only l = 0, 1, 2 implemented");
        }
        return G0 * f;
    }

    double BW(double Ex) const
    {
        if(Ex - s <= 0)
            return 0.;
        const double G = Gamma(Ex);
        return (G / (2. * TMath::Pi())) / ((Ex - Er) * (Ex - Er) + 0.25 * G * G);
    }

    // Aproximacion: Voigt con la anchura "congelada" en el punto donde se evalua.
    // Se anula bajo umbral (TMath::Voigt con lg = 0 devolveria una gaussiana
    // centrada en Er, que seria un artefacto).
    double VoigtApprox(double Ex, double sigma) const
    {
        if(Ex - s <= 0)
            return 0.;
        return TMath::Voigt(Ex - Er, sigma, Gamma(Ex));
    }
};

// ----------------------------------------------------------------------------
// Nucleo gaussiano discreto (se construye una vez por sigma)
// ----------------------------------------------------------------------------
struct Kernel
{
    int half = 0;
    std::vector<double> w; // peso = Gauss(m*dx; 0, sigma) * dx
};

Kernel MakeKernel(double sigma)
{
    Kernel k;
    k.half = static_cast<int>(std::ceil(kNSigKernel * sigma / kDxFine));
    k.w.resize(2 * k.half + 1);
    for(int m = -k.half; m <= k.half; ++m)
        k.w[m + k.half] = TMath::Gaus(m * kDxFine, 0., sigma, true) * kDxFine;
    return k;
}

// BW(Gamma(E)) (x) Gauss en x_j = Emin + j*kDEout, j = 0..nOut-1
std::vector<double> ConvolveGrid(const Res& r, const Kernel& ker, double Emin, int nOut)
{
    const int nsub = static_cast<int>(std::lround(kDEout / kDxFine));
    const int nk = 2 * ker.half + 1;
    const int nFine = 2 * ker.half + (nOut - 1) * nsub + 1;
    const double xf0 = Emin - ker.half * kDxFine;

    std::vector<double> bw(nFine);
    for(int k = 0; k < nFine; ++k)
        bw[k] = r.BW(xf0 + k * kDxFine);

    std::vector<double> out(nOut);
    for(int j = 0; j < nOut; ++j)
    {
        const double* b = &bw[j * nsub]; // ventana centrada en el indice fino half + j*nsub
        double acc = 0.;
        for(int m = 0; m < nk; ++m)
            acc += b[m] * ker.w[m];
        out[j] = acc;
    }
    return out;
}

// Posicion del maximo con interpolacion parabolica
double PeakPos(const std::vector<double>& y, double Emin)
{
    const int n = static_cast<int>(y.size());
    const int jm = static_cast<int>(std::max_element(y.begin(), y.end()) - y.begin());
    if(jm <= 0 || jm >= n - 1)
        return Emin + jm * kDEout;
    const double den = y[jm - 1] - 2. * y[jm] + y[jm + 1];
    const double d = (den != 0.) ? 0.5 * (y[jm - 1] - y[jm + 1]) / den : 0.;
    return Emin + (jm + d) * kDEout;
}

struct Metrics
{
    double l1;    // sum|A-T| / sum T
    double dArea; // (sum A - sum T) / sum T
    double dPeak; // keV
};

Metrics Compare(const std::vector<double>& T, const std::vector<double>& A, double Emin)
{
    double sT = 0., sA = 0., sD = 0.;
    for(size_t j = 0; j < T.size(); ++j)
    {
        sT += T[j];
        sA += A[j];
        sD += std::fabs(A[j] - T[j]);
    }
    Metrics m;
    m.l1 = sD / sT;
    m.dArea = (sA - sT) / sT;
    m.dPeak = 1000. * (PeakPos(A, Emin) - PeakPos(T, Emin));
    return m;
}
} // namespace GC

// ============================================================================
// Validacion de T contra TF1Convolution (construido UNA vez) + tiempos
// ============================================================================
void CheckAgainstROOT(double Er = 6., double G0 = 1.24, int l = 2, double sigma = 0.14, double Sn = 2.03262)
{
    using namespace GC;
    const double mu = 7. / 8. * 931.5;
    const double R = (std::pow(7., 1. / 3.) + 1.) * 1.25;
    Res r{Er, G0, Sn, mu, R, l};

    const double Emin = Sn - 0.5, Emax = 10.;
    const int nOut = static_cast<int>(std::lround((Emax - Emin) / kDEout)) + 1;
    std::vector<double> x(nOut);
    for(int j = 0; j < nOut; ++j)
        x[j] = Emin + j * kDEout;

    printf("Gamma(Er)/Gamma0 = %.6f (debe ser 1)\n", r.Gamma(Er) / G0);

    TStopwatch sw;

    // --- ventana fina propia ---
    sw.Start();
    Kernel ker = MakeKernel(sigma);
    std::vector<double> T = ConvolveGrid(r, ker, Emin, nOut);
    sw.Stop();
    const double tWin = sw.RealTime();

    // --- TF1Convolution: se construye una vez y se evalua en todos los x ---
    sw.Start();
    const double xMin = -2., xMax = 12.;
    TF1 fBW("fBW_chk", [r](double* xx, double*) { return r.BW(xx[0]); }, xMin, xMax, 0);
    TF1 fG("fG_chk", [sigma](double* xx, double*) { return TMath::Gaus(xx[0], 0., sigma, true); }, xMin, xMax, 0);
    TF1Convolution conv(&fBW, &fG);
    conv.SetRange(xMin, xMax);
    conv.SetNofPointsFFT(28000);
    TF1 fR("fR_chk", conv, xMin, xMax, 0);
    std::vector<double> Rt(nOut);
    for(int j = 0; j < nOut; ++j)
        Rt[j] = fR.Eval(x[j]);
    sw.Stop();
    const double tRoot = sw.RealTime();

    std::vector<double> V(nOut), B(nOut);
    for(int j = 0; j < nOut; ++j)
    {
        V[j] = r.VoigtApprox(x[j], sigma);
        B[j] = r.BW(x[j]);
    }

    const double maxT = *std::max_element(T.begin(), T.end());
    double dTR = 0., dTV = 0.;
    for(int j = 0; j < nOut; ++j)
    {
        dTR = std::max(dTR, std::fabs(T[j] - Rt[j]) / maxT);
        dTV = std::max(dTV, std::fabs(T[j] - V[j]) / maxT);
    }
    Metrics mV = Compare(T, V, Emin);
    Metrics mB = Compare(T, B, Emin);
    Metrics mR = Compare(T, Rt, Emin);

    printf("Er=%.3f Gamma0=%.3f l=%d sigma=%.3f\n", Er, G0, l, sigma);
    printf("  tiempo ventana fina : %8.2f ms\n", 1e3 * tWin);
    printf("  tiempo TF1Conv (1x) : %8.2f ms\n", 1e3 * tRoot);
    printf("  max|T-ROOT|/max(T)  : %.2e   (L1 = %.2e, dPeak = %+.2f keV)\n", dTR, mR.l1, mR.dPeak);
    printf("  max|T-Voigt|/max(T) : %.2e   (L1 = %.2e, dArea = %+.3f, dPeak = %+.2f keV)\n", dTV, mV.l1, mV.dArea,
           mV.dPeak);
    printf("  BW sin convolucionar: L1 = %.2e, dArea = %+.3f, dPeak = %+.2f keV\n", mB.l1, mB.dArea, mB.dPeak);
}

// ============================================================================
// Escaneo en (Er, Gamma0) para l = 0, 1, 2
// ============================================================================
void ScanGammaConvolution(double sigma = 0.14, double Sn = 2.03262, int nEr = 30, int nG = 25)
{
    using namespace GC;
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);

    const double mu = 7. / 8. * 931.5;
    const double R = (std::pow(7., 1. / 3.) + 1.) * 1.25;

    const double Emin = Sn - 0.5, Emax = 10.; // ventana de evaluacion (rango del ajuste)
    const int nOut = static_cast<int>(std::lround((Emax - Emin) / kDEout)) + 1;

    // Bordes: Er lineal de Sn+0.1 a 8 MeV; Gamma0 logaritmico de 0.02 a 2 MeV
    const double erLo = Sn + 0.1, erHi = 8.0, gLo = 0.02, gHi = 2.0;
    std::vector<double> erEdges(nEr + 1), gEdges(nG + 1);
    for(int i = 0; i <= nEr; ++i)
        erEdges[i] = erLo + (erHi - erLo) * i / nEr;
    for(int i = 0; i <= nG; ++i)
        gEdges[i] = gLo * std::pow(gHi / gLo, static_cast<double>(i) / nG);

    const char* tag[4] = {"L1V", "L1B", "dArea", "dPeak"};
    const char* ttl[4] = {"L1: Voigt(#Gamma(x)) vs conv", "L1: BW sin conv vs conv", "(A_{Voigt}-A_{conv})/A_{conv}",
                          "peak_{Voigt}-peak_{conv} (keV)"};
    TH2D* h[3][4];
    for(int l = 0; l < 3; ++l)
        for(int c = 0; c < 4; ++c)
            h[l][c] = new TH2D(Form("h%s_l%d", tag[c], l), Form("l=%d  %s;E_{r} (MeV);#Gamma_{0} (MeV)", l, ttl[c]),
                               nEr, erEdges.data(), nG, gEdges.data());

    Kernel ker = MakeKernel(sigma);
    std::vector<double> V(nOut), B(nOut);

    TStopwatch sw;
    sw.Start();
    for(int l = 0; l < 3; ++l)
    {
        int nGood = 0, nTot = 0;
        for(int ie = 0; ie < nEr; ++ie)
        {
            const double Er = 0.5 * (erEdges[ie] + erEdges[ie + 1]);
            for(int ig = 0; ig < nG; ++ig)
            {
                const double G0 = std::sqrt(gEdges[ig] * gEdges[ig + 1]);
                Res r{Er, G0, Sn, mu, R, l};

                std::vector<double> T = ConvolveGrid(r, ker, Emin, nOut);
                for(int j = 0; j < nOut; ++j)
                {
                    const double x = Emin + j * kDEout;
                    V[j] = r.VoigtApprox(x, sigma);
                    B[j] = r.BW(x);
                }
                Metrics mV = Compare(T, V, Emin);
                Metrics mB = Compare(T, B, Emin);

                h[l][0]->SetBinContent(ie + 1, ig + 1, mV.l1);
                h[l][1]->SetBinContent(ie + 1, ig + 1, mB.l1);
                h[l][2]->SetBinContent(ie + 1, ig + 1, mV.dArea);
                h[l][3]->SetBinContent(ie + 1, ig + 1, mV.dPeak);
                ++nTot;
                if(mV.l1 < 0.05)
                    ++nGood;
            }
        }
        printf("l=%d: %d/%d celdas con L1(Voigt) < 5%%\n", l, nGood, nTot);
    }
    sw.Stop();
    printf("Escaneo: %.1f s\n", sw.RealTime());

    TCanvas* c = new TCanvas("cScan", "Voigt(Gamma(x)) vs convolucion", 1800, 1200);
    c->Divide(4, 3);
    for(int l = 0; l < 3; ++l)
    {
        for(int col = 0; col < 4; ++col)
        {
            c->cd(1 + 4 * l + col);
            gPad->SetRightMargin(0.16);
            gPad->SetLogy();
            TH2D* hh = h[l][col];
            if(col < 2)
            {
                gPad->SetLogz();
                hh->SetMinimum(1e-3);
                hh->SetMaximum(2.);
            }
            else if(col == 2)
            {
                hh->SetMinimum(-0.3);
                hh->SetMaximum(0.3);
            }
            else
            {
                hh->SetMinimum(-100.);
                hh->SetMaximum(100.);
            }
            hh->Draw("COLZ");

            TLine* lv = new TLine(Sn + 3. * sigma, gLo, Sn + 3. * sigma, gHi);
            lv->SetLineStyle(2);
            lv->Draw();
            TLine* lh = new TLine(erLo, sigma, erHi, sigma);
            lh->SetLineStyle(2);
            lh->Draw();
        }
    }
    c->Update();
    c->SaveAs("scan_gamma_conv.pdf");

    TFile fout("scan_gamma_conv.root", "RECREATE");
    for(int l = 0; l < 3; ++l)
        for(int col = 0; col < 4; ++col)
            h[l][col]->Write();
    fout.Close();
    printf("Salida: scan_gamma_conv.pdf, scan_gamma_conv.root\n");
}