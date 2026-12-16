// ---------------------------------------------------------------------
// Test de sensibilidad de la forma s-wave (Johansson et al., NPA 842
// (2010) 15-32, Ecs. 1-2) al parametro epsilon.
//
// Recordatorio de la fisica:
//   dsigma/dE ~ k * [ (cos(delta) + (kappa/k) sin(delta)) / (kappa^2 + k^2) ]^2
//   k     = sqrt(2 mu Enf)/hbar  (estado final n+core)
//   kappa = sqrt(2 mu eps)/hbar  (decaimiento de la f.o. inicial ~ exp(-kappa r))
//   k cot(delta) = -1/as + r0 k^2 / 2
//
//   Limite eps -> infinito: dsigma/dE ~ sin^2(delta)/k  (FSI pura,
//   tipo Watson-Migdal) => epsilon deja de afectar a la forma.
//
// Que hace la macro:
//   1) Para un a_s de referencia, dibuja las formas (normalizadas a area 1)
//      para varios eps y el limite FSI, sin y con resolucion gaussiana.
//   2) Para varios a_s, calcula la posicion del maximo, la FWHM y la
//      distancia L1 = int |f_eps - f_FSI| dE (formas convolucionadas)
//      en funcion de eps.
//
// Uso:
//   root -l test_s_wave_epsilon.cxx
// ---------------------------------------------------------------------

#include <TAxis.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TMultiGraph.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace SWTest
{
const double HBAR_C {197.3269804}; // MeV fm
const double U_TO_MEV {931.494};

// ---------------- Configuracion del sistema ----------------
// 7Li + n (8Li*), como en Fits/7Li_dp
const std::string sysLabel {"^{7}Li + n"};
const double mCore_u {7.016003};
const double mN_u {1.008665};
const double Sn {2.03262}; // MeV, umbral en Ex
// // 11Li + n (12Li), como en fit_spectra_12Li_sWave.cxx
// const std::string sysLabel {"^{11}Li + n"};
// const double mCore_u {11.043723};
// const double mN_u {1.008665};
// const double Sn {-0.120};

const double sigmaRes {0.135}; // MeV, resolucion en el umbral
const double r0 {3};         // fm, alcance efectivo (fijo)

// a_s a testear (fm). El primero es el de referencia para las figuras de forma
const std::vector<double> asList {-20., -10., -5., -2.};
// epsilon a testear (MeV)
const std::vector<double> epsList {0.37, 1., 2.22, 5., 10., 30., 100.};

// Rejilla en Enf (MeV)
const double eMax {10.};
const double dE {0.002};
// Rango de dibujo en Ex
const double exPlotMin {Sn - 0.5};
const double exPlotMax {Sn + 4.};

double Mu()
{
    return mCore_u * mN_u / (mCore_u + mN_u) * U_TO_MEV;
}

double WaveNumber(double E)
{
    return std::sqrt(2. * Mu() * E) / HBAR_C;
}

// eps <= 0 => limite FSI (sin^2 delta / k)
double Shape(double Enf, double as, double eps)
{
    if(Enf <= 0)
        return 0;
    double k {std::max(WaveNumber(Enf), 1e-8)};
    double cot {(-1. / as + 0.5 * r0 * k * k) / k};
    double norm {std::sqrt(1. + cot * cot)};
    double sinD {1. / norm};
    double cosD {cot / norm};
    if(eps <= 0)
        return sinD * sinD / k;
    double kappa {WaveNumber(eps)};
    double br {(cosD + kappa / k * sinD) / (kappa * kappa + k * k)};
    return k * br * br;
}

// Curva en rejilla de Enf, normalizada a area 1 en [0, eMax]
std::vector<double> Grid()
{
    std::vector<double> e;
    for(double x = 0; x <= eMax + 1e-9; x += dE)
        e.push_back(x);
    return e;
}

std::vector<double> Normalize(std::vector<double> y)
{
    double s {};
    for(auto v : y)
        s += v * dE;
    if(s > 0)
        for(auto& v : y)
            v /= s;
    return y;
}

std::vector<double> Curve(const std::vector<double>& e, double as, double eps)
{
    std::vector<double> y;
    for(auto x : e)
        y.push_back(Shape(x, as, eps));
    return Normalize(y);
}

// Convolucion con gaussiana (sigma fija). La rejilla se extiende por debajo
// de 0 para recoger la cola de resolucion por debajo del umbral.
// Devuelve (Enf, y) en una rejilla [-5 sigma, eMax]
std::pair<std::vector<double>, std::vector<double>> Convolve(const std::vector<double>& e, const std::vector<double>& y)
{
    int nSig {static_cast<int>(5 * sigmaRes / dE)};
    std::vector<double> kern;
    for(int j = -nSig; j <= nSig; j++)
        kern.push_back(TMath::Gaus(j * dE, 0, sigmaRes, true) * dE);
    std::vector<double> eo, yo;
    for(int i = -nSig; i < (int)e.size(); i++)
    {
        double sum {};
        for(int j = -nSig; j <= nSig; j++)
        {
            int idx {i - j};
            if(idx < 0 || idx >= (int)y.size())
                continue;
            sum += y[idx] * kern[j + nSig];
        }
        eo.push_back(i * dE);
        yo.push_back(sum);
    }
    return {eo, yo};
}

struct PeakInfo
{
    double ex {};
    double fwhm {};
};

PeakInfo GetPeak(const std::vector<double>& e, const std::vector<double>& y)
{
    int imax {0};
    for(int i = 0; i < (int)y.size(); i++)
        if(y[i] > y[imax])
            imax = i;
    double half {0.5 * y[imax]};
    int il {imax}, ir {imax};
    while(il > 0 && y[il] > half)
        il--;
    while(ir < (int)y.size() - 1 && y[ir] > half)
        ir++;
    return {e[imax] + Sn, e[ir] - e[il]};
}

double L1(const std::vector<double>& a, const std::vector<double>& b)
{
    double s {};
    for(int i = 0; i < (int)a.size(); i++)
        s += std::abs(a[i] - b[i]) * dE;
    return s;
}

TGraph* MakeGraph(const std::vector<double>& e, const std::vector<double>& y)
{
    auto* g {new TGraph};
    for(int i = 0; i < (int)e.size(); i++)
    {
        double ex {e[i] + Sn};
        if(ex < exPlotMin || ex > exPlotMax)
            continue;
        g->AddPoint(ex, y[i]);
    }
    return g;
}
} // namespace SWTest

void test_s_wave_epsilon()
{
    using namespace SWTest;
    gStyle->SetOptStat(0);
    const std::vector<int> colors {kBlue + 1, kAzure + 7, kTeal + 3, kGreen + 2, kOrange + 1, kRed + 1, kMagenta + 2,
                                   kViolet + 1};

    std::cout << "Sistema: " << sysLabel << "  mu = " << Mu() << " MeV, Sn = " << Sn << " MeV, r0 = " << r0
              << " fm, sigma = " << sigmaRes << " MeV\n";

    auto e {Grid()};

    // ---------- 1) Formas para a_s de referencia ----------
    double asRef {asList.front()};
    auto* c1 {new TCanvas("c1", "s-wave vs epsilon", 1400, 600)};
    c1->Divide(2, 1);
    auto* mgRaw {new TMultiGraph};
    auto* mgConv {new TMultiGraph};
    auto* leg {new TLegend(0.55, 0.45, 0.88, 0.88)};
    leg->SetHeader(Form("%s, a_{s} = %.0f fm, r_{0} = %.1f fm", sysLabel.c_str(), asRef, r0), "C");
    for(int i = 0; i <= (int)epsList.size(); i++)
    {
        bool isFSI {i == (int)epsList.size()};
        double eps {isFSI ? -1 : epsList[i]};
        auto y {Curve(e, asRef, eps)};
        auto [ec, yc] {Convolve(e, y)};
        auto* gr {MakeGraph(e, y)};
        auto* gc {MakeGraph(ec, yc)};
        for(auto* g : {gr, gc})
        {
            g->SetLineColor(isFSI ? kBlack : colors[i % colors.size()]);
            g->SetLineWidth(2);
            g->SetLineStyle(isFSI ? 2 : 1);
        }
        mgRaw->Add(gr, "l");
        mgConv->Add(gc, "l");
        leg->AddEntry(gr, isFSI ? "FSI: sin^{2}#delta/k (#varepsilon#rightarrow#infty)" : Form("#varepsilon = %.2f MeV", eps),
                      "l");
    }
    c1->cd(1);
    mgRaw->SetTitle("Sin resolucion;E_{x} (MeV);Area normalizada (MeV^{-1})");
    mgRaw->Draw("a");
    leg->Draw();
    c1->cd(2);
    mgConv->SetTitle(Form("Convolucion con #sigma = %.3f MeV;E_{x} (MeV);Area normalizada (MeV^{-1})", sigmaRes));
    mgConv->Draw("a");

    // ---------- 2) Barrido en a_s y eps ----------
    auto* c2 {new TCanvas("c2", "Sensibilidad a epsilon", 1500, 500)};
    c2->Divide(3, 1);
    auto* mgPeak {new TMultiGraph};
    auto* mgFwhm {new TMultiGraph};
    auto* mgL1 {new TMultiGraph};
    auto* leg2 {new TLegend(0.55, 0.6, 0.88, 0.88)};
    std::vector<TLine*> fsiLines;

    std::cout << "\n(Formas convolucionadas)\n";
    std::cout << std::setw(8) << "a_s" << std::setw(10) << "eps" << std::setw(12) << "Ex_peak" << std::setw(10)
              << "FWHM" << std::setw(12) << "L1(FSI)" << '\n';
    for(int ia = 0; ia < (int)asList.size(); ia++)
    {
        double as {asList[ia]};
        auto [ecF, ycF] {Convolve(e, Curve(e, as, -1))};
        auto pF {GetPeak(ecF, ycF)};
        auto* gP {new TGraph};
        auto* gW {new TGraph};
        auto* gL {new TGraph};
        for(auto eps : epsList)
        {
            auto [ec, yc] {Convolve(e, Curve(e, as, eps))};
            auto p {GetPeak(ec, yc)};
            double l1 {L1(yc, ycF)};
            gP->AddPoint(eps, p.ex);
            gW->AddPoint(eps, p.fwhm);
            gL->AddPoint(eps, l1);
            std::cout << std::setw(8) << as << std::setw(10) << eps << std::setw(12) << std::fixed
                      << std::setprecision(4) << p.ex << std::setw(10) << p.fwhm << std::setw(12) << l1
                      << std::defaultfloat << '\n';
        }
        std::cout << std::setw(8) << as << std::setw(10) << "FSI" << std::setw(12) << std::fixed
                  << std::setprecision(4) << pF.ex << std::setw(10) << pF.fwhm << std::setw(12) << 0.
                  << std::defaultfloat << '\n';
        int col {colors[(2 * ia) % colors.size()]};
        for(auto* g : {gP, gW, gL})
        {
            g->SetLineColor(col);
            g->SetMarkerColor(col);
            g->SetMarkerStyle(20);
            g->SetLineWidth(2);
        }
        mgPeak->Add(gP, "lp");
        mgFwhm->Add(gW, "lp");
        mgL1->Add(gL, "lp");
        leg2->AddEntry(gP, Form("a_{s} = %.0f fm", as), "lp");
        // Linea horizontal con el valor del limite FSI
        for(int k = 0; k < 2; k++)
        {
            auto* l {new TLine(epsList.front(), k == 0 ? pF.ex : pF.fwhm, epsList.back(), k == 0 ? pF.ex : pF.fwhm)};
            l->SetLineColor(col);
            l->SetLineStyle(2);
            fsiLines.push_back(l);
        }
    }
    c2->cd(1);
    gPad->SetLogx();
    mgPeak->SetTitle("Posicion del maximo (-- = FSI);#varepsilon (MeV);E_{x}^{max} (MeV)");
    mgPeak->Draw("a");
    for(int i = 0; i < (int)fsiLines.size(); i += 2)
        fsiLines[i]->Draw();
    leg2->Draw();
    c2->cd(2);
    gPad->SetLogx();
    mgFwhm->SetTitle("FWHM (-- = FSI);#varepsilon (MeV);FWHM (MeV)");
    mgFwhm->Draw("a");
    for(int i = 1; i < (int)fsiLines.size(); i += 2)
        fsiLines[i]->Draw();
    c2->cd(3);
    gPad->SetLogx();
    gPad->SetLogy();
    mgL1->SetTitle("Distancia al limite FSI;#varepsilon (MeV);#int|f_{#varepsilon} - f_{FSI}| dE");
    mgL1->Draw("a");

    gSystem->mkdir("./Outputs", true);
    c1->SaveAs("./Outputs/s_wave_eps_shapes.png");
    c1->SaveAs("./Outputs/s_wave_eps_shapes.pdf");
    c2->SaveAs("./Outputs/s_wave_eps_sensitivity.png");
    c2->SaveAs("./Outputs/s_wave_eps_sensitivity.pdf");
}
