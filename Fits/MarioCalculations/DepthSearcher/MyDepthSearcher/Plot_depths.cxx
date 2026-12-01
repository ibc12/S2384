// graficar_depths.C
// Lee resultados_profundidad.txt (salida de buscar_profundidad ... ambos) y dibuja,
// para la PRIMERA rama de cada (L,j), frente a Ex:
//   A) la profundidad p1:
//        1) criterio delta = 90 grados
//        2) criterio punto de inflexion (max de d(delta)/dE)
//        3) diferencia relativa a 90 grados: [p1(inflexion) - p1(90)] / p1(90), en %
//   B) la anchura Gamma (mismos tres graficos, Gamma en escala logaritmica en 1) y 2);
//      la diferencia relativa en 3) es [Gamma(inflexion) - Gamma(90)] / Gamma(90), en %)
// Colores: p en azules, d en verdes (s en gris, f en naranjas, por si los anades).
//
// Uso:  root -l 'graficar_depths.C'
//       root -l -q 'graficar_depths.C("resultados_profundidad.txt","depths","gammas")'
// Genera depths_{90,inflexion,diferencia}.png/.pdf y gammas_{90,inflexion,diferencia}.png/.pdf

#include "TAxis.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TGraph.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMultiGraph.h"
#include "TStyle.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>

namespace gd
{

// clave: (L, 2j)  ->  { Ex (en keV, entero) -> valor (p1 o Gamma) }
using Serie = std::map<long, double>;
using Datos = std::map<std::pair<int, int>, Serie>;

inline long claveEx(double Ex)
{
    return std::lround(Ex * 1000.0);
} // keV

inline std::string etiqueta(int L, int tj)
{
    const char* letras = "spdfgh";
    return Form("%c%d/2", letras[L < 6 ? L : 5], tj);
}

struct Estilo
{
    int color;
    int marcador;
};

inline Estilo estilo(int L, int tj)
{
    bool bajo = (tj == 2 * L - 1); // j = L - 1/2  (p1/2, d3/2, f5/2)
    int marcador = bajo ? 24 : 20; // abierto / cerrado
    switch(L)
    {
    case 1: return {TColor::GetColor(bajo ? "#6baed6" : "#08519c"), marcador};  // azules
    case 2: return {TColor::GetColor(bajo ? "#74c476" : "#006d2c"), marcador};  // verdes
    case 3: return {TColor::GetColor(bajo ? "#fdae6b" : "#d94801"), marcador};  // naranjas
    default: return {TColor::GetColor(bajo ? "#bdbdbd" : "#636363"), marcador}; // grises
    }
}

// Lee el fichero. Solo se guarda la primera rama (rama == 1).
// Columnas: criterio L j Ex E_obj rama p1 E_res Gamma E_otro_criterio
// usaGamma = false -> se guarda p1 ; usaGamma = true -> se guarda Gamma
inline bool leer(const std::string& fichero, Datos& d90, Datos& dinf, bool usaGamma)
{
    std::ifstream f(fichero);
    if(!f)
    {
        std::cerr << "No puedo abrir " << fichero << "\n";
        return false;
    }
    std::string linea;
    int nLeidas = 0;
    while(std::getline(f, linea))
    {
        if(linea.empty() || linea[0] == '#')
            continue;
        std::istringstream ss(linea);
        std::string crit;
        int L, rama;
        double j, Ex, Eobj, p1, Eres, Gamma;
        if(!(ss >> crit >> L >> j >> Ex >> Eobj >> rama >> p1 >> Eres >> Gamma))
            continue; // el resto (E_otro_criterio) no hace falta
        if(rama != 1)
            continue;
        double valor = usaGamma ? Gamma : p1;
        std::pair<int, int> key {L, (int)std::lround(2.0 * j)};
        if(crit == "90")
            d90[key][claveEx(Ex)] = valor;
        else if(crit == "inflexion")
            dinf[key][claveEx(Ex)] = valor;
        ++nLeidas;
    }
    std::cout << "[graficar_depths] filas (rama 1) leidas: " << nLeidas << (usaGamma ? " (Gamma)" : " (p1)") << "\n";
    return true;
}

inline TGraph* hacerGrafica(const Serie& s, const Estilo& st)
{
    TGraph* g = new TGraph();
    int i = 0;
    for(auto& [kev, v] : s)
        g->SetPoint(i++, kev / 1000.0, v); // std::map ya viene ordenado en Ex
    g->SetLineColor(st.color);
    g->SetMarkerColor(st.color);
    g->SetMarkerStyle(st.marcador);
    g->SetMarkerSize(1.3);
    g->SetLineWidth(2);
    return g;
}

// logY = true: escala logaritmica en Y (solo para valores positivos, p.ej. Gamma)
inline void
dibujar(const Datos& d, const char* titulo, const char* ejeY, const char* nombre, bool lineaCero, bool logY = false)
{
    if(d.empty())
    {
        std::cerr << "Sin datos para: " << titulo << "\n";
        return;
    }
    TCanvas* c = new TCanvas(nombre, titulo, 950, 650);
    c->SetGrid();
    c->SetRightMargin(0.13); // leyenda fuera del area de datos
    if(logY)
        c->SetLogy();
    TMultiGraph* mg = new TMultiGraph();
    TLegend* leg = new TLegend(0.875, 0.62, 0.995, 0.90);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);
    double ymin = 1e300, ymax = -1e300;
    for(auto& [key, serie] : d)
        for(auto& [kev, v] : serie)
        {
            if(logY && v <= 0)
                continue; // en log solo valores positivos
            ymin = std::min(ymin, v);
            ymax = std::max(ymax, v);
        }
    if(ymin > ymax)
    {
        std::cerr << "Sin valores validos para: " << titulo << "\n";
        return;
    }
    if(lineaCero && !logY)
    {
        ymin = std::min(ymin, 0.0);
        ymax = std::max(ymax, 0.0);
    } // el 0 siempre visible
    for(auto& [key, serie] : d)
    {
        if(serie.empty())
            continue;
        Estilo st = estilo(key.first, key.second);
        TGraph* g = hacerGrafica(serie, st);
        mg->Add(g, "PL");
        leg->AddEntry(g, etiqueta(key.first, key.second).c_str(), "pl");
    }
    mg->SetTitle(Form("%s;E_{x} (MeV);%s", titulo, ejeY));
    if(logY)
    {
        mg->SetMinimum(ymin / 2.0); // margen multiplicativo
        mg->SetMaximum(ymax * 2.0);
    }
    else
    {
        double pad = 0.08 * (ymax - ymin > 0 ? ymax - ymin : 1.0);
        mg->SetMinimum(ymin - pad);
        mg->SetMaximum(ymax + pad);
    }
    mg->Draw("A");
    mg->GetXaxis()->SetTitleSize(0.045);
    mg->GetYaxis()->SetTitleSize(0.045);
    mg->GetYaxis()->SetTitleOffset(1.0);
    if(lineaCero && !logY)
    {
        c->Update();
        TLine* l0 = new TLine(mg->GetXaxis()->GetXmin(), 0, mg->GetXaxis()->GetXmax(), 0);
        l0->SetLineStyle(2);
        l0->SetLineColor(kGray + 2);
        l0->Draw();
    }
    leg->Draw();
    c->Update();
    c->SaveAs(Form("%s.png", nombre));
    c->SaveAs(Form("%s.pdf", nombre));
}

// diferencia relativa (inflexion - 90)/90 en %, tomando 90 grados como referencia (la mas
// parecida a DWUCK). Solo en los Ex presentes en ambos criterios.
inline Datos diferencia(const Datos& d90, const Datos& dinf)
{
    Datos dif;
    for(auto& [key, sinf] : dinf)
    {
        auto it = d90.find(key);
        if(it == d90.end())
            continue;
        for(auto& [kev, v_inf] : sinf)
        {
            auto jt = it->second.find(kev);
            if(jt == it->second.end() || jt->second == 0.0)
                continue; // sin referencia valida
            dif[key][kev] = 100.0 * (v_inf - jt->second) / jt->second;
        }
    }
    return dif;
}

} // namespace gd

void Plot_depths(const char* fichero = "resultados_profundidad.txt", const char* prefijo = "depths",
                 const char* prefijoGamma = "gammas")
{
    using namespace gd;
    gStyle->SetOptStat(0);

    // ---------------- A) profundidad p1 ----------------
    {
        Datos d90, dinf;
        if(!leer(fichero, d90, dinf, false))
            return;

        dibujar(d90, "Profundidad p_{1}: criterio #delta = 90#circ", "p_{1} (MeV)", Form("%s_90", prefijo), false);
        dibujar(dinf, "Profundidad p_{1}: criterio punto de inflexion", "p_{1} (MeV)", Form("%s_inflexion", prefijo),
                false);

        Datos dif = diferencia(d90, dinf);
        if(dif.empty())
            std::cerr << "No hay estados comunes a ambos criterios: ejecuta buscar_profundidad con 'ambos'.\n";
        else
            dibujar(dif, "Diferencia relativa de profundidad respecto a 90#circ",
                    "[p_{1}(inflexion) - p_{1}(90#circ)] / p_{1}(90#circ) (%)", Form("%s_diferencia", prefijo), true);
    }

    // ---------------- B) anchura Gamma ----------------
    {
        Datos d90, dinf;
        if(!leer(fichero, d90, dinf, true))
            return;

        // Gamma abarca varios ordenes de magnitud: escala logaritmica en Y
        dibujar(d90, "Anchura #Gamma: criterio #delta = 90#circ", "#Gamma (MeV)", Form("%s_90", prefijoGamma), false,
                true);
        dibujar(dinf, "Anchura #Gamma: criterio punto de inflexion", "#Gamma (MeV)", Form("%s_inflexion", prefijoGamma),
                false, true);

        Datos dif = diferencia(d90, dinf);
        if(dif.empty())
            std::cerr << "No hay estados comunes a ambos criterios: ejecuta buscar_profundidad con 'ambos'.\n";
        else
            dibujar(dif, "Diferencia relativa de anchura respecto a 90#circ",
                    "[#Gamma(inflexion) - #Gamma(90#circ)] / #Gamma(90#circ) (%)", Form("%s_diferencia", prefijoGamma),
                    true);
    }
}