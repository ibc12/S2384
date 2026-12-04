// Suma de factores espectroscopicos C2S de los outputs sfo-tls (Li8 <-> Li7 + n)
// Ponderacion (2Jf+1)/(2Ji+1) con Jf e Ji tomados del nombre del archivo
// (..._tr_j<2Jf><paridad>_j<2Ji><paridad>.txt)
//
// Compilar:  g++ -std=c++17 -O2 -o suma_sfo_tls suma_sfo_tls.cpp
// ROOT:      root -l 'sum_sfo_tls.cpp'   (o .x sum_sfo_tls.cpp)  -> tabla + 3 graficas (PNG)

#include "Rtypes.h"
#include <regex>

#include "TCanvas.h"
#include "TGraph.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMultiGraph.h"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace fs = std::filesystem;

struct Fila
{
    int tjf;
    int tji;
    int idx;   // indice del estado dentro del archivo: 2(  idx)
    double ef; // energia del estado de Li8 (columna Ef)
    double c2s;
};

// "0p_1/2" -> "p1/2"
std::string claveOrbital(const std::string& label)
{
    int n, tj;
    char l;
    if(std::sscanf(label.c_str(), "%d%c_%d/2", &n, &l, &tj) == 3)
        return std::string(1, l) + std::to_string(tj) + "/2";
    return label;
}

// Lee un archivo y devuelve {etiqueta_orbital -> filas}
std::map<std::string, std::vector<Fila>> leerArchivo(const fs::path& fichero)
{
    std::map<std::string, std::vector<Fila>> datos;
    std::ifstream in(fichero);
    std::string linea, actual;
    while(std::getline(in, linea))
    {
        int a, b, c, d;
        char tipo;
        char lab[64];
        if(std::sscanf(linea.c_str(), " orbit : %d %d %d %d %c %63s", &a, &b, &c, &d, &tipo, lab) == 6)
        {
            actual = lab;
            continue;
        }
        int tjf, ijf, tji, iji;
        double ef, ei, ex, c2s;
        if(!actual.empty() && std::sscanf(linea.c_str(), " %d ( %d ) %lf %d ( %d ) %lf %lf %lf", &tjf, &ijf, &ef, &tji,
                                          &iji, &ei, &ex, &c2s) == 8)
        {
            datos[actual].push_back({tjf, tji, ijf, ef, c2s});
        }
    }
    return datos;
}

using Puntos = std::vector<std::pair<double, double>>; // (energia, intensidad ponderada)

void graficar(const std::vector<std::string>& orbitales, const std::map<std::string, Puntos>& puntos,
              const std::map<std::string, std::map<int, double>>& porIdx, double efMin,
              const std::map<std::string, double>& esperado)
{
    const std::vector<int> colores = {kBlue, kRed, kGreen + 2, kMagenta + 1, kBlack};
    const char* ejeY = ";(2J_{f}+1)/(2J_{i}+1) C^{2}S";
    const char* ejeE = ";E_{x}(Li8) [MeV]";

    TCanvas* c = new TCanvas("c_sfo", "sfo-tls: regla de suma", 1800, 600);
    c->Divide(3, 1);
    for(int i = 1; i <= 3; ++i)
        c->cd(i)->SetLeftMargin(0.16);

    // ---- 1) intensidad ponderada de cada estado frente a la energia
    c->cd(1)->SetLogy();
    c->cd(1)->SetGrid();
    TMultiGraph* mg1 = new TMultiGraph();
    TLegend* leg1 = new TLegend(0.70, 0.70, 0.89, 0.89);
    // ---- 2) intensidad acumulada frente a la energia
    TMultiGraph* mg2 = new TMultiGraph();
    TLegend* leg2 = new TLegend(0.15, 0.65, 0.35, 0.89);
    // ---- 3) intensidad en el estado k (suma sobre archivos)
    TMultiGraph* mg3 = new TMultiGraph();
    TLegend* leg3 = new TLegend(0.70, 0.70, 0.89, 0.89);

    double ymax2 = 0;
    for(size_t k = 0; k < orbitales.size(); ++k)
    {
        const std::string& o = orbitales[k];
        const int col = colores[k % colores.size()];
        auto it = puntos.find(o);
        if(it == puntos.end() || it->second.empty())
            continue;

        // 1) puntos con intensidad > 0 (escala log)
        TGraph* g1 = new TGraph();
        for(const auto& [e, w] : it->second)
            if(w > 0)
                g1->SetPoint(g1->GetN(), e - efMin, w);
        g1->SetMarkerStyle(20 + k);
        g1->SetMarkerColor(col);
        mg1->Add(g1, "P");
        leg1->AddEntry(g1, o.c_str(), "p");

        // 2) acumulada ordenada en energia
        Puntos ord = it->second;
        std::sort(ord.begin(), ord.end());
        TGraph* g2 = new TGraph();
        double acum = 0;
        for(const auto& [e, w] : ord)
        {
            acum += w;
            g2->SetPoint(g2->GetN(), e - efMin, acum);
        }
        g2->SetMarkerStyle(20 + k);
        g2->SetMarkerSize(0.8);
        g2->SetMarkerColor(col);
        g2->SetLineColor(col);
        g2->SetLineWidth(2);
        mg2->Add(g2, "LP");
        leg2->AddEntry(g2, o.c_str(), "lp");
        ymax2 = std::max(ymax2, acum);
        auto ex = esperado.find(o);
        if(ex != esperado.end())
            ymax2 = std::max(ymax2, ex->second);

        // 3) intensidad por indice de estado
        TGraph* g3 = new TGraph();
        auto itIdx = porIdx.find(o);
        if(itIdx != porIdx.end())
            for(const auto& [idx, w] : itIdx->second)
                if(w > 0)
                    g3->SetPoint(g3->GetN(), idx, w);
        g3->SetMarkerStyle(20 + k);
        g3->SetMarkerColor(col);
        g3->SetLineColor(col);
        if(g3->GetN() > 0)
        {
            mg3->Add(g3, "LP");
            leg3->AddEntry(g3, o.c_str(), "lp");
        }
    }

    c->cd(1);
    mg1->SetTitle((std::string("Intensidad por estado") + ejeE + ejeY).c_str());
    mg1->DrawClone("A");
    for(TLegend* l : {leg1, leg2, leg3})
    {
        l->SetTextSize(0.04);
        l->SetBorderSize(1);
    }
    leg1->Draw();

    c->cd(2)->SetGrid();
    mg2->SetTitle((std::string("Intensidad acumulada") + ejeE + ejeY).c_str());
    mg2->SetMinimum(0);
    mg2->SetMaximum(1.2 * ymax2);
    mg2->DrawClone("A");
    leg2->Draw();
    // lineas del valor esperado (huecos del orbital en el Li7 g.s.)
    //  gPad->Update();
    for(size_t k = 0; k < orbitales.size(); ++k)
    {
        auto ex = esperado.find(orbitales[k]);
        if(ex == esperado.end())
            continue;
        TLine* l = new TLine(gPad->GetUxmin(), ex->second, gPad->GetUxmax(), ex->second);
        l->SetLineColor(colores[k % colores.size()]);
        l->SetLineStyle(2);
        l->Draw();
    }

    c->cd(3)->SetLogy();
    c->cd(3)->SetGrid();
    mg3->SetTitle(
        "Convergencia: intensidad del estado k (suma de archivos);indice k del estado;(2J_{f}+1)/(2J_{i}+1) C^{2}S");
    mg3->DrawClone("A");
    leg3->Draw();

    c->Modified();
    c->Update();
    c->SaveAs("sfo_tls_regla_suma.png");
    std::cout << "\nGrafica guardada en sfo_tls_regla_suma.png (carpeta de trabajo actual)\n";
}

void sum_sfo_tls()
{
    // ---------------- variables de usuario ----------------
    std::string path = "../../../Tese/Li7-Li8"; // carpeta con los log_*.txt
    std::vector<std::string> orbitales = {"p1/2", "p3/2", "d3/2", "d5/2", "s1/2"}; // orbitales a sumar y graficar
    // Huecos esperados (2j+1 - ocupacion de neutrones en el Li7 g.s.) para dibujar la linea
    // horizontal en la grafica acumulada. Anade tambien "p1/2" y "p3/2" si conoces la ocupacion.
    std::map<std::string, double> esperado = {{"d3/2", 4.0}, {"d5/2", 6.0}};
    // -------------------------------------------------------

    // Buscar archivos log_*.txt y ordenarlos por 2J y paridad
    const std::regex reNombre(R"(_tr_j(\d+)([np])_j(\d+)([np])\.txt$)");
    std::vector<std::pair<int, fs::path>> ficheros;
    for(const auto& e : fs::directory_iterator(path))
    {
        const std::string nombre = e.path().filename().string();
        std::smatch m;
        if(nombre.rfind("log_", 0) == 0 && std::regex_search(nombre, m, reNombre))
            ficheros.push_back({std::stoi(m[1]) * 2 + (m[2] == "p" ? 1 : 0), e.path()});
    }
    std::sort(ficheros.begin(), ficheros.end());
    if(ficheros.empty())
    {
        std::cerr << "No se encontraron archivos log_*.txt en " << path << "\n";
    }

    std::map<std::string, double> totSimple, totPond;
    std::map<std::string, std::string> archivos;
    std::map<std::string, Puntos> puntos;                // orbital -> (Ef, w*C2S)
    std::map<std::string, std::map<int, double>> porIdx; // orbital -> indice k -> w*C2S
    double efMin = 1e30;

    std::cout << std::left << std::setw(8) << "archivo" << std::setw(10) << "orbital" << std::right << std::setw(10)
              << "N_estados" << std::setw(12) << "SumC2S" << std::setw(14) << "SumPond" << "\n"
              << std::string(54, '-') << "\n";

    for(const auto& [orden, f] : ficheros)
    {
        std::smatch m;
        const std::string nombre = f.filename().string();
        std::regex_search(nombre, m, reNombre);
        const std::string corto = "j" + m[1].str() + m[2].str();
        const int tjfNombre = std::stoi(m[1]);                             // 2Jf segun el nombre del archivo
        const int tjiNombre = std::stoi(m[3]);                             // 2Ji segun el nombre del archivo
        const double peso = double(tjfNombre + 1) / double(tjiNombre + 1); // (2Jf+1)/(2Ji+1)

        bool hay = false;
        for(const auto& [label, filas] : leerArchivo(f))
        {
            const std::string clave = claveOrbital(label);
            if(std::find(orbitales.begin(), orbitales.end(), clave) == orbitales.end())
                continue;
            hay = true;
            double s = 0;
            for(const auto& r : filas)
            {
                s += r.c2s;
                puntos[clave].push_back({r.ef, peso * r.c2s});
                porIdx[clave][r.idx] += peso * r.c2s;
                efMin = std::min(efMin, r.ef);
            }
            const double w = peso * s;
            totSimple[clave] += s;
            totPond[clave] += w;
            archivos[clave] += corto + " ";
            std::cout << std::left << std::setw(8) << corto << std::setw(10) << label << std::right << std::setw(10)
                      << filas.size() << std::fixed << std::setprecision(4) << std::setw(12) << s << std::setw(14) << w
                      << "\n";
        }
        if(!hay)
            std::cout << std::left << std::setw(8) << corto << "(sin informacion de los orbitales pedidos)\n";
    }

    std::cout << "\n=== TOTAL sobre todos los archivos ===\n"
              << std::left << std::setw(10) << "orbital" << std::right << std::setw(12) << "SumC2S" << std::setw(14)
              << "SumPond" << "   archivos\n";
    for(const auto& o : orbitales)
        std::cout << std::left << std::setw(10) << o << std::right << std::fixed << std::setprecision(4)
                  << std::setw(12) << totSimple[o] << std::setw(14) << totPond[o] << "   " << archivos[o] << "\n";

    auto subtotal = [&](const char* nombre, const char* o1, const char* o2)
    {
        std::cout << std::left << std::setw(10) << nombre << std::right << std::setw(12)
                  << totSimple[o1] + totSimple[o2] << std::setw(14) << totPond[o1] + totPond[o2] << "\n";
    };
    subtotal("p1/2+p3/2", "p1/2", "p3/2");
    subtotal("d3/2+d5/2", "d3/2", "d5/2");

    if(puntos.empty())
    {
        std::cerr << "No hay datos que graficar (revisa path y orbitales).\n";
        return;
    }
    graficar(orbitales, puntos, porIdx, efMin, esperado);
}