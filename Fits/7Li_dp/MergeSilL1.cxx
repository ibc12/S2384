#include "ActKinematics.h"
#include "ActMergerData.h"

#include "ROOT/RDataFrame.hxx"

#include "TCanvas.h"
#include "TColor.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TVirtualPad.h"

#include "AngComparator.h"
#include "AngDifferentialXS.h"
#include "AngFitter.h"
#include "AngGlobals.h"
#include "AngIntervals.h"
#include "FitInterface.h"
#include "Interpolators.h"
#include "PhysExperiment.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "../../PrettyStyle.C"
#include "../Histos.h"

using Models = std::vector<std::pair<std::string, std::string>>; // {nombre, fichero}
using ModelsMap = std::map<std::string, Models>;                 // {pico, modelos}

// ---------------------------------------------------------------- utilidades
std::string Trim(const std::string& s)
{
    const char* ws {" \t\r\n"};
    auto b {s.find_first_not_of(ws)};
    if(b == std::string::npos)
        return "";
    auto e {s.find_last_not_of(ws)};
    return s.substr(b, e - b + 1);
}

// Las rutas del comps.conf son relativas al directorio de 7Li_dp (donde vive el .conf)
std::string ResolvePath(const std::string& baseDir, const std::string& path)
{
    if(!path.empty() && path.front() == '/')
        return path; // absoluta
    return baseDir + path;
}

// Lee el comps.conf: secciones [g0], [v0]... con lineas "nombre: ruta".
// Ignora [Draw] y las opciones tipo "logy: 1"
ModelsMap ReadCompsConf(const std::string& confPath, const std::string& baseDir)
{
    ModelsMap out;
    std::ifstream in(confPath);
    if(!in.is_open())
    {
        std::cout << "[MergeSilL1] WARNING: no se puede abrir " << confPath << '\n';
        return out;
    }
    std::string line, section;
    while(std::getline(in, line))
    {
        line = Trim(line);
        if(line.empty() || line[0] == '#')
            continue;
        if(line.front() == '[' && line.back() == ']')
        {
            section = line.substr(1, line.size() - 2);
            continue;
        }
        if(section.empty() || section == "Draw")
            continue;
        auto pos {line.find(':')}; // los nombres no llevan ':', las rutas tampoco
        if(pos == std::string::npos)
            continue;
        auto name {Trim(line.substr(0, pos))};
        auto value {Trim(line.substr(pos + 1))};
        if(name == "logy") // opciones por pico, no son modelos
            continue;
        // Nombres repetidos (p.ej. d52 y d32 con la misma etiqueta) -> desambiguar
        auto& vec {out[section]};
        int rep {1};
        auto base {name};
        while(std::any_of(vec.begin(), vec.end(), [&](const auto& p) { return p.first == name; }))
            name = base + " #" + std::to_string(++rep);
        vec.emplace_back(name, ResolvePath(baseDir, value));
    }
    return out;
}

// Lee el TGraphErrors "g<peak>" que DifferentialXS::Write guarda en el .root.
// Ese grafo conserva en EX la semianchura de cada bin (necesaria para Comparator::ProcessTheo).
// Devuelve un grafo vacio si no existe el fichero o el pico.
TGraphErrors* ReadXS(const std::string& path, const std::string& peak)
{
    std::unique_ptr<TFile> f {TFile::Open(path.c_str())};
    if(!f || f->IsZombie())
    {
        std::cout << "[MergeSilL1] WARNING: no se puede abrir " << path << '\n';
        return new TGraphErrors();
    }
    auto* gin {f->Get<TGraphErrors>(("g" + peak).c_str())};
    if(!gin)
    {
        std::cout << "[MergeSilL1] WARNING: no esta g" << peak << " en " << path << '\n';
        return new TGraphErrors();
    }
    // Clon para que el grafo sobreviva al cierre del fichero
    auto* g {(TGraphErrors*)gin->Clone()};
    // Ficheros generados antes del cambio en DifferentialXS::Do tienen EX = 0
    for(int i = 0; i < g->GetN(); ++i)
    {
        if(g->GetErrorX(i) <= 0)
        {
            std::cout << "[MergeSilL1] WARNING: g" << peak << " en " << path
                      << " sin semianchura en EX: hay que regenerar las xs\n";
            break;
        }
    }
    return g;
}

// Junta dos graficos: primero L1 y luego sil (para mantener el orden)
TGraphErrors* MergeGraphs(TGraphErrors* gL1, TGraphErrors* gSil)
{
    auto* g {new TGraphErrors()};
    for(auto* src : {gL1, gSil})
    {
        for(int i = 0; i < src->GetN(); ++i)
        {
            double x, y;
            src->GetPoint(i, x, y);
            int n = g->GetN();
            g->SetPoint(n, x, y);
            g->SetPointError(n, src->GetErrorX(i), src->GetErrorY(i));
        }
    }
    return g;
}

// ---------------------------------------------------------------- dibujo
// Crea un Comparator, le anade los modelos, ajusta y dibuja en el pad dado
void RunComparator(const std::string& title, TGraphErrors* g, const Models& models, TVirtualPad* pad)
{
    pad->cd();
    if(models.empty())
    {
        // Sin modelos en el conf: solo los datos (copia sin EX para no dibujar barras horizontales)
        std::cout << "[MergeSilL1] Sin modelos para " << title << ", se dibujan solo los datos\n";
        auto* gdraw {(TGraphErrors*)g->Clone()};
        for(int i = 0; i < gdraw->GetN(); ++i)
            gdraw->SetPointError(i, 0., gdraw->GetErrorY(i));
        gdraw->SetTitle(title.c_str());
        gdraw->Draw("AP");
        return;
    }
    // En el heap para que no se destruya al salir de la funcion
    auto* comp {new Angular::Comparator(title, g)};
    for(const auto& [name, path] : models)
        comp->Add(name, path);
    comp->Fit();
    // Draw dibuja en gPad, asi que hay que seleccionar el pad antes
    // (ademas Draw hace SetSelectedPad(nullptr) al final)
    pad->cd();
    comp->Draw("", true, true, 3, pad);
}

// Un canvas por estado: Merged | Sil | L1  (o solo Merged si onlyMerged)
void DrawState(const std::string& label, TGraphErrors* gMerged, TGraphErrors* gSil, TGraphErrors* gL1,
               const Models& models, bool onlyMerged)
{
    static int idx {};
    auto* c {new TCanvas {TString::Format("cState%d", idx), label.c_str(), onlyMerged ? 700 : 1800, 600}};
    idx++;

    if(onlyMerged)
    {
        RunComparator("Merged " + label, gMerged, models, c->cd());
        return;
    }
    c->Divide(3, 1);
    RunComparator("Merged " + label, gMerged, models, c->cd(1));
    RunComparator("Sil " + label, gSil, models, c->cd(2));
    RunComparator("L1 " + label, gL1, models, c->cd(3));
}

// ---------------------------------------------------------------- pipeline por pico
// Lo necesario para dibujar el merged de un pico en el canvas global
struct PeakEntry
{
    std::string label;
    TGraphErrors* gMerged;
    Models models;
};

// Lectura, fusion y comparacion con los modelos del comps.conf para un pico cualquiera (g0, g1, v0...)
// Si perState = true tambien dibuja el canvas individual del estado
void ProcessPeak(const std::string& peak, const std::string& label, const ModelsMap& confModels, bool onlyMerged,
                 bool perState, std::vector<PeakEntry>& entries)
{
    // .root que escribe DifferentialXS::Write(dir, name) en dir + name + ".root"
    const std::string silPath {"./Outputs/xs_lDependent.root"};
    const std::string l1Path {"../7Li_dp_testL1/Outputs/xs_lDependent.root"};

    auto* gSil {ReadXS(silPath, peak)};
    auto* gL1 {ReadXS(l1Path, peak)};
    if(gSil->GetN() == 0 && gL1->GetN() == 0)
    {
        std::cout << "[MergeSilL1] Sin datos para " << peak << ", se salta\n";
        return;
    }
    auto* gMerged {MergeGraphs(gL1, gSil)};

    Models models;
    if(auto it {confModels.find(peak)}; it != confModels.end())
        models = it->second;
    else
        std::cout << "[MergeSilL1] WARNING: " << peak << " no esta en el comps.conf\n";

    if(perState)
        DrawState(label, gMerged, gSil, gL1, models, onlyMerged);
    entries.push_back({label, gMerged, models});
}

// Un unico canvas con el merged de todos los picos, en una cuadricula
void DrawGlobal(const std::vector<PeakEntry>& entries)
{
    if(entries.empty())
        return;
    const int n {static_cast<int>(entries.size())};
    const int ncols {static_cast<int>(std::ceil(std::sqrt(n)))};
    const int nrows {(n + ncols - 1) / ncols};

    auto* c {new TCanvas {"cGlobal", "Merged - all states", 450 * ncols, 400 * nrows}};
    c->Divide(ncols, nrows);
    for(int i = 0; i < n; ++i)
    {
        const auto& e {entries[i]};
        // Comparator nuevo para este pad (no se reutiliza el del canvas individual)
        RunComparator("Merged " + e.label, e.gMerged, e.models, c->cd(i + 1));
    }
    c->Modified();
    c->Update();
}

// onlyMerged = true  -> un canvas por estado con solo el merged
// onlyMerged = false -> un canvas por estado con Merged | Sil | L1
// perState   = false -> no dibuja los canvas individuales, solo el global
void MergeSilL1(bool onlyMerged = false, bool perState = true)
{
    PrettyStyle();

    // Directorio donde vive el comps.conf (las rutas del .conf son relativas a el)
    const std::string confDir {"../7Li_dp/"};
    auto confModels {ReadCompsConf(confDir + "comps.conf", confDir)};

    std::vector<PeakEntry> entries;
    ProcessPeak("g0", "g.s", confModels, onlyMerged, perState, entries);
    ProcessPeak("g1", "1st Ex", confModels, onlyMerged, perState, entries);
    for(int i = 0; i <= 8; ++i)
    {
        auto peak {"v" + std::to_string(i)};
        ProcessPeak(peak, peak, confModels, onlyMerged, perState, entries);
    }

    DrawGlobal(entries);
}