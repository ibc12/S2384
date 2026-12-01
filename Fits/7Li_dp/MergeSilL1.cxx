#include "ActKinematics.h"
#include "ActMergerData.h"

#include "ROOT/RDataFrame.hxx"

#include "TCanvas.h"
#include "TColor.h"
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

#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "../../PrettyStyle.C"
#include "../Histos.h"

using Models = std::vector<std::pair<std::string, std::string>>; // {nombre, fichero}

// Lee un fichero con columnas x y sy y devuelve un TGraphErrors (vacio si no existe)
TGraphErrors* ReadXS(const std::string& path)
{
    auto* g {new TGraphErrors()};
    std::ifstream in(path);
    if(!in.is_open())
    {
        std::cout << "[MergeSilL1] WARNING: no se puede abrir " << path << '\n';
        return g;
    }
    double x, y, sy;
    while(in >> x >> y >> sy)
    {
        int n = g->GetN();
        g->SetPoint(n, x, y);
        g->SetPointError(n, 0., sy); // ex = 0, ey = sy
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

// Crea un Comparator, le anade los modelos, ajusta y dibuja en el pad dado
void RunComparator(const std::string& title, TGraphErrors* g, const Models& models, TVirtualPad* pad)
{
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
               const Models& modelsMerged, const Models& modelsSingle, bool onlyMerged)
{
    static int idx {};
    auto* c {new TCanvas {TString::Format("cState%d", idx), label.c_str(), onlyMerged ? 700 : 1800, 600}};
    idx++;

    if(onlyMerged)
    {
        RunComparator("Merged " + label, gMerged, modelsMerged, c->cd());
        return;
    }
    c->Divide(3, 1);
    RunComparator("Merged " + label, gMerged, modelsMerged, c->cd(1));
    RunComparator("Sil " + label, gSil, modelsSingle, c->cd(2));
    RunComparator("L1 " + label, gL1, modelsSingle, c->cd(3));
}

// Pipeline para los picos v0..v8: lectura, fusion, comparacion con p-wave y d-wave
void ProcessUnbound(const std::string& peak, bool onlyMerged)
{
    const std::string silPath {"./Outputs/xs/" + peak + "_xs_lDependent.dat"};
    const std::string l1Path {"../7Li_dp_testL1/Outputs/xs/" + peak + "_xs_lDependent.dat"};
    // const std::string pWave {"./Inputs/Preliminary_xs_p_d_waves_unbound/p_wave/fresco/fort.202"};
    // const std::string dWave {"./Inputs/Preliminary_xs_p_d_waves_unbound/d_wave/fresco/fort.202"};
    const std::string pWave {"../MarioCalculations/7Li(d,p)Prior_L3narrow_L1wide/personal_calculations/L1/ADWA_prior_FR_L1_big_bin/fort.202"};
    const std::string dWave {"../MarioCalculations/7Li(d,p)Prior_L3narrow_L1wide/personal_calculations/L2/ADWA_prior_FR_L2_big_bin/fort.202"};

    auto* gSil {ReadXS(silPath)};
    auto* gL1 {ReadXS(l1Path)};
    if(gSil->GetN() == 0 && gL1->GetN() == 0)
    {
        std::cout << "[MergeSilL1] Sin datos para " << peak << ", se salta\n";
        return;
    }
    auto* gMerged {MergeGraphs(gL1, gSil)};

    Models models {{"p-wave", pWave}, {"d-wave", dWave}};
    DrawState(peak, gMerged, gSil, gL1, models, models, onlyMerged);
}

// onlyMerged = true  -> un canvas por estado con solo el merged
// onlyMerged = false -> un canvas por estado con Merged | Sil | L1
void MergeSilL1(bool onlyMerged = false)
{
    PrettyStyle();

    // ---------- g0 (ground state) ----------
    auto* g_sil_xs {ReadXS("./Outputs/xs/g0_xs_lDependent.dat")};
    auto* g_L1_xs {ReadXS("../7Li_dp_testL1/Outputs/xs/g0_xs_lDependent.dat")};
    auto* g_merged {MergeGraphs(g_L1_xs, g_sil_xs)};

    // OJO: en el original el merged de g.s. no llevaba DA1pcorr, pero Sil y L1 si
    Models gsMerged {
        {"ADWA", "../7Li_dp/Inputs/gs_ADWA/fort.202"},
        {"ADWA DWUCK", "../FranckCalculations/DWUCK4_personal_calculations/good_calculations/gs/xs_dw4.n"}};
    Models gsSingle {{"DA1pcorr", "./Inputs/gs_DA1pcorr_Delaroche/21.g0"}};
    gsSingle.insert(gsSingle.end(), gsMerged.begin(), gsMerged.end());
    DrawState("g.s", g_merged, g_sil_xs, g_L1_xs, gsMerged, gsSingle, onlyMerged);

    // ---------- g1 (1st excited state) ----------
    auto* g_sil_xs_1st {ReadXS("./Outputs/xs/g1_xs_lDependent.dat")};
    auto* g_L1_xs_1st {ReadXS("../7Li_dp_testL1/Outputs/xs/g1_xs_lDependent.dat")};
    auto* g_merged_1st {MergeGraphs(g_L1_xs_1st, g_sil_xs_1st)};

    Models g1Models {
        {"DA1pcorr", "./Inputs/g1_DA1pcorr_Delaroche/21.g1"},
        {"ADWA", "../7Li_dp/Inputs/gs_ADWA/fort.203"},
        {"ADWA DWUCK", "../FranckCalculations/DWUCK4_personal_calculations/good_calculations/g1/xs_dw4.n"}};
    DrawState("1st Ex", g_merged_1st, g_sil_xs_1st, g_L1_xs_1st, g1Models, g1Models, onlyMerged);

    // ---------- v0 ... v8 (estados no ligados) ----------
    for(int i = 0; i <= 8; ++i)
        ProcessUnbound("v" + std::to_string(i), onlyMerged);
}