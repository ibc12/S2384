// Scan_lDependent.C
// Barrido sistemático sobre el espectro de Ex de 7Li(d,p):
//   1) Ajuste con el número MÁXIMO de picos (tabla FullModel()).
//   2) Eliminación de picos:
//        a) quitando cada pico de uno en uno respecto al modelo completo
//        b) eliminación paso a paso (backward): en cada paso se quita el pico cuya ausencia
//           da el menor BIC (o AIC); se para cuando quitar cualquier pico empeora el criterio.
//   3) Cambio de L del BWL: para cada Voigt se prueba Voigt sin BWL, L = 0, 1, 2, dejando el
//      resto igual, sobre el modelo completo o sobre el reducido.
//   Opcional:
//   - doAng: para cada configuración, ajuste por intervalos angulares (Angular::Fitter) y chi2
//     sumado sobre todos los intervalos.
//   - theoConf: para el modelo completo y el reducido, sección eficaz de cada pico comparada con
//     los cálculos de FRESCO para cada L (Angular::Comparator): chi2 y SF por L.
//
// Uso (en el directorio de Fit_lDependent.C):
//   root -l -b -q 'Scan_lDependent.C("remove")'                         // eliminación de picos
//   root -l -b -q 'Scan_lDependent.C("lscan")'                          // cambio de L, modelo completo
//   root -l -b -q 'Scan_lDependent.C("remove,lscan", false, true)'      // L sobre el modelo reducido
//   root -l -b -q 'Scan_lDependent.C("remove,lscan", true)'             // + chi2 por intervalos
//   root -l -b -q 'Scan_lDependent.C("remove", false, false, "./lscan_theo.conf")' // + xs vs teoría
//
// Nombres: en la tabla cada pico tiene su etiqueta (g0, v9, ...). Fitters::Interface/Model exigen
// claves consecutivas por tipo (v0..vN-1: el Model nombra los parámetros por posición y
// Runner::SetInitial busca la clave del Interface entre esas etiquetas). Por eso, al quitar picos,
// la macro renumera las claves internas en el orden de la tabla. Para el modelo completo
// clave = etiqueta. Los resultados se muestran siempre con la etiqueta de la tabla.
//
// Resultados en ./Outputs/scan/ (results.csv, params.csv, xs_theory.csv). Al relanzar, lo ya
// ajustado se lee de ahí. Borra los .csv si cambias la tabla, los datos o los ajustes globales.
#include "ActMergerData.h"

#include "ROOT/RDataFrame.hxx"

#include "TCanvas.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

#include "AngComparator.h"
#include "AngDifferentialXS.h"
#include "AngFitter.h"
#include "AngGlobals.h"
#include "AngIntervals.h"
#include "FitInterface.h"
#include "FitModel.h"
#include "FitRunner.h"
#include "FitUtils.h"
#include "Interpolators.h"
#include "PhysExperiment.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../Histos.h"

namespace ScanLD
{
// ============================== Ajustes globales ==============================
const std::string kOutDir {"./Outputs/scan/"};
const std::string kSigmaFile {"../../Simulation/Outputs/7Li/test_ang_straggling/sigmas_7Li_2H_1H_1-4AngStr.root"};
const std::string kSimDir {"../../Simulation/Outputs/7Li/"};
const std::string kNormFile {"../norm/7Li_norm.dat"};
const double kEffScale {0.946};
const double kExMin {-1};
const double kExMax {10};
const double kSn {2.03262};                                             // Sn(8Li) [MeV]
const double kR {(std::pow(7, 1. / 3.) + std::pow(1, 1. / 3.)) * 1.25}; // radio de canal [fm]
const double kMu {7. * 1. / (7. + 1.) * 931.5};                         // masa reducida [MeV]
const double kSigmaInit {0.135};
const double kMeanWindow {0.2}; // la media puede moverse +-0.2 MeV respecto a la tabla
const int kNConv {4096};
const std::vector<int> kLs {-1, 0, 1, 2}; // -1 = Voigt normal, sin BWL
const bool kUseBIC {true};                // criterio para la eliminación paso a paso (false -> AIC)
// Intervalos angulares (como en Ang_lDependent)
const double kThetaMin {15};
const double kThetaMax {100};
const double kThetaStep {7.5};

// ============================== Tabla de picos ==============================
enum class Kind
{
    Gauss,
    Voigt,
    PS
};
Kind KindOf(const std::string& n)
{
    if(n.rfind("ps", 0) == 0)
        return Kind::PS;
    if(n.rfind("g", 0) == 0)
        return Kind::Gauss;
    return Kind::Voigt;
}
int NPar(Kind k)
{
    return k == Kind::Gauss ? 3 : (k == Kind::Voigt ? 4 : 1);
}

struct PeakDef
{
    std::string name; // etiqueta (la tuya); la clave interna se asigna en MakeKeys
    double amp {};
    double mean {};
    double gamma {};
    double gmin {-1};
    double gmax {-1};
    int L {-1};
    bool removable {true};
    double ampMin {-1};
    double ampMax {-1};
    double effEx {-1}; // Ex de la simulación de eficiencia (-1 -> la más cercana a mean)
    double thMin {-1}; // rango angular fiable de la xs (como xsRanges); -1 -> sin recorte
    double thMax {-1};
    Kind GetKind() const { return KindOf(name); }
};
using Config = std::vector<PeakDef>;

PeakDef G(const std::string& n, double amp, double mean, bool removable, double effEx, double thMin, double thMax)
{
    PeakDef p;
    p.name = n;
    p.amp = amp;
    p.mean = mean;
    p.removable = removable;
    p.effEx = effEx;
    p.thMin = thMin;
    p.thMax = thMax;
    return p;
}
PeakDef V(const std::string& n, double amp, double mean, double gamma, double gmin, double gmax, int L, bool removable,
          double effEx, double thMin, double thMax)
{
    PeakDef p {G(n, amp, mean, removable, effEx, thMin, thMax)};
    p.gamma = gamma;
    p.gmin = gmin;
    p.gmax = gmax;
    p.L = L;
    return p;
}
PeakDef PS(const std::string& n, double amp)
{
    PeakDef p;
    p.name = n;
    p.amp = amp;
    p.removable = false;
    return p;
}

// Modelo con el número MÁXIMO de picos = tu Fit_lDependent.C.
// L = los de tus AddBWL en Fit_lDependent (índice de AddBWL = número del Voigt):
//   v0 L1, v1 sin BWL (comentado), v2 L1, v3 L1, v4 L2, v5 L2, v6 L2, v7 L1, v8 L1, v9 L0
// (OJO: en Ang_lDependent tienes v1 -> L2 y v9 -> L1; esta macro usa los mismos L en los dos ajustes.)
// Cambios en los valores iniciales: g1 empieza en 20 (no en 0, que es su límite), gamma de v1 = 0.3
// (estaba en 0.01, fuera de [0.1, 2]) y gamma de v5 = 0.8 (estaba justo en su límite superior).
// Columnas eficiencia/rango angular: tus eff.Add y xsRanges de Ang_lDependent.
Config FullModel()
{
    // v7 sin límites propios de amplitud: usa los de Interface por defecto [0, 100000]
    // (para volver a ponerlos: v7.ampMin = 5; v7.ampMax = 1000;)
    auto v7 {V("v7", 5, 7.0, 0.4, 0.1, 0.8, 1, true, 7.100, 45.75, 94)};
    return {
        G("g0", 200, 0.00, false, 0.000, 29, 64),
        G("g1", 20, 0.98, false, 0.981, 28.5, 67.5),
        V("v0", 60, 2.20, 0.01, 0.005, 0.1, 1, false, 2.255, 33.5, 72.5),
        V("v1", 5, 2.85, 0.3, 0.1, 2, -1, true, 2.700, 36, 77.6),
        V("v2", 20, 3.30, 1, 0.5, 1.5, 1, true, 3.210, 35.5, 78),
        V("v3", 15, 3.90, 0.65, 0.001, 1, 1, true, 4.100, 37.75, 83),
        V("v4", 15, 5.20, 0.65, 0.03, 1, 2, true, 5.400, 41, 94),
        V("v5", 15, 5.70, 0.8, 0.01, 1, 2, true, 6.100, 43, 97),
        V("v6", 10, 6.30, 0.035, 0.003, 0.1, 2, true, 6.530, 44, 98),
        v7,
        V("v8", 5, 7.60, 0.4, 0.1, 0.8, 1, true, 8.000, 46, 86),
        V("v9", 15, 4.60, 0.65, 0.1, 1.5, 0, true, 4.600, 40, 86),
        PS("ps0", 0.0005),
    };
}

// Claves internas consecutivas por tipo, en el orden de la tabla
std::map<std::string, std::string> MakeKeys(const Config& c)
{
    std::map<std::string, std::string> k;
    int ig {}, iv {}, ip {};
    for(const auto& p : c)
    {
        if(p.GetKind() == Kind::Gauss)
            k[p.name] = "g" + std::to_string(ig++);
        else if(p.GetKind() == Kind::Voigt)
            k[p.name] = "v" + std::to_string(iv++);
        else
            k[p.name] = "ps" + std::to_string(ip++);
    }
    return k;
}
int KeyIndex(const std::string& key)
{
    return std::stoi(key.substr(key.find_first_of("0123456789")));
}

// Lo que Interface::EndAddingStates deja en GetKeys(): g..., v..., ps..., cada tipo por número
std::vector<std::string> ExpectedKeys(const Config& c)
{
    auto k {MakeKeys(c)};
    std::vector<std::string> out;
    for(auto kind : {Kind::Gauss, Kind::Voigt, Kind::PS})
        for(const auto& p : c)
            if(p.GetKind() == kind)
                out.push_back(k[p.name]);
    return out;
}

// ============================== Datos (se leen una sola vez) ==============================
TH1D* gHEx {};
TH1D* gHPS {};
Angular::Intervals* gIvs {};
Interpolators::Sigmas* gSigmas {};
bool gDoAng {false};
std::string gTheoConf {};
// teoría por pico (etiqueta) -> lista (modelo, fichero)
std::map<std::string, std::vector<std::pair<std::string, std::string>>> gTheo;

void LoadData(bool withIvs)
{
    // Sin ImplicitMT a propósito: un Foreach que llena Intervals desde varios hilos no es seguro
    ROOT::RDataFrame df {"Final_Tree", "../../PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root"};
    auto def {df.Filter([](ActRoot::MergerData& m) { return m.fLight.IsFilled() == true; }, {"MergerData"})};
    auto hEx {def.Histo1D(S2384Fit::Exdp_7Li, "Ex")};
    ROOT::RDataFrame phase {"SimulationTTree", "../../Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_1_pPS_0.root"};
    auto hPS {phase.Histo1D(S2384Fit::Exdp_7Li, "Eex_side", "weight")};
    if(withIvs)
    {
        gIvs = new Angular::Intervals {kThetaMin, kThetaMax, S2384Fit::Exdp_7Li, kThetaStep, 1};
        def.Foreach([](double thetacm, double ex) { gIvs->Fill(thetacm, ex); }, {"ThetaCM", "Ex"});
        phase.Foreach([](double thetacm, double ex, double weight) { gIvs->FillPS(0, thetacm, ex, weight); },
                      {"theta3CM", "Eex_side", "weight"});
        gIvs->TreatPS(0, 0.2);
    }
    gHEx = static_cast<TH1D*>(hEx->Clone("hExScan"));
    gHEx->SetDirectory(nullptr);
    gHPS = static_cast<TH1D*>(hPS->Clone("hPSScan"));
    gHPS->SetDirectory(nullptr);
    gHPS->SetTitle("1n PS");
    gSigmas = new Interpolators::Sigmas;
    gSigmas->Read(kSigmaFile);
}

// Mismo formato que comps.conf: [etiqueta] y líneas "modelo : fichero" (solo valores con '/')
void ReadTheoConf(const std::string& file)
{
    std::ifstream in {file};
    if(!in)
        throw std::runtime_error("Scan_lDependent: no puedo abrir " + file);
    std::string header {"global"};
    std::string line;
    auto trim = [](std::string s)
    {
        s.erase(0, s.find_first_not_of(" \t"));
        s.erase(s.find_last_not_of(" \t") + 1);
        return s;
    };
    while(std::getline(in, line))
    {
        line = trim(line);
        if(line.empty() || line[0] == '#' || line[0] == '%')
            continue;
        if(line.front() == '[' && line.back() == ']')
        {
            header = line.substr(1, line.size() - 2);
            continue;
        }
        auto sep {line.find(':')};
        if(sep == std::string::npos)
            continue;
        auto key {trim(line.substr(0, sep))};
        auto val {trim(line.substr(sep + 1))};
        if(val.find('/') != std::string::npos)
            gTheo[header].push_back({key, val});
    }
}

// ============================== Resultados y caché ==============================
struct Result
{
    std::string sig;
    std::string tag;
    std::string fitFile;
    double chi2 {};
    double minfcn {};
    int ndf {};
    int nfree {};
    int status {-1};
    int cov {-1};
    int nAtBound {};
    double angChi2 {};
    int angNdf {};
    std::map<std::string, std::vector<double>> par; // por etiqueta
    std::map<std::string, std::vector<double>> err;
    int NBins() const { return ndf + nfree; }
    double AIC() const { return chi2 + 2. * nfree; }
    double BIC() const { return chi2 + nfree * std::log(std::max(NBins(), 1)); }
    double Crit() const { return kUseBIC ? BIC() : AIC(); }
    bool Ok() const { return status == 0; }
};
std::map<std::string, Result> gCache;

std::string LTag(int L)
{
    return L < 0 ? "V" : "L" + std::to_string(L);
}

std::string Signature(const Config& c)
{
    std::string s;
    for(const auto& p : c)
    {
        s += p.name;
        if(p.GetKind() == Kind::Voigt)
            s += ":" + LTag(p.L);
        s += "|";
    }
    return s;
}

std::vector<std::string> Split(const std::string& s, char d)
{
    std::vector<std::string> out;
    std::string tok;
    std::istringstream ss {s};
    while(std::getline(ss, tok, d))
        out.push_back(tok);
    return out;
}

void ReadCache()
{
    std::ifstream in {kOutDir + "results.csv"};
    std::string line;
    std::getline(in, line); // cabecera
    while(std::getline(in, line))
    {
        auto f {Split(line, ',')};
        if(f.size() < 12)
            continue;
        Result r;
        r.sig = f[0];
        r.tag = f[1];
        r.fitFile = f[2];
        r.chi2 = std::stod(f[3]);
        r.minfcn = std::stod(f[4]);
        r.ndf = std::stoi(f[5]);
        r.nfree = std::stoi(f[6]);
        r.status = std::stoi(f[7]);
        r.cov = std::stoi(f[8]);
        r.nAtBound = std::stoi(f[9]);
        r.angChi2 = std::stod(f[10]);
        r.angNdf = std::stoi(f[11]);
        gCache[r.sig] = r;
    }
    std::ifstream inp {kOutDir + "params.csv"};
    std::getline(inp, line);
    while(std::getline(inp, line))
    {
        auto f {Split(line, ',')};
        if(f.size() < 5 || !gCache.count(f[0]))
            continue;
        auto& r {gCache[f[0]]};
        auto ip {static_cast<size_t>(std::stoi(f[2]))};
        auto& vp {r.par[f[1]]};
        auto& ve {r.err[f[1]]};
        if(vp.size() <= ip)
        {
            vp.resize(ip + 1);
            ve.resize(ip + 1);
        }
        vp[ip] = std::stod(f[3]);
        ve[ip] = std::stod(f[4]);
    }
    if(!gCache.empty())
        std::cout << "Caché: " << gCache.size() << " configuraciones ya ajustadas en " << kOutDir << '\n';
}

void AppendCache(const Result& r)
{
    bool newRes {gSystem->AccessPathName((kOutDir + "results.csv").c_str())};
    std::ofstream o {kOutDir + "results.csv", std::ios::app};
    if(newRes)
        o << "sig,tag,fitfile,chi2,minfcn,ndf,nfree,status,cov,natbound,angchi2,angndf\n";
    o.precision(10);
    o << r.sig << ',' << r.tag << ',' << r.fitFile << ',' << r.chi2 << ',' << r.minfcn << ',' << r.ndf << ',' << r.nfree
      << ',' << r.status << ',' << r.cov << ',' << r.nAtBound << ',' << r.angChi2 << ',' << r.angNdf << '\n';
    bool newPar {gSystem->AccessPathName((kOutDir + "params.csv").c_str())};
    std::ofstream op {kOutDir + "params.csv", std::ios::app};
    if(newPar)
        op << "sig,peak,ipar,value,error\n";
    op.precision(10);
    for(const auto& [name, v] : r.par)
        for(size_t i = 0; i < v.size(); i++)
            op << r.sig << ',' << name << ',' << i << ',' << v[i] << ',' << r.err.at(name)[i] << '\n';
}

// ============================== Construcción del ajuste ==============================
void AddBWLs(Fitters::Model& m, const Config& c)
{
    auto keys {MakeKeys(c)};
    for(const auto& p : c)
        if(p.GetKind() == Kind::Voigt && p.L >= 0)
            m.AddBWL(KeyIndex(keys[p.name]), p.L, kSn, kMu, kR);
}

double Clamp(double x, double lo, double hi)
{
    return std::min(std::max(x, lo), hi);
}

std::string EffFile(const PeakDef& p)
{
    static const std::vector<double> sims {0.000, 0.981, 2.255, 2.700, 3.210, 4.100,
                                           4.600, 5.400, 6.100, 6.530, 7.100, 8.000};
    double ex {p.effEx >= 0 ? p.effEx : p.mean};
    double best {sims.front()};
    for(double s : sims)
        if(std::abs(s - ex) < std::abs(best - ex))
            best = s;
    return kSimDir + TString::Format("2H_1H_TRIUMF_Eex_%.3f_nPS_0_pPS_0.root", best).Data();
}

double AlignMin(double x)
{
    if(x <= kThetaMin)
        return kThetaMin;
    if(x >= kThetaMax)
        return kThetaMax;
    double n {(x - kThetaMin) / kThetaStep};
    if(std::abs(n - std::round(n)) < 1.e-9)
        n = std::round(n);
    return std::min(kThetaMax, kThetaMin + std::ceil(n) * kThetaStep);
}
double AlignMax(double x)
{
    if(x >= kThetaMax)
        return kThetaMax;
    if(x <= kThetaMin)
        return kThetaMin;
    double n {(x - kThetaMin) / kThetaStep};
    if(std::abs(n - std::round(n)) < 1.e-9)
        n = std::round(n);
    return std::max(kThetaMin, kThetaMin + std::floor(n) * kThetaStep);
}

// Sección eficaz vs teoría
struct XSRow
{
    std::string sig, tag, peak, model;
    double sf {}, usf {}, chi2 {};
    int ndf {};
};
std::vector<XSRow> gXSRows;
std::set<std::string> gXSDone;

void ReadXSCache()
{
    std::ifstream in {kOutDir + "xs_theory.csv"};
    std::string line;
    std::getline(in, line);
    while(std::getline(in, line))
    {
        auto f {Split(line, ',')};
        if(f.size() < 8)
            continue;
        gXSRows.push_back({f[0], f[1], f[2], f[3], std::stod(f[4]), std::stod(f[5]), std::stod(f[6]), std::stoi(f[7])});
        gXSDone.insert(f[0]);
    }
}

// Ajuste por intervalos angulares (con las mismas formas que el ajuste total) y, si se pide,
// secciones eficaces + Comparator con la teoría de cada L.
void AngStep(Result& r, const Config& c, bool doXS)
{
    Angular::Fitter fitter {gIvs};
    fitter.Configure(r.fitFile);
    fitter.ApplyLambdaToModels(
        [&c](Fitters::Model& m)
        {
            m.SetNConvolutionPoints(kNConv);
            AddBWLs(m, c);
        });
    fitter.Run();
    r.angChi2 = 0;
    r.angNdf = 0;
    for(const auto& res : fitter.GetTFitResults())
    {
        r.angChi2 += res.Chi2();
        r.angNdf += res.Ndf();
    }
    if(!doXS || gTheo.empty() || gXSDone.count(r.sig))
        return;

    auto keys {MakeKeys(c)};
    Interpolators::Efficiency eff;
    std::vector<std::string> xsKeys;
    for(const auto& p : c)
    {
        if(p.GetKind() == Kind::PS)
            continue;
        eff.Add(keys[p.name], EffFile(p), "effCMside");
        xsKeys.push_back(keys[p.name]);
    }
    eff.Scale(kEffScale);
    PhysUtils::Experiment exp {kNormFile};
    Angular::DifferentialXS xs {gIvs, &fitter, &eff, &exp};
    xs.DoFor(xsKeys);
    for(const auto& p : c)
    {
        if(p.GetKind() == Kind::PS || p.thMin < 0)
            continue;
        xs.TrimX(keys[p.name], AlignMax(std::min(p.thMax, kThetaMax)), false);
        xs.TrimX(keys[p.name], AlignMin(std::max(p.thMin, kThetaMin)), true);
    }
    auto fout {std::make_unique<TFile>((kOutDir + "xs_" + r.tag + ".root").c_str(), "recreate")};
    bool newCsv {gSystem->AccessPathName((kOutDir + "xs_theory.csv").c_str())};
    std::ofstream csv {kOutDir + "xs_theory.csv", std::ios::app};
    if(newCsv)
        csv << "sig,tag,peak,model,sf,usf,chi2,ndf\n";
    for(const auto& p : c)
    {
        if(!gTheo.count(p.name))
            continue;
        auto* g {xs.Get(keys[p.name])};
        fout->cd();
        g->Write(p.name.c_str());
        Angular::Comparator comp {p.name, g};
        for(const auto& [model, file] : gTheo[p.name])
            comp.Add(model, file);
        comp.Fit();
        for(const auto& [model, file] : gTheo[p.name])
        {
            auto& res {comp.GetTFitRes(model)};
            XSRow row {r.sig,
                       r.tag,
                       p.name,
                       model,
                       res.Parameter(0),
                       res.ParError(0),
                       res.Chi2(),
                       static_cast<int>(res.Ndf())};
            gXSRows.push_back(row);
            csv << row.sig << ',' << row.tag << ',' << row.peak << ',' << row.model << ',' << row.sf << ',' << row.usf
                << ',' << row.chi2 << ',' << row.ndf << '\n';
        }
    }
    gXSDone.insert(r.sig);
}

// Ajusta una configuración. 'init' (opcional): parte de los parámetros del modelo padre,
// lo que evita caer en otro mínimo local y hace el Delta chi2 más fiable.
const Result& Fit(const Config& c, const std::string& tag, const Result* init)
{
    auto sig {Signature(c)};
    if(auto it {gCache.find(sig)}; it != gCache.end())
    {
        if(!gDoAng || it->second.angNdf > 0)
            return it->second;
        std::cout << "[caché] " << tag << ": falta el chi2 angular, lo calculo\n";
        AngStep(it->second, c, false);
        AppendCache(it->second);
        return it->second;
    }
    std::cout << "\n================ Ajuste " << tag << " ================\n";
    auto keys {MakeKeys(c)};
    std::string renamed;
    for(const auto& p : c)
        if(keys[p.name] != p.name)
            renamed += " " + p.name + "->" + keys[p.name];
    if(!renamed.empty())
        std::cout << "  claves internas:" << renamed << '\n';

    Fitters::Interface inter;
    for(const auto& p : c)
    {
        double amp {p.amp};
        double mean {p.mean};
        double gamma {p.gamma};
        if(init)
        {
            if(auto it {init->par.find(p.name)}; it != init->par.end() && !it->second.empty())
            {
                amp = it->second[0];
                if(p.GetKind() != Kind::PS)
                    mean = it->second[1];
                if(p.GetKind() == Kind::Voigt)
                    gamma = it->second[3];
            }
        }
        const auto& key {keys[p.name]};
        // Separar del borde: Minuit se atasca si un parámetro empieza en su límite
        if(p.GetKind() == Kind::PS)
        {
            if(amp <= 0)
                amp = p.amp;
            inter.AddState(key, {amp}, p.name);
            continue;
        }
        amp = std::max(amp, 0.5);
        if(p.ampMin >= 0 && p.ampMax > p.ampMin)
            amp = Clamp(amp, p.ampMin + 0.01 * (p.ampMax - p.ampMin), p.ampMax);
        mean = Clamp(mean, p.mean - 0.9 * kMeanWindow, p.mean + 0.9 * kMeanWindow);
        if(p.GetKind() == Kind::Gauss)
            inter.AddState(key, {amp, mean, kSigmaInit}, p.name);
        else
        {
            if(p.gmax > p.gmin && p.gmin >= 0)
            {
                double eps {0.02 * (p.gmax - p.gmin)};
                gamma = Clamp(gamma, p.gmin + eps, p.gmax - eps);
            }
            inter.AddState(key, {amp, mean, kSigmaInit, gamma}, p.name);
        }
    }
    inter.EndAddingStates();
    if(inter.GetKeys() != ExpectedKeys(c))
        throw std::runtime_error("Scan_lDependent: orden de claves del Interface inesperado");
    inter.EvalSigma(gSigmas->GetGraph());
    inter.SetFixAll(2, true); // sigmas fijas a la resolución
    for(const auto& p : c)
    {
        if(p.GetKind() == Kind::PS)
            continue;
        const auto& key {keys[p.name]};
        // media: ventana respecto al valor de la TABLA, igual en todos los ajustes
        inter.SetBounds(key, 1, {p.mean - kMeanWindow, p.mean + kMeanWindow});
        if(p.GetKind() == Kind::Voigt && p.gmax > p.gmin && p.gmin >= 0)
            inter.SetBounds(key, 3, {p.gmin, p.gmax});
        if(p.ampMin >= 0 && p.ampMax > p.ampMin)
            inter.SetBounds(key, 0, {p.ampMin, p.ampMax});
    }
    inter.Write(kOutDir + "interface_" + tag + ".root");

    std::vector<TH1D> ps;
    for(const auto& p : c)
        if(p.GetKind() == Kind::PS)
            ps.push_back(*gHPS);
    Fitters::Model model {inter.GetNGauss(), inter.GetNVoigt(), ps};
    AddBWLs(model, c);
    model.SetNConvolutionPoints(kNConv);

    Result r;
    r.sig = sig;
    r.tag = tag;
    r.fitFile = kOutDir + "fit_" + tag + ".root";
    Fitters::RunFit(gHEx, kExMin, kExMax, model, inter.GetInitial(), inter.GetBounds(), inter.GetFixed(),
                    r.fitFile.c_str(), tag.c_str(), {}, false);

    auto fres {std::make_unique<TFile>(r.fitFile.c_str())};
    auto* res {fres->Get<TFitResult>("FitResult")};
    if(!res)
        throw std::runtime_error("Scan_lDependent: no hay FitResult en " + r.fitFile);
    // Runner::SetFCN declara ajuste chi2 con el nº de puntos: Chi2() = FCN mínimo, Ndf = n - k
    r.minfcn = res->MinFcnValue();
    r.chi2 = res->Chi2() >= 0 ? res->Chi2() : r.minfcn;
    r.nfree = res->NFreeParameters();
    r.ndf = res->Ndf();
    r.status = res->Status();
    r.cov = res->CovMatrixStatus();
    for(const auto& p : c)
    {
        for(int i = 0; i < NPar(p.GetKind()); i++)
        {
            unsigned int idx {model.GetIdxFromLabel(keys[p.name], i)};
            r.par[p.name].push_back(res->Parameter(idx));
            r.err[p.name].push_back(res->ParError(idx));
            double lo {}, hi {};
            if(!res->IsParameterFixed(idx) && res->IsParameterBound(idx) && res->ParameterBounds(idx, lo, hi))
            {
                double v {res->Parameter(idx)};
                double tol {1.e-3 * std::abs(hi - lo)};
                if(std::abs(v - lo) < tol || std::abs(v - hi) < tol)
                    r.nAtBound++;
            }
        }
    }
    fres.reset();
    if(gDoAng)
        AngStep(r, c, false);
    AppendCache(r);
    gCache[sig] = r;
    std::printf("  -> %s: chi2 = %.2f  ndf = %d  k = %d  status = %d  params en límite = %d\n", tag.c_str(), r.chi2,
                r.ndf, r.nfree, r.status, r.nAtBound);
    return gCache[sig];
}

// ============================== Informes ==============================
std::string Verdict(double dCrit)
{
    // Escala de Kass & Raftery para Delta BIC (orientativa también para AIC)
    if(dCrit < 0)
        return "SOBRA (mejor sin él)";
    if(dCrit < 2)
        return "no distinguible";
    if(dCrit < 6)
        return "evidencia positiva";
    if(dCrit < 10)
        return "evidencia fuerte";
    return "evidencia muy fuerte";
}

std::string Flags(const Result& r)
{
    std::string f;
    if(r.status != 0)
        f += " NO-CONV";
    if(r.cov != 3)
        f += " COV" + std::to_string(r.cov);
    if(r.nAtBound > 0)
        f += " LIM" + std::to_string(r.nAtBound);
    return f;
}

// Qué picos "absorben" la intensidad al quitar uno: cambios > 2 sigma respecto a la referencia
void ReportShifts(const Result& ref, const Result& r)
{
    const char* names[] {"amp", "mean", "sigma", "gamma"};
    for(const auto& [peak, v] : r.par)
    {
        auto it {ref.par.find(peak)};
        if(it == ref.par.end())
            continue;
        for(size_t i = 0; i < v.size() && i < it->second.size(); i++)
        {
            if(i == 2)
                continue;
            double e {ref.err.at(peak)[i]};
            if(!(e > 0))
                continue;
            double ns {(v[i] - it->second[i]) / e};
            if(std::abs(ns) > 2)
                std::printf("        %-4s %-5s %10.4g -> %10.4g  (%+.1f sigma)\n", peak.c_str(), names[i],
                            it->second[i], v[i], ns);
        }
    }
}

void PrintRow(const std::string& label, const Result& ref, const Result& r)
{
    std::printf("  %-22s chi2=%8.2f  dChi2=%+8.2f  dAIC=%+7.2f  dBIC=%+7.2f", label.c_str(), r.chi2, r.chi2 - ref.chi2,
                r.AIC() - ref.AIC(), r.BIC() - ref.BIC());
    if(gDoAng && r.angNdf > 0)
        std::printf("  dChi2ang=%+8.2f", r.angChi2 - ref.angChi2);
    std::printf(" %s\n", Flags(r).c_str());
}

Config Without(const Config& c, const std::string& name)
{
    Config out;
    for(const auto& p : c)
        if(p.name != name)
            out.push_back(p);
    return out;
}

TH1D* gHRemove {};
TH2D* gHL {};
TH2D* gHLang {};
Config gReduced;
const Result* gReducedRes {};

// ============================== 1+2) Eliminación de picos ==============================
void RemovalScan(const Config& full)
{
    const auto& ref {Fit(full, "full", nullptr)};

    // a) quitar cada pico de uno en uno
    std::vector<std::pair<std::string, const Result*>> single;
    for(const auto& p : full)
        if(p.removable)
            single.push_back({p.name, &Fit(Without(full, p.name), "rm_" + p.name, &ref)});

    std::cout << "\n######## Quitar UN pico respecto al modelo completo ########\n";
    std::cout << "  (dX = X(sin el pico) - X(completo); dBIC > 0 => el pico hace falta)\n";
    std::printf("  %-22s chi2=%8.2f  k=%d  n=%d %s\n", "completo", ref.chi2, ref.nfree, ref.NBins(),
                Flags(ref).c_str());
    gHRemove = new TH1D {"hRemove", "Quitar un pico;pico quitado;#DeltaBIC (sin - con)",
                         static_cast<int>(single.size()), 0, static_cast<double>(single.size())};
    int bin {1};
    for(const auto& [name, r] : single)
    {
        PrintRow("sin " + name, ref, *r);
        std::printf("        => %s\n", Verdict(r->BIC() - ref.BIC()).c_str());
        ReportShifts(ref, *r);
        gHRemove->GetXaxis()->SetBinLabel(bin, name.c_str());
        gHRemove->SetBinContent(bin++, r->BIC() - ref.BIC());
    }

    // b) eliminación paso a paso
    std::cout << "\n######## Eliminación paso a paso (criterio " << (kUseBIC ? "BIC" : "AIC") << ") ########\n";
    Config cur {full};
    const Result* curRes {&ref};
    std::vector<std::string> removed;
    while(true)
    {
        const Result* best {};
        std::string bestName;
        for(const auto& p : cur)
        {
            if(!p.removable)
                continue;
            auto rem {removed};
            rem.push_back(p.name);
            std::sort(rem.begin(), rem.end());
            std::string tag {"rm"};
            for(const auto& n : rem)
                tag += "_" + n;
            const Result* r {&Fit(Without(cur, p.name), tag, curRes)};
            if(!r->Ok())
                continue;
            if(!best || r->Crit() < best->Crit())
            {
                best = r;
                bestName = p.name;
            }
        }
        if(!best || best->Crit() >= curRes->Crit())
        {
            if(best)
                std::printf("  Fin: quitar %s empeoraría el criterio en %+.2f\n", bestName.c_str(),
                            best->Crit() - curRes->Crit());
            break;
        }
        std::printf("  Paso %zu: se quita %-4s  dCrit=%+7.2f  dChi2=%+7.2f %s\n", removed.size() + 1, bestName.c_str(),
                    best->Crit() - curRes->Crit(), best->chi2 - curRes->chi2, Flags(*best).c_str());
        cur = Without(cur, bestName);
        curRes = best;
        removed.push_back(bestName);
    }
    gReduced = cur;
    gReducedRes = curRes;
    std::cout << "  Modelo reducido: ";
    for(const auto& p : cur)
        std::cout << p.name << ' ';
    std::printf("\n  chi2 = %.2f (completo %.2f), dBIC = %+.2f, dAIC = %+.2f\n", curRes->chi2, ref.chi2,
                curRes->BIC() - ref.BIC(), curRes->AIC() - ref.AIC());
    std::cout << "  OJO: un Delta chi2 al quitar un pico NO sigue una chi2 con ndf = parámetros quitados\n"
                 "  (amplitud en el borde, media indefinida). Para los casos límite, calibra con toys.\n";
}

// ============================== 3) Cambio de L ==============================
void LScan(const Config& base, const std::string& baseTag)
{
    const auto& ref {Fit(base, baseTag, nullptr)};
    std::vector<std::string> voigts;
    for(const auto& p : base)
        if(p.GetKind() == Kind::Voigt)
            voigts.push_back(p.name);

    std::string hname {"hL_" + baseTag};
    auto nx {static_cast<int>(voigts.size())};
    auto ny {static_cast<int>(kLs.size())};
    gHL = new TH2D {hname.c_str(),
                    ("Cambio de L (" + baseTag + "): #Delta#chi^{2} respecto al mejor L de cada pico;pico;L").c_str(),
                    nx,
                    0,
                    static_cast<double>(nx),
                    ny,
                    0,
                    static_cast<double>(ny)};
    if(gDoAng)
        gHLang = new TH2D {(hname + "_ang").c_str(),
                           ("Cambio de L (" + baseTag + "): #Delta#chi^{2} por intervalos;pico;L").c_str(),
                           nx,
                           0,
                           static_cast<double>(nx),
                           ny,
                           0,
                           static_cast<double>(ny)};
    for(int j = 0; j < ny; j++)
    {
        std::string lab {kLs[j] < 0 ? "Voigt" : "L=" + std::to_string(kLs[j])};
        gHL->GetYaxis()->SetBinLabel(j + 1, lab.c_str());
        if(gHLang)
            gHLang->GetYaxis()->SetBinLabel(j + 1, lab.c_str());
    }

    std::cout << "\n######## Cambio de L de un pico cada vez (referencia: " << baseTag << ") ########\n";
    std::cout << "  (mismo número de parámetros: Delta chi2 directamente comparable;\n"
                 "   |Delta chi2| < ~2 => el espectro de Ex no distingue L para ese pico)\n";
    for(int i = 0; i < nx; i++)
    {
        const auto& name {voigts[i]};
        size_t ip {};
        for(; ip < base.size(); ip++)
            if(base[ip].name == name)
                break;
        std::vector<const Result*> rs;
        for(int L : kLs)
        {
            if(L == base[ip].L)
            {
                rs.push_back(&ref);
                continue;
            }
            Config c {base};
            c[ip].L = L;
            rs.push_back(&Fit(c, baseTag + "_" + name + "_" + LTag(L), &ref));
        }
        double minChi2 {1e30}, minAng {1e30};
        for(const auto* r : rs)
        {
            minChi2 = std::min(minChi2, r->chi2);
            if(r->angNdf > 0)
                minAng = std::min(minAng, r->angChi2);
        }
        auto it {ref.par.find(name)};
        if(it != ref.par.end() && it->second.size() == 4)
            std::printf("  %-4s (E=%.2f, Gamma=%.3f MeV, L actual %s)\n", name.c_str(), it->second[1], it->second[3],
                        LTag(base[ip].L).c_str());
        gHL->GetXaxis()->SetBinLabel(i + 1, name.c_str());
        if(gHLang)
            gHLang->GetXaxis()->SetBinLabel(i + 1, name.c_str());
        for(int j = 0; j < ny; j++)
        {
            const auto* r {rs[j]};
            std::printf("      %-6s dChi2 = %7.2f", LTag(kLs[j]).c_str(), r->chi2 - minChi2);
            if(r->angNdf > 0)
                std::printf("   dChi2ang = %7.2f", r->angChi2 - minAng);
            auto pit {r->par.find(name)};
            std::printf("   Gamma = %.4f%s\n", pit != r->par.end() && pit->second.size() == 4 ? pit->second[3] : -1.,
                        Flags(*r).c_str());
            gHL->SetBinContent(i + 1, j + 1, r->chi2 - minChi2);
            if(gHLang && r->angNdf > 0)
                gHLang->SetBinContent(i + 1, j + 1, r->angChi2 - minAng);
        }
    }
}

// ============================== 4) Sección eficaz vs teoría ==============================
void XSStep(const Config& c, const std::string& tag)
{
    auto& r {gCache.at(Signature(c))};
    if(!gXSDone.count(r.sig))
    {
        std::cout << "\n================ Secciones eficaces " << tag << " ================\n";
        AngStep(r, c, true);
    }
    std::cout << "\n######## Distribuciones angulares vs teoría (" << tag << ") ########\n";
    std::cout << "  (1 parámetro por modelo, el SF: Delta chi2 directamente comparable entre modelos)\n";
    std::map<std::string, std::vector<const XSRow*>> byPeak;
    for(const auto& row : gXSRows)
        if(row.sig == r.sig)
            byPeak[row.peak].push_back(&row);
    for(const auto& [peak, rows] : byPeak)
    {
        double minChi2 {1e30};
        for(const auto* row : rows)
            minChi2 = std::min(minChi2, row->chi2);
        double wsum {};
        for(const auto* row : rows)
            wsum += std::exp(-0.5 * (row->chi2 - minChi2));
        std::printf("  %s\n", peak.c_str());
        for(const auto* row : rows)
            std::printf("      %-28s SF = %7.3f +- %6.3f   chi2/ndf = %7.2f/%-2d   dChi2 = %6.2f   peso = %.2f\n",
                        row->model.c_str(), row->sf, row->usf, row->chi2, row->ndf, row->chi2 - minChi2,
                        std::exp(-0.5 * (row->chi2 - minChi2)) / wsum);
    }
    std::cout << "  Gráficos de xs en " << kOutDir << "xs_" << r.tag << ".root\n";
}

void DrawSummary()
{
    gStyle->SetPaintTextFormat(".1f");
    gStyle->SetOptStat(0);
    auto fout {std::make_unique<TFile>((kOutDir + "scan_summary.root").c_str(), "recreate")};
    if(gHRemove)
    {
        auto* c1 {new TCanvas {"cRemove", "Quitar picos"}};
        gHRemove->SetFillColor(kAzure - 9);
        gHRemove->SetMarkerSize(1.4);
        gHRemove->Draw("hist text0");
        c1->SaveAs((kOutDir + "remove_dBIC.png").c_str());
        fout->cd();
        gHRemove->Write();
    }
    if(gHL)
    {
        auto* c2 {new TCanvas {"cL", "Cambio de L"}};
        gHL->SetMarkerSize(1.6);
        gHL->Draw("colz text");
        c2->SaveAs((kOutDir + "lscan_dchi2.png").c_str());
        fout->cd();
        gHL->Write();
    }
    if(gHLang)
    {
        auto* c3 {new TCanvas {"cLang", "Cambio de L, intervalos angulares"}};
        gHLang->SetMarkerSize(1.6);
        gHLang->Draw("colz text");
        c3->SaveAs((kOutDir + "lscan_dchi2_ang.png").c_str());
        fout->cd();
        gHLang->Write();
    }
}
} // namespace ScanLD

void Scan_lDependent(TString what = "remove,lscan", bool doAng = false, bool lOnReduced = false,
                     std::string theoConf = "")
{
    using namespace ScanLD;
    gDoAng = doAng;
    gTheoConf = theoConf;
    gSystem->mkdir(kOutDir.c_str(), true);
    ReadCache();
    ReadXSCache();
    if(!theoConf.empty())
        ReadTheoConf(theoConf);
    LoadData(doAng || !theoConf.empty());

    bool wasBatch {gROOT->IsBatch()};
    gROOT->SetBatch(true); // que no se abran cientos de canvas
    auto full {FullModel()};
    bool doRemove {what.Contains("remove") || (what.Contains("lscan") && lOnReduced)};
    if(doRemove)
        RemovalScan(full);
    if(what.Contains("lscan"))
    {
        if(lOnReduced)
            LScan(gReduced, "red");
        else
            LScan(full, "full");
    }
    if(!theoConf.empty())
    {
        Fit(full, "full", nullptr);
        XSStep(full, "full");
        if(doRemove && Signature(gReduced) != Signature(full))
            XSStep(gReduced, gReducedRes->tag);
    }
    gROOT->SetBatch(wasBatch);
    DrawSummary();
    std::cout << "\nTablas: " << kOutDir << "results.csv, params.csv, xs_theory.csv;  gráficos: " << kOutDir
              << "*.png\n";
}