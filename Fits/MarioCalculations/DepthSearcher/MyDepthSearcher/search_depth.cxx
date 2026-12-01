// buscar_profundidad.cpp
// Busca la profundidad p1 (kp=3, n+7Li) para que haya una resonancia en
// E_res = Ex - Sn, usando desfases de FRESCO (fres32) para cada (L, j, Ex).
//
// Estrategia (sin suponer donde esta p1):
//   1) Barrido GRUESO de p1 en un rango muy amplio. En cada p1 se obtienen TODAS
//      las resonancias de la ventana de energia (cruces de delta por 90 grados).
//   2) Se marcan los intervalos de p1 donde alguna resonancia cruza (o se acerca a)
//      la energia objetivo.
//   3) Barrido FINO en esos intervalos + biseccion hasta que E_res = objetivo.
//   Cada rama encontrada (0, 1, 2... nodos) es una profundidad candidata.
//
// Compilar:  g++ -O2 -std=c++17 buscar_profundidad.cpp -o buscar_profundidad
// Ejecutar:  ./buscar_profundidad        (fres32 debe estar en el PATH)

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

// ============================ CONFIGURACION ================================
struct Config
{
    // --- FRESCO ---
    std::string ejecutable = "fresco";
    std::string dirTrabajo = "scan_tmp"; // se ejecuta aqui para no pisar tus ficheros
    int nlab = 1000;                     // puntos de energia por ejecucion

    // --- Sistema n + 7Li (igual que la macro original) ---
    std::string namep = "n";
    double massp = 1.0087;
    int zp = 0;
    std::string namet = "7Li";
    double masst = 7.0144;
    int zt = 3;
    double jp = 0.5, jt = 0.0;
    double ap = 7, at = 0, rc = 1.250;
    double shape = 0, p2 = 1.25, p3 = 0.65;
    double p1_so = 6.0;
    double Sn = 2.032; // MeV, E_res = Ex - Sn

    // --- Ventana de energia CM ---
    double Einf = 0.02; // MeV
    // Esup = max(2*objetivo, objetivo + 0.5)

    // --- Busqueda en p1 ---
    double p1min = 15.0, p1max = 170.0; // rango amplio: no se presupone nada
    double pasoGrueso = 0.5;           // MeV
    double pasoFino = 0.05;            // MeV
    double tolCercania = 0.30;         // MeV: "cerca" del objetivo en el barrido grueso
    double saltoMaxGrueso = 1.0;       // MeV: max desplazamiento de E_res entre pasos
    double saltoMaxFino = 0.25;        // MeV
    double gammaMax = 5.0;             // MeV: por encima no se considera resonancia
    double tolE = 1e-4;                // MeV: convergencia en energia (biseccion)
    double tolP1 = 1e-4;               // MeV: convergencia en profundidad
    int nMostrar = 3;                  // candidatos a mostrar (menor profundidad primero)
    // Definicion de E_res: 0 = delta cruza 90 grados (criterio de DWUCK)
    //                      1 = maximo de d(delta)/dE, punto de inflexion (macro original, Mario)
    int criterio = 1; // por defecto como la macro original
                      // ./buscar_profundidad 90   -> criterio 0
};

struct Caso
{
    int L;
    double j;
};

// ============================ ESTRUCTURAS ==================================
struct Res
{
    double E;
    double Gamma;
}; // E y Gamma en MeV (CM)

struct Candidato
{
    double p1;
    double E;
    double Gamma;
    double Ealt;
};

// ============================ FRESCO =======================================
static double g_factorCM = -1.0; // E_fort45 / E_lab, autodetectado

static void escribirInput(const Config& c, const Caso& cs, double p1, double elab1, double elab2)
{
    int pset = (cs.L % 2 == 0) ? +1 : -1; // paridad (-1)^L, como en tu macro
    std::ofstream f(c.dirTrabajo + "/pshifts.in");
    f << std::setprecision(10);
    f << "Resonance finder\n"
      << "NAMELIST\n"
      << " &FRESCO hcm=0.05 rmatch=100.000 jtmin=" << cs.j << " jtmax=" << cs.j << " pset=" << pset << " cutl=0.00\n"
      << "     cutr=-10.00 cutc=0.00 ips=0.0000 it0=1 iter=1\n"
      << "     nnu=24 chans=1 listcc=1 treneg=1\n"
      << "     smats=4  xstabl=2\n"
      << "     elab(1:4)= " << elab1 << " " << elab2 << " 0 0 nlab(1:3)= " << c.nlab << " 0 0\n"
      << "      /\n"
      << " &PARTITION namep='" << c.namep << "' massp=" << c.massp << " zp=" << c.zp << " namet='" << c.namet << "'\n"
      << "     masst=" << c.masst << " zt=" << c.zt << "  nex=1  /\n"
      << " &STATES jp=" << c.jp << " bandp=1 cpot=3 jt=" << c.jt << " bandt=1  /\n"
      << " &partition /\n"
      << " &POT Kp=3 type=0 ap=" << c.ap << " at=" << c.at << " rc=" << c.rc << " /\n"
      << " &POT kp=3 type=1 shape=" << c.shape << " p1=" << p1 << " p2=" << c.p2 << " p3=" << c.p3 << "  /\n"
      << " &POT kp=3 type=3 shape=" << c.shape << " p1=" << c.p1_so << " p2=" << c.p2 << " p3=" << c.p3 << "  /\n"
      << " &pot / \n &overlap / \n &coupling / \n";
}

// Devuelve false si FRESCO falla o no produce fort.45. E en MeV CM, delta en grados.
static bool ejecutarFresco(const Config& c, const Caso& cs, double p1, double Einf, double Esup, std::vector<double>& E,
                           std::vector<double>& d)
{
    double mu_f = c.masst / (c.massp + c.masst); // Ecm = Elab * mu_f
    double elab1 = Einf / mu_f, elab2 = Esup / mu_f;
    escribirInput(c, cs, p1, elab1, elab2);

    // Borrar fort.45 ANTES de ejecutar: si fres32 falla no se reutilizan datos viejos
    std::error_code ec;
    fs::remove(c.dirTrabajo + "/fort.45", ec);

    std::string cmd = "cd " + c.dirTrabajo + " && " + c.ejecutable + " < pshifts.in > pshifts.out 2>&1";
    if(std::system(cmd.c_str()) != 0)
        return false; // fres32 fallo

    std::ifstream f(c.dirTrabajo + "/fort.45");
    if(!f)
        return false;
    E.clear();
    d.clear();
    std::string linea;
    while(std::getline(f, linea))
    {
        std::istringstream ss(linea);
        double a, b;
        if(ss >> a >> b)
        {
            E.push_back(a);
            d.push_back(b);
        }
    }
    if(E.size() < 25)
        return false;
    for(size_t i = 0; i + 1 < E.size(); ++i)
        if(E[i + 1] <= E[i])
        {
            static bool avisado = false;
            if(!avisado)
            {
                std::cerr << "AVISO: energias repetidas en fort.45 (poca precision en el "
                             "formato de salida); la ventana de energia es demasiado fina.\n";
                avisado = true;
            }
            return false;
        }

    // Autodeteccion: la primera energia del fichero es elab1 (lab) o elab1*mu_f (CM)
    if(g_factorCM < 0)
    {
        double r = E[0] / elab1;
        if(std::fabs(r - 1.0) < 5e-3)
            g_factorCM = 1.0; // fort.45 en lab
        else if(std::fabs(r - mu_f) < 5e-3)
            g_factorCM = mu_f; // fort.45 en CM
        else
        {
            std::cerr << "ERROR: no puedo decidir si fort.45 esta en lab o CM (E[0]/elab1=" << r
                      << "). Revisa fort.45.\n";
            std::exit(1);
        }
        std::cout << "[info] fort.45 en " << (g_factorCM == 1.0 ? "LAB" : "CM") << " (E[0]/elab1 = " << r << ")\n";
    }
    // Pasar a CM
    double conv = (g_factorCM == 1.0) ? mu_f : 1.0;
    for(double& e : E)
        e *= conv;
    return true;
}

// ============================ ANALISIS DE DESFASES =========================
// Resonancias = cruces ascendentes de delta por 90 grados (mod 180).
// Gamma = 2 / (d delta/dE) en el cruce (pendiente maxima de los pasos vecinos).
static std::vector<Res>
buscarResonancias(const Config& c, const std::vector<double>& E, const std::vector<double>& dDeg)
{
    std::vector<Res> out;
    size_t n = E.size();
    std::vector<double> u(n);
    u[0] = dDeg[0];
    for(size_t i = 1; i < n; ++i)
    { // unwrap con periodo 180 grados
        double dif = dDeg[i] - dDeg[i - 1];
        dif -= 180.0 * std::round(dif / 180.0);
        u[i] = u[i - 1] + dif;
    }
    auto pend = [&](size_t i) {                 // grados/MeV entre i e i+1
        return (u[i + 1] - u[i]) / (E[i + 1] - E[i]);
    };
    if(c.criterio == 1)
    {
        // E_res = maximo local de d(delta)/dE (punto de inflexion / "saddle point"),
        // sin exigir que delta llegue a 90 grados. Suavizado de 5 puntos, maximo en +-10.
        size_t m = n - 1;
        if(m < 25)
            return out;
        std::vector<double> g(m), gs(m);
        for(size_t j = 0; j < m; ++j)
            g[j] = pend(j);
        for(size_t j = 0; j < m; ++j)
        {
            double sum = 0;
            int cnt = 0;
            for(long k = (long)j - 2; k <= (long)j + 2; ++k)
                if(k >= 0 && k < (long)m)
                {
                    sum += g[k];
                    ++cnt;
                }
            gs[j] = sum / cnt;
        }
        for(size_t j = 10; j + 10 < m; ++j)
        {
            if(gs[j] <= 0)
                continue;
            bool maxLocal = true;
            for(size_t k = j - 10; k <= j + 10; ++k)
                if(gs[k] > gs[j])
                {
                    maxLocal = false;
                    break;
                }
            if(!maxLocal)
                continue;
            if(gs[j] == gs[j - 1] && j > 10)
                continue; // meseta: evita duplicados
            double Gamma = 2.0 / (gs[j] * M_PI / 180.0);
            if(Gamma > c.gammaMax)
                continue;
            out.push_back({0.5 * (E[j] + E[j + 1]), Gamma});
        }
        return out;
    }
    for(size_t i = 0; i + 1 < n; ++i)
    {
        double a = u[i], b = u[i + 1];
        if(b <= a)
            continue;
        double m = std::floor((a - 90.0) / 180.0) + 1.0;
        double nivel = 90.0 + 180.0 * m;
        if(nivel > b)
            continue;
        double t = (nivel - a) / (b - a);
        double Ecr = E[i] + t * (E[i + 1] - E[i]);
        double s = pend(i);
        if(i > 0)
            s = std::max(s, pend(i - 1));
        if(i + 2 < n)
            s = std::max(s, pend(i + 1));
        double Gamma = 2.0 / (s * M_PI / 180.0);
        if(Gamma > c.gammaMax)
            continue;
        out.push_back({Ecr, Gamma});
    }
    return out;
}

// Escanea una ventana [lo,hi]. Si detecta zonas donde delta cambia muy rapido entre puntos
// vecinos (resonancia estrecha, posiblemente submuestreada), hace zoom recursivo en ellas.
static std::vector<Res> escanear(const Config& c, const Caso& cs, double p1, double lo, double hi, int prof, bool& ok)
{
    std::vector<double> E, d;
    ok = ejecutarFresco(c, cs, p1, lo, hi, E, d);
    if(!ok)
        return {};
    auto base = buscarResonancias(c, E, d);
    if(prof >= 3)
        return base;
    std::vector<std::pair<double, double>> zonas;
    size_t n = E.size();
    for(size_t i = 0; i + 1 < n; ++i)
    {
        double dif = d[i + 1] - d[i];
        dif -= 180.0 * std::round(dif / 180.0);
        if(std::fabs(dif) < 10.0)
            continue; // paso con cambio de fase apreciable
        double a = E[i >= 2 ? i - 2 : 0], b = E[std::min(i + 3, n - 1)];
        if(!zonas.empty() && a <= zonas.back().second)
            zonas.back().second = b;
        else
            zonas.push_back({a, b});
    }
    for(auto& z : zonas)
    {
        bool okz = false;
        auto zr = escanear(c, cs, p1, z.first, z.second, prof + 1, okz);
        if(!okz)
            continue; // si el zoom falla, se conserva lo anterior
        base.erase(
            std::remove_if(base.begin(), base.end(), [&](const Res& r) { return r.E >= z.first && r.E <= z.second; }),
            base.end());
        base.insert(base.end(), zr.begin(), zr.end());
    }
    std::sort(base.begin(), base.end(), [](const Res& x, const Res& y) { return x.E < y.E; });
    ok = true;
    return base;
}

static std::vector<Res> evaluar(const Config& c, const Caso& cs, double p1, double Einf, double Esup)
{
    bool ok;
    return escanear(c, cs, p1, Einf, Esup, 0, ok);
}

// Gamma fiable: re-ejecuta en una ventana estrecha alrededor de E_res, hasta que el
// paso de energia sea << Gamma (si no, Gamma de resonancias estrechas sale sobrestimada).
static void refinarGamma(const Config& c, const Caso& cs, double p1, Res& r)
{
    double w = 0.03;
    for(int it = 0; it < 5; ++it)
    {
        double lo = std::max(1e-4, r.E - w), hi = r.E + w;
        std::vector<double> E, d;
        if(!ejecutarFresco(c, cs, p1, lo, hi, E, d))
            return;
        auto rs = buscarResonancias(c, E, d);
        const Res* best = nullptr;
        for(auto& x : rs)
            if(!best || std::fabs(x.E - r.E) < std::fabs(best->E - r.E))
                best = &x;
        if(!best || std::fabs(best->E - r.E) > w)
            return;
        r = *best;
        double paso = (hi - lo) / c.nlab;
        if(r.Gamma > 20.0 * paso)
            return; // ya esta bien resuelta
        w = std::max(10.0 * r.Gamma, 1e-5);
    }
}

// ============================ BUSQUEDA =====================================
static const Res* sobre(const std::vector<Res>& v, double obj)
{ // menor E >= obj
    const Res* r = nullptr;
    for(auto& x : v)
        if(x.E >= obj && (!r || x.E < r->E))
            r = &x;
    return r;
}
static const Res* bajo(const std::vector<Res>& v, double obj)
{ // mayor E <= obj
    const Res* r = nullptr;
    for(auto& x : v)
        if(x.E <= obj && (!r || x.E > r->E))
            r = &x;
    return r;
}
static bool cerca(const std::vector<Res>& v, double obj, double tol)
{
    for(auto& x : v)
        if(std::fabs(x.E - obj) < tol)
            return true;
    return false;
}

static bool hayCruce(const std::vector<Res>& A, const std::vector<Res>& B, double obj, double saltoMax)
{
    const Res* a = sobre(A, obj);
    const Res* b = bajo(B, obj);
    return a && b && (a->E - b->E) < saltoMax;
}

static std::vector<Candidato> buscar(const Config& c, const Caso& cs, double Ex)
{
    const double obj = Ex - c.Sn;
    const double Einf = c.Einf;
    const double Esup = std::max(2.0 * obj, obj + 0.5);
    std::cout << "\n=== L=" << cs.L << " j=" << cs.j << "  Ex=" << Ex << " MeV  ->  E_res objetivo = " << obj
              << " MeV (CM) ===\n";

    // ---------- 1) barrido grueso ----------
    std::vector<double> pg;
    std::vector<std::vector<Res>> rg;
    for(double p = c.p1min; p <= c.p1max + 1e-9; p += c.pasoGrueso)
    {
        pg.push_back(p);
        rg.push_back(evaluar(c, cs, p, Einf, Esup));
    }
    { // volcado para inspeccion
        std::ostringstream nom;
        nom << "grueso_" << (c.criterio ? "inflex" : "90deg") << "_L" << cs.L << "_j" << cs.j << "_Ex" << Ex << ".dat";
        std::ofstream f(nom.str());
        f << "# p1  nRes  E1 Gamma1  E2 Gamma2 ...\n";
        for(size_t i = 0; i < pg.size(); ++i)
        {
            f << pg[i] << " " << rg[i].size();
            for(auto& r : rg[i])
                f << " " << r.E << " " << r.Gamma;
            f << "\n";
        }
        std::cout << "[info] barrido grueso guardado en " << nom.str() << "\n";
    }

    // ---------- 2) intervalos candidatos ----------
    std::vector<std::pair<double, double>> iv;
    for(size_t i = 0; i + 1 < pg.size(); ++i)
    {
        bool cand = hayCruce(rg[i], rg[i + 1], obj, c.saltoMaxGrueso) || cerca(rg[i], obj, c.tolCercania) ||
                    cerca(rg[i + 1], obj, c.tolCercania);
        if(!cand)
            continue;
        if(!iv.empty() && iv.back().second >= pg[i] - 1e-9)
            iv.back().second = pg[i + 1];
        else
            iv.push_back({pg[i], pg[i + 1]});
    }
    std::cout << "[info] intervalos candidatos en el barrido grueso: " << iv.size() << "\n";

    // ---------- 3) barrido fino + biseccion ----------
    std::vector<Candidato> out;
    for(auto& [lo, hi] : iv)
    {
        std::vector<double> pf;
        std::vector<std::vector<Res>> rf;
        for(double p = lo; p <= hi + 1e-9; p += c.pasoFino)
        {
            pf.push_back(p);
            rf.push_back(evaluar(c, cs, p, Einf, Esup));
        }
        for(size_t k = 0; k + 1 < pf.size(); ++k)
        {
            if(!hayCruce(rf[k], rf[k + 1], obj, c.saltoMaxFino))
                continue;
            double a = pf[k], b = pf[k + 1];
            Res ult {0, 0};
            bool ok = false;
            for(int it = 0; it < 40 && (b - a) > c.tolP1; ++it)
            {
                double m = 0.5 * (a + b);
                auto rm = evaluar(c, cs, m, Einf, Esup);
                const Res* s = sobre(rm, obj);
                const Res* z = bajo(rm, obj);
                // la resonancia de esta rama es la mas cercana al objetivo
                const Res* r = nullptr;
                if(s && z)
                    r = (s->E - obj < obj - z->E) ? s : z;
                else
                    r = s ? s : z;
                if(!r || std::fabs(r->E - obj) > c.saltoMaxFino)
                    break;
                ult = *r;
                ok = true;
                if(std::fabs(r->E - obj) < c.tolE)
                {
                    a = b = m;
                    break;
                }
                if(r->E >= obj)
                    a = m;
                else
                    b = m; // E_res baja al aumentar p1
            }
            if(!ok)
                continue;
            double pfin = 0.5 * (a + b);
            auto rv = evaluar(c, cs, pfin, Einf, Esup); // verificacion final
            const Res* s = sobre(rv, obj);
            const Res* z = bajo(rv, obj);
            const Res* r = nullptr;
            if(s && z)
                r = (s->E - obj < obj - z->E) ? s : z;
            else
                r = s ? s : z;
            if(r)
                ult = *r;
            refinarGamma(c, cs, pfin, ult);
            // energia de la misma resonancia segun el OTRO criterio (para ver la diferencia)
            Config c2 = c;
            c2.criterio = 1 - c.criterio;
            double Ealt = std::nan("");
            {
                bool okz;
                auto ra = escanear(c2, cs, pfin, Einf, Esup, 0, okz);
                double mejor = 1e9;
                for(auto& x : ra)
                    if(std::fabs(x.E - ult.E) < mejor && std::fabs(x.E - ult.E) < 1.5)
                    {
                        mejor = std::fabs(x.E - ult.E);
                        Ealt = x.E;
                    }
            }
            out.push_back({pfin, ult.E, ult.Gamma, Ealt});
        }
    }
    // ordenar por profundidad y eliminar duplicados
    std::sort(out.begin(), out.end(), [](const Candidato& x, const Candidato& y) { return x.p1 < y.p1; });
    std::vector<Candidato> uniq;
    for(auto& x : out)
        if(uniq.empty() || x.p1 - uniq.back().p1 > 2.0 * c.pasoFino)
            uniq.push_back(x);
    return uniq;
}

// ============================ MAIN =========================================
void search_depth()
{
    Config c;
    // Uso: ./buscar_profundidad [inflexion | 90 | ambos]     (por defecto: inflexion)
    std::vector<int> criterios = {c.criterio};
    criterios = {1, 0};
    // if(argc > 1)argv
    // {
    //     std::string a = argv[1];
    //     if(a == "90")
    //         criterios = {0};
    //     else if(a == "inflexion")
    //         criterios = {1};
    //     else if(a == "ambos")
    //         criterios = {1, 0};
    //     else
    //     {
    //         std::cerr << "Argumento no valido: " << a << " (usa inflexion | 90 | ambos)\n";
    //         return;
    //     }
    // }
    fs::create_directories(c.dirTrabajo);

    // (L, j): por defecto j = L + 1/2. Anade j = L - 1/2 si lo necesitas.
    std::vector<Caso> casos = {{1, 1.5}, {1, 0.5}, {2, 2.5}, {2, 1.5}, {3, 3.5}};
    std::vector<double> listaEx = {2.255, 2.83, 3.17, 3.91, 4.57, 5.45, 5.94, 6.53, 7.80, 8.63};

    std::ofstream res("resultados_profundidad.txt");
    res << "# criterio L j Ex E_obj rama p1(MeV) E_res(MeV) Gamma(MeV) E_otro_criterio(MeV)\n";

    for(int crit : criterios)
    {
        c.criterio = crit;
        std::cout << std::defaultfloat << std::setprecision(6);
        const char* nombreCrit = crit ? "inflexion" : "90";
        std::cout << "\n################ CRITERIO: "
                  << (crit ? "maximo de d(delta)/dE (inflexion)" : "delta = 90 grados") << " ################\n";
        for(double Ex : listaEx)
        {
            for(auto& cs : casos)
            {
                auto cand = buscar(c, cs, Ex);
                double obj = Ex - c.Sn;
                if(cand.empty())
                {
                    std::cout << "  Sin candidatos en [" << c.p1min << "," << c.p1max
                              << "]. Revisa grueso_*.dat (ventana de energia / pasos).\n";
                    continue;
                }
                std::cout << "  Profundidades candidatas (menor profundidad primero):\n";
                int n = std::min<int>(c.nMostrar, cand.size());
                for(int i = 0; i < n; ++i)
                {
                    std::cout << "   " << i + 1 << ". p1 = " << std::fixed << std::setprecision(4) << cand[i].p1
                              << " MeV   E_res = " << cand[i].E << " MeV   Gamma = " << std::setprecision(6)
                              << cand[i].Gamma << " MeV   [" << (crit ? "E(90 grados)" : "E(inflexion)") << " = "
                              << std::setprecision(4) << cand[i].Ealt << " MeV]\n";
                    res << nombreCrit << " " << cs.L << " " << cs.j << " " << Ex << " " << obj << " " << i + 1 << " "
                        << cand[i].p1 << " " << cand[i].E << " " << cand[i].Gamma << " " << cand[i].Ealt << "\n";
                }
                if((int)cand.size() > n)
                    std::cout << "   (+" << cand.size() - n << " ramas mas profundas no mostradas)\n";
            }
        }
    }
    std::cout << "\nResultados en resultados_profundidad.txt\n";
}