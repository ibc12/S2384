// MakeFrescoInputs_sWave.cxx
//
// Igual que MakeFrescoInputs() (reutiliza todo su codigo), pero para estados de onda s (s1/2) de 8Li:
// 7Li(3/2-) + n(s1/2) -> J^pi = 1-, 2-.
//
// La profundidad p1 del pozo n+7Li (kp=3) sale de la busqueda por LONGITUD DE DISPERSION de search_depth.cxx
// (resultados_profundidad_s.txt, criterio "scatlen"): estado virtual con E_v = hbar^2/(2 mu a^2) = Ex - Sn,
// en la rama con nLigados = ramaS (1 = rama del 1s; el 0s esta ocupado por el core de 7Li).
// Para la onda s no hay Gamma: el ancho del bin (er) se deja como en la plantilla (st.binFromGamma = false)
// salvo que se fije erS != 0.
//
// Salida: fresco_scan_s/<FR|ZR>/Ex_<Ex>/<J><pi>/s12/fresco.in (+ salidas de FRESCO si runFresco)
//
// Uso:  root -l -b -q MakeFrescoInputs_sWave.cxx

#include "MakeFrescoInputs.cxx"

void MakeFrescoInputs_sWave()
{
    using namespace FrescoGen;

    // ---------------- settings ----------------
    std::string templatePath {"7Lidp8Li_prior.in"};
    std::string outDir {"fresco_scan_s"};
    std::vector<double> exList {2.85, 4.3};
    Orbital orb {"s12", 0, 0.5};
    std::vector<double> finalJ {1, 2};
    std::string sTable {"../../MarioCalculations/DepthSearcher/MyDepthSearcher/resultados_profundidad_s.txt"};
    std::string sCriterion {"scatlen"}; // "scatlen" o "picoDelta"
    int ramaS {1};                      // numero de estados s ligados de la rama (1 = 1s)
    double erS {-4.};                   // != 0: fija er del overlap (MeV, negativo = anchura en MeV); 0 = plantilla

    Settings st;
    st.model = TransferModel::FiniteRange;
    st.setDepth = true;
    st.criterion = DepthCriterion::Cross90; // solo etiqueta de la tabla convertida (ver abajo)
    st.branch = 1;
    st.extrap = Extrapolation::Linear;
    st.binFromGamma = false;

    std::string fort4Path {"fort.4"};
    bool runFresco = true;
    std::string frescoExe {"fresco"};
    int nJobs = 4;

    // ---------------- reaccion (igual que MakeFrescoInputs) ----------------
    int Z = 3;
    int A_dp = 8;
    double energy = 7.26557;
    ActPhysics::Particle pb {"7Li"};
    ActPhysics::Particle pt {"d"};
    ActPhysics::Particle pl {"p"};
    ActPhysics::Particle ph {"8Li"};

    // ---------------- tabla de profundidades s -> formato DepthTable ----------------
    // resultados_profundidad_s.txt: criterio Ex E_obj nLigados p1 a r0 E_pico delta_max
    // DepthTable:                   criterio L j Ex E_obj rama p1 E_res Gamma
    const std::string convTable {outDir + "/depths_s.txt"};
    std::filesystem::create_directories(outDir);
    {
        std::ifstream in(sTable);
        if(!in)
        {
            std::cerr << "Cannot open " << sTable << " (run search_depth.cxx(true) first)" << std::endl;
            return;
        }
        std::ofstream out(convTable);
        out << "# from " << sTable << " (criterio=" << sCriterion << ", nLigados=" << ramaS << ")\n";
        std::string line;
        while(std::getline(in, line))
        {
            if(line.empty() || line[0] == '#')
                continue;
            std::istringstream iss(line);
            std::string crit, sEx, sEobj, sN, sP1;
            if(!(iss >> crit >> sEx >> sEobj >> sN >> sP1) || crit != sCriterion || std::stoi(sN) != ramaS)
                continue;
            out << "90 0 0.5 " << sEx << " " << sEobj << " 1 " << sP1 << " nan nan\n";
        }
    }
    DepthTable depths;
    std::cout << "Depth table (s-wave, " << sCriterion << ", nLigados=" << ramaS << "): " << depths.Read(convTable)
              << " points" << std::endl;

    // ---------------- plantilla ----------------
    std::vector<std::string> tpl;
    {
        std::ifstream f(templatePath);
        if(!f)
        {
            std::cerr << "Cannot open template " << templatePath << std::endl;
            return;
        }
        std::string line;
        while(std::getline(f, line))
        {
            if(!line.empty() && line.back() == '\r')
                line.pop_back();
            tpl.push_back(line);
        }
    }

    const std::string modelDir {outDir + "/" + ModelName(st.model)};
    std::filesystem::create_directories(modelDir);
    std::ofstream manifest(modelDir + "/manifest.csv");
    manifest << "Ex,orbital,l,j,bandt,qval,be,equivalentEnergy,depth,er,model,J\n";

    std::vector<std::string> dirs;
    for(double Ex : exList)
    {
        auto kin {ActPhysics::Kinematics(pt, pb, ph, pl, energy * 2, Ex)};
        double eq {kin.ComputeEquivalentBeamEnergy()};
        OMPNumbers kd = KDParams(Z, A_dp, eq).Get();      // p + 8Li
        OMPNumbers rem = KDParams(Z, A_dp - 1, eq).Get(); // remanente 7Li + p
        for(double J : finalJ)
        {
            if(!CanCouple(J, orb))
                continue;
            const auto dir = modelDir + "/Ex_" + Fmt(Ex, 3) + "/" + StateLabel(J, FinalParity(orb)) + "/" + orb.name;
            try
            {
                CleanFolder(dir);
                auto r = BuildInput(tpl, Ex, orb, J, kd, rem, st, &depths);
                std::string text = r.text;
                // er del overlap (kind=0): plantilla o erS
                std::vector<std::string> L;
                {
                    std::istringstream ss(text);
                    std::string l;
                    while(std::getline(ss, l))
                        L.push_back(l);
                }
                double er {};
                for(size_t i = 0; i < L.size(); ++i)
                    if(StartsWith(L[i], "&overlap"))
                    {
                        size_t e = StatementEnd(L, i);
                        auto kind = GetInRange(L, i, e, "kind");
                        if(kind && std::lround(*kind) == 0)
                        {
                            if(erS != 0)
                                SetInRange(L, i, e, "er", Fmt(erS, 5));
                            er = GetInRange(L, i, e, "er").value_or(0);
                            break;
                        }
                        i = e;
                    }
                std::ostringstream o;
                for(auto& l : L)
                    o << l << '\n';
                std::filesystem::create_directories(dir);
                std::ofstream(dir + "/fresco.in") << o.str();
                std::filesystem::copy_file(fort4Path, dir + "/fort.4",
                                           std::filesystem::copy_options::overwrite_existing);
                dirs.push_back(dir);
                manifest << Fmt(Ex, 3) << ',' << orb.name << ',' << orb.l << ',' << Fmt(orb.j, 1) << ',' << r.bandt
                         << ',' << Fmt(r.qval, 3) << ',' << Fmt(r.be, 3) << ',' << Fmt(eq, 5) << ',' << Fmt(r.depth, 4)
                         << ',' << Fmt(er, 5) << ',' << ModelName(st.model) << ',' << Fmt(J, 1) << '\n';
                std::cout << "Ex=" << Fmt(Ex, 3) << " " << StateLabel(J, r.bandt) << " " << orb.name
                          << "  be=" << Fmt(r.be, 3) << "  p1=" << Fmt(r.depth, 4) << " (" << r.depthInfo
                          << ")  er=" << Fmt(er, 3) << "  Eequiv=" << Fmt(eq, 4) << std::endl;
                for(const auto& w : r.warns)
                    std::cout << "      WARNING: " << w << std::endl;
            }
            catch(const std::exception& e)
            {
                std::cerr << "!! Ex=" << Ex << " J=" << J << ": " << e.what() << std::endl;
            }
        }
    }
    if(runFresco && !dirs.empty())
        RunAll(dirs, frescoExe, nJobs);
}
