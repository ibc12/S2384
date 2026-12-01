// Suma de factores espectroscopicos C2S de los outputs sfo-tls (Li8 <-> Li7 + n)
// Ponderacion (2Jf+1)/(2Ji+1) con Jf e Ji tomados del nombre del archivo
// (..._tr_j<2Jf><paridad>_j<2Ji><paridad>.txt)
//
// Compilar:  g++ -std=c++17 -O2 -o suma_sfo_tls suma_sfo_tls.cpp
// ROOT:      root -l 'sum_sfo_tls.cpp'   (o .x sum_sfo_tls.cpp)

#include <regex>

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
            datos[actual].push_back({tjf, tji, c2s});
        }
    }
    return datos;
}

void sum_sfo_tls()
{
    // ---------------- variables de usuario ----------------
    std::string path = "../../../Tese/Li7-Li8"; // carpeta con los log_*.txt
    std::vector<std::string> orbitales = {"p1/2", "p3/2", "d3/2", "d5/2"};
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
                s += r.c2s;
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
}