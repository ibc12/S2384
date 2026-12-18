// ---------------------------------------------------------------------
// Exporta las formas s-wave de FRESCO (shapes/<tag>_shape.dat) a ROOT:
//   g_<tag> : TGraph Ex -> forma (area 1, 1/MeV)
//   h_<tag> : TH1D con el binning de S2384Fit::Exdp_7Li (175 bines en [-5,25])
//             con el contenido = integral de la forma en cada bin (suma 1)
// OJO: es la forma "teorica", sin resolucion ni aceptancia. Para usarla como
// plantilla en Fitters::Model (como el hPS) hay que pasarla por la simulacion
// o convolucionarla con sigma(Ex) (ver SWaveShape_FRESCO.pdf, seccion 7).
//
// Uso: root -l -b -q ExportShapes.cxx
// ---------------------------------------------------------------------
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TList.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

void ExportShapes()
{
    TFile fout {"./shapes/swave_shapes.root", "RECREATE"};
    TSystemDirectory dir {"shapes", "./shapes"};
    auto* files {dir.GetListOfFiles()};
    files->Sort();
    for(auto* o : *files)
    {
        std::string name {o->GetName()};
        auto pos {name.find("_shape.dat")};
        if(pos == std::string::npos)
            continue;
        std::string tag {name.substr(0, pos)};
        std::ifstream in {"./shapes/" + name};
        std::string line;
        auto* g {new TGraph};
        g->SetNameTitle(("g_" + tag).c_str(), (tag + ";E_{x} [MeV];shape [1/MeV]").c_str());
        while(std::getline(in, line))
        {
            if(line.empty() || line[0] == '#')
                continue;
            std::istringstream iss {line};
            double erel, ex, ds, shape;
            iss >> erel >> ex >> ds >> shape;
            g->AddPoint(ex, shape);
        }
        // Histograma con el binning del ajuste: integral numerica fina de la forma en cada bin
        TH1D h {("h_" + tag).c_str(), (tag + ";E_{x} [MeV];fraccion por bin").c_str(), 175, -5, 25};
        double xmin {g->GetX()[0]}, xmax {g->GetX()[g->GetN() - 1]};
        for(int b = 1; b <= h.GetNbinsX(); b++)
        {
            double lo {std::max(h.GetBinLowEdge(b), xmin)}, hi {std::min(h.GetBinLowEdge(b + 1), xmax)};
            if(hi <= lo)
                continue;
            int n {200};
            double sum {};
            for(int i = 0; i < n; i++)
                sum += g->Eval(lo + (i + 0.5) * (hi - lo) / n) * (hi - lo) / n;
            h.SetBinContent(b, sum);
        }
        fout.cd();
        g->Write();
        h.Write();
        std::cout << tag << ": " << g->GetN() << " puntos, integral hist = " << h.Integral() << '\n';
    }
    fout.Close();
}
