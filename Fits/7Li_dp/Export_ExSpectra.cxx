#include "ActMergerData.h"

#include "ROOT/RDataFrame.hxx"

#include "TH1D.h"
#include "TROOT.h"
#include "TSystem.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "../../PrettyStyle.C"
#include "../Histos.h"

// Writes one histogram as text: Ex_center  counts  error  bin_low  bin_high
void WriteHistTxt(TH1* h, const std::string& path, const std::string& header)
{
    std::ofstream out {path};
    out << "# " << header << "\n";
    out << "# entries = " << h->GetEntries() << "\n";
    out << "# Ex_center[MeV]  counts  error  bin_low[MeV]  bin_high[MeV]\n";
    out << std::fixed << std::setprecision(5);
    for(int b = 1; b <= h->GetNbinsX(); b++)
    {
        out << h->GetBinCenter(b) << "  " << h->GetBinContent(b) << "  " << h->GetBinError(b) << "  "
            << h->GetBinLowEdge(b) << "  " << h->GetBinLowEdge(b) + h->GetBinWidth(b) << "\n";
    }
    out.close();
}

void Export_ExSpectra()
{
    PrettyStyle(false, false);
    ROOT::EnableImplicitMT();

    // ---- Configuration -------------------------------------------------
    std::string treeFile {"../../PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root"};
    std::string outDir {"./Outputs/ExTxtL1/"};

    // ThetaCM intervals (assumed in degrees: check the units of your "ThetaCM" column)
    double thetaMin {8}; // 15
    double thetaMax {40}; // 100
    double step {2};
    std::vector<double> edges;
    for(double t = thetaMin; t <= thetaMax + 1e-9; t += step)
        edges.push_back(t);
    // Or give custom edges instead:
    // std::vector<double> edges {5, 10, 15, 20, 30, 40, 60};
    // --------------------------------------------------------------------

    gSystem->mkdir(outDir.c_str(), true);

    // Same selection as Fit_lDependent: silicon events only
    ROOT::RDataFrame df {"Final_Tree", treeFile};
    auto def {df.Filter([](ActRoot::MergerData& m) { return m.fLight.IsFilled() == false; }, {"MergerData"})};

    // Book everything first so there is a single event loop
    auto hEx {def.Histo1D(S2384Fit::Exdp_7Li, "Ex")};
    std::vector<ROOT::RDF::RResultPtr<TH1D>> hs;
    for(size_t i = 0; i + 1 < edges.size(); i++)
    {
        auto cut {Form("ThetaCM >= %.4f && ThetaCM < %.4f", edges[i], edges[i + 1])};
        hs.push_back(def.Filter(cut).Histo1D(S2384Fit::Exdp_7Li, "Ex"));
    }

    // Total spectrum
    hEx->SetName("hEx");
    WriteHistTxt(hEx.GetPtr(), outDir + "hEx_total.txt", "Ex total, silicons only (ThetaCM: all)");

    // One txt per interval
    for(size_t i = 0; i < hs.size(); i++)
    {
        auto* h {hs[i].GetPtr()};
        h->SetName(Form("hEx_%zu", i));
        auto name {Form("hEx_theta_%.1f_%.1f.txt", edges[i], edges[i + 1])};
        auto header {Form("Ex, silicons only, ThetaCM in [%.2f, %.2f) deg", edges[i], edges[i + 1])};
        WriteHistTxt(h, outDir + name, header);
        std::cout << "Interval [" << edges[i] << ", " << edges[i + 1] << ") -> " << h->GetEntries() << " entries\n";
    }

    // One single txt with all the spectra as columns (easier to send)
    std::ofstream all {outDir + "hEx_all_intervals.txt"};
    all << "# Ex_center[MeV]  total";
    for(size_t i = 0; i < hs.size(); i++)
        all << "  theta_" << edges[i] << "_" << edges[i + 1];
    all << "\n# counts per bin; errors = sqrt(counts)\n";
    all << std::fixed << std::setprecision(5);
    for(int b = 1; b <= hEx->GetNbinsX(); b++)
    {
        all << hEx->GetBinCenter(b) << "  " << hEx->GetBinContent(b);
        for(auto& h : hs)
            all << "  " << h->GetBinContent(b);
        all << "\n";
    }
    all.close();

    std::cout << "Files written in " << outDir << std::endl;
}