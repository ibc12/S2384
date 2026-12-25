// =============================================================================
// Step0_SkimL1.cxx
// -----------------------------------------------------------------------------
// Skim of ALL the L1-triggered (GATCONF == 8) events of the 7Li run.
// Default input (v2 of the study): the FILTERED preprocess tree
//   PostAnalysis/Outputs/tree_preprocess_F_7Li.root   (Pipe0 with isFiltered = true:
//   heavy Qave < 2000, heavy reaches x > 240 mm, no high charge in the L1 exclusion
//   zone, L1 zDrift inside the per-run limits and light Qave > 400)
// keeping what the charge-profile and contamination studies need:
//   - MergerData (RP, angles, TL, RawTL, Qtotal, Qave, ActRoot QProfile, heavy info...)
//   - the voxels of the light cluster (pad units, one voxel per pad)
//   - vzf: fractional part of Z kept by ActRoot (Voxel::fZs) -> peak time with
//          1 time-bucket (0.71 mm) precision instead of the RebinZ=4 bin (2.84 mm)
//   - the fitted lines of the light, heavy and beam clusters (pad units)
//   - the voxels of the heavy cluster (pad units)
//   - flags: inside proton / deuteron L1 PID cuts of PostAnalysis
// Output: ./Outputs/L1_skim_7Li_F.root (or L1_skim_7Li.root if filtered = false)
//
// Usage: root -l -b -q Step0_SkimL1.cxx          (filtered, default)
//        root -l -b -q 'Step0_SkimL1.cxx(false)'  (unfiltered, v1 of the study)
//        root -l -b -q 'Step0_SkimL1.cxx(true,"11Li")'  (11Li run: L1_skim_11Li_F.root, adds inT with the
//                                                         PostAnalysis triton L1 cut)
// =============================================================================
#include "ActCutsManager.h"
#include "ActMergerData.h"
#include "ActModularData.h"
#include "ActTPCData.h"

#include "ROOT/RDataFrame.hxx"

#include "TString.h"

#include <functional>
#include <string>
#include <vector>

void Step0_SkimL1(bool filtered = true, std::string beam = "7Li")
{
    ROOT::EnableImplicitMT();
    const bool is11 = beam == "11Li";
    TString in = Form("../../PostAnalysis/Outputs/tree_preprocess%s_%s.root", filtered ? "_F" : "", beam.c_str());
    TString out = Form("./Outputs/L1_skim_%s%s.root", beam.c_str(), filtered ? "_F" : "");
    ROOT::RDataFrame df {"PreProcessed_Tree", in.Data()};

    ActRoot::CutsManager<std::string> cuts;
    cuts.ReadCut("p", Form("../../PostAnalysis/Cuts/pid_p_l1_%s.root", beam.c_str()));
    cuts.ReadCut("d", Form("../../PostAnalysis/Cuts/pid_d_l1_%s.root", beam.c_str()));
    if(is11)
        cuts.ReadCut("t", "../../PostAnalysis/Cuts/pid_t_l1_11Li.root");

    auto dfL1 = df.Filter([](ActRoot::ModularData& mod, ActRoot::MergerData& m)
                          { return mod.Get("GATCONF") == 8 && m.fLightIdx != -1 && !m.fLight.IsFilled(); },
                          {"ModularData", "MergerData"});

    // which: 0 light, 1 heavy, 2 beam
    auto getCl = [](const ActRoot::MergerData& m, const ActRoot::TPCData& tpc, int which) -> const ActRoot::Cluster*
    {
        int idx = which == 0 ? m.fLightIdx : (which == 1 ? m.fHeavyIdx : m.fBeamIdx);
        if(idx < 0 || idx >= (int)tpc.fClusters.size())
            return nullptr;
        return &tpc.fClusters[idx];
    };
    using VoxFn = std::function<float(const ActRoot::Voxel&)>;
    auto voxVec = [getCl](int which, VoxFn f)
    {
        return [getCl, which, f](ActRoot::MergerData& m, ActRoot::TPCData& t)
        {
            std::vector<float> v;
            if(auto* c = getCl(m, t, which))
                for(auto& vox : c->GetVoxels())
                    v.push_back(f(vox));
            return v;
        };
    };
    auto lineVec = [getCl](int which, bool point)
    {
        return [getCl, which, point](ActRoot::MergerData& m, ActRoot::TPCData& t)
        {
            std::vector<float> v(3, 0);
            if(auto* c = getCl(m, t, which))
            {
                if(point)
                {
                    auto p = c->GetLine().GetPoint();
                    v = {p.X(), p.Y(), p.Z()};
                }
                else
                {
                    auto d = c->GetLine().GetDirection();
                    v = {d.X(), d.Y(), d.Z()};
                }
            }
            return v;
        };
    };
    VoxFn fx = [](const ActRoot::Voxel& v) { return v.GetPosition().X(); };
    VoxFn fy = [](const ActRoot::Voxel& v) { return v.GetPosition().Y(); };
    VoxFn fz = [](const ActRoot::Voxel& v) { return v.GetPosition().Z(); };
    VoxFn fq = [](const ActRoot::Voxel& v) { return v.GetCharge(); };
    VoxFn fzf = [](const ActRoot::Voxel& v)
    {
        const auto& zs = v.GetZs();
        float f = 0;
        for(auto z : zs)
            f += z / 1e4f;
        return zs.empty() ? 0.5f : f / zs.size();
    };
    const std::vector<std::string> cols {"MergerData", "TPCData"};

    auto def =
        dfL1.Define("run", [](ActRoot::MergerData& m) { return m.fRun; }, {"MergerData"})
            .Define("entry", [](ActRoot::MergerData& m) { return m.fEntry; }, {"MergerData"})
            .Define("vx", voxVec(0, fx), cols)
            .Define("vy", voxVec(0, fy), cols)
            .Define("vz", voxVec(0, fz), cols)
            .Define("vzf", voxVec(0, fzf), cols)
            .Define("vq", voxVec(0, fq), cols)
            .Define("vsat",
                    [getCl](ActRoot::MergerData& m, ActRoot::TPCData& t)
                    {
                        std::vector<bool> v;
                        if(auto* c = getCl(m, t, 0))
                            for(auto& vox : c->GetVoxels())
                                v.push_back(vox.GetIsSaturated());
                        return v;
                    },
                    cols)
            .Define("linePoint", lineVec(0, true), cols)
            .Define("lineDir", lineVec(0, false), cols)
            .Define("hx", voxVec(1, fx), cols)
            .Define("hy", voxVec(1, fy), cols)
            .Define("hz", voxVec(1, fz), cols)
            .Define("hq", voxVec(1, fq), cols)
            .Define("heavyPoint", lineVec(1, true), cols)
            .Define("heavyDir", lineVec(1, false), cols)
            .Define("beamPoint", lineVec(2, true), cols)
            .Define("beamDir", lineVec(2, false), cols)
            .Define("nClusters", [](ActRoot::TPCData& t) { return (int)t.fClusters.size(); }, {"TPCData"})
            .Define("inP", [&](ActRoot::MergerData& m) { return cuts.IsInside("p", m.fLight.fRawTL, m.fLight.fQtotal); },
                    {"MergerData"})
            .Define("inD", [&](ActRoot::MergerData& m) { return cuts.IsInside("d", m.fLight.fRawTL, m.fLight.fQtotal); },
                    {"MergerData"});

    std::vector<std::string> keep {"run", "entry", "zDrift", "MergerData", "vx", "vy", "vz", "vzf", "vq", "vsat",
                                   "linePoint", "lineDir", "hx", "hy", "hz", "hq", "heavyPoint", "heavyDir",
                                   "beamPoint", "beamDir", "nClusters", "inP", "inD"};
    if(is11)
    {
        auto defT = def.Define("inT", [&](ActRoot::MergerData& m)
                               { return cuts.IsInside("t", m.fLight.fRawTL, m.fLight.fQtotal); }, {"MergerData"});
        keep.push_back("inT");
        defT.Snapshot("L1", out.Data(), keep);
        std::cout << "Saved " << out << '\n';
        return;
    }
    def.Snapshot("L1", out.Data(), keep);
    std::cout << "Saved " << out << '\n';
}
