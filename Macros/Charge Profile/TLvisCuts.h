#ifndef TLvisCuts_h
#define TLvisCuts_h
// Common pieces of the TLvis PID cuts (L1, 7Li run, filtered data):
//   TLvis = fLight.fTL - sFirst  [mm]: track length measured from the first voxel of the light cluster,
//           i.e. the visible part of the track whose charge is Qtot. sFirst (and eps) come from Step2
//           (step2_fits_all.root); TL, RawTL and Qtot are taken from the CURRENT MergerData of
//           PostAnalysis/Outputs/tree_preprocess_F_7Li.root (re-run on 2026-12-21: Qtot changed by ~1 %)
//   PID plane: TLvis (x) vs Qtot = fLight.fQtotal (y)
// Cuts: TCutG named "CUTG" (the name ActRoot::CutsManager reads by default), one file per cut:
//   ./Cuts/TLvis/tlvis_p_all.root         -> all |eps|
//   ./Cuts/TLvis/tlvis_p_eps<i>.root      -> |eps| class i (kEpsEdges)
#include "TCutG.h"
#include "TFile.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <utility>
#include <vector>

namespace TLvis
{
// |eps| classes (same as Sec. 10 of the report). Change here if you want other classes
const std::vector<double> kEpsEdges {0, 20, 40, 50, 60, 75};
inline int NEps() { return (int)kEpsEdges.size() - 1; }
inline int EpsBin(double absEps)
{
    for(int i = 0; i < NEps(); i++)
        if(absEps >= kEpsEdges[i] && absEps < kEpsEdges[i + 1])
            return i;
    return -1;
}

const TString kCutDir {"./Cuts/TLvis/"};
inline TString CutFile(int bin) // bin = -1 -> all eps
{
    return bin < 0 ? kCutDir + "tlvis_p_all.root" : kCutDir + TString::Format("tlvis_p_eps%d.root", bin);
}
inline TString Tag(const TString& mode) { return mode; } // "all", "eps" or "official"

struct Info
{
    float TLvis {}, Qtot {}, eps {}, rawTL {};
};
struct Aux
{
    float sFirst {}, eps {};
};
using Key = std::pair<int, int>; // (run, MergerData::fEntry)

// (run, entry) -> sFirst, |eps| for every L1 event of Step2
inline std::map<Key, Aux> ReadInfo(const TString& file = "./Outputs/step2_fits_all.root")
{
    std::map<Key, Aux> m;
    TFile f(file);
    auto* t = f.Get<TTree>("Fits");
    if(!t)
    {
        std::cout << "TLvis::ReadInfo(): no tree Fits in " << file << '\n';
        return m;
    }
    int run, entry;
    double eps, TL, sFirst, Qtot, rawTL;
    t->SetBranchAddress("run", &run);
    t->SetBranchAddress("entry", &entry);
    t->SetBranchAddress("eps", &eps);
    t->SetBranchAddress("TL", &TL);
    t->SetBranchAddress("sFirst", &sFirst);
    t->SetBranchAddress("Qtot", &Qtot);
    t->SetBranchAddress("rawTL", &rawTL);
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        if(!std::isfinite(sFirst) || sFirst > 1e8)
            continue;
        m[{run, entry}] = {float(sFirst), float(std::abs(eps))};
    }
    return m;
}
// PID variables of one event: current TL / RawTL / Qtot + sFirst, eps of Step2 (TLvis = -1 if not in Step2)
inline Info MakeInfo(const std::map<Key, Aux>& aux, int run, int entry, double TL, double rawTL, double Qtot)
{
    auto it = aux.find({run, entry});
    if(it == aux.end())
        return {-1, float(Qtot), -1, float(rawTL)};
    return {float(TL - it->second.sFirst), float(Qtot), it->second.eps, float(rawTL)};
}

inline TCutG* ReadCut(const TString& file, const char* name = "CUTG")
{
    if(gSystem->AccessPathName(file))
        return nullptr;
    TFile f(file);
    auto* c = f.Get<TCutG>(name);
    return c ? (TCutG*)c->Clone() : nullptr;
}

// Selection of a mode:
//   "all"      : one cut for every |eps|            (tlvis_p_all.root)
//   "eps"      : one cut per |eps| class            (tlvis_p_eps<i>.root); events of a class without cut are rejected
//   "official" : the PostAnalysis cut in RawTL      (sanity check: must reproduce tree_ex_F_7Li_d_p_filtered)
//   "official60": the PostAnalysis cut, only |eps| < 60 deg (reference for "eps" when the 60-75 class has no cut)
class Selector
{
public:
    explicit Selector(const TString& mode) : fMode(mode)
    {
        if(mode == "all")
            fCuts.push_back(Load(CutFile(-1)));
        else if(mode == "eps")
            for(int i = 0; i < NEps(); i++)
                fCuts.push_back(Load(CutFile(i)));
        else if(mode == "official" || mode == "official60")
            fCuts.push_back(Load("../../PostAnalysis/Cuts/pid_p_l1_7Li.root"));
        else
            std::cout << "TLvis::Selector: unknown mode " << mode << '\n';
    }
    bool Pass(const Info& in) const
    {
        if(fMode == "official")
            return fCuts[0] && fCuts[0]->IsInside(in.rawTL, in.Qtot);
        if(fMode == "official60") // official cut restricted to the |eps| range of the TLvis "eps" cuts (< 60 deg)
            return fCuts[0] && in.eps >= 0 && in.eps < 60 && fCuts[0]->IsInside(in.rawTL, in.Qtot);
        int i = fMode == "all" ? 0 : EpsBin(in.eps);
        if(i < 0 || i >= (int)fCuts.size() || !fCuts[i])
            return false;
        return fCuts[i]->IsInside(in.TLvis, in.Qtot);
    }
    bool Ok() const
    {
        for(auto* c : fCuts)
            if(c)
                return true;
        return false;
    }

private:
    TCutG* Load(const TString& file)
    {
        auto* c = ReadCut(file);
        std::cout << "TLvis::Selector: " << file << (c ? "  -> read" : "  -> NOT FOUND") << '\n';
        return c;
    }
    TString fMode;
    std::vector<TCutG*> fCuts;
};
} // namespace TLvis
#endif
