#!/usr/bin/env python3
# Extract per-event diagnostics of nPads (out of exclusion zone y in [56,71]) for (d,d) L1 data -> npz
import numpy as np, ROOT, os
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kError
ROOT.EnableImplicitMT(8)
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActTPCData.h"')
ROOT.gInterpreter.Declare(r"""
#include <set>
inline bool outEZ(float y){ int iy = (int)y; return iy < 56 || iy > 71; }
ROOT::RVecF Diag(ActRoot::TPCData& tpc, ActRoot::TPCData& get, ActRoot::MergerData& m)
{
    // 0 nAll (script def: voxels of all clusters out EZ)
    // 1 nUniquePads (clusters, unique x,y out EZ)
    // 2 nLight 3 nHeavy 4 nBeam 5 nOther (voxels out EZ per role, index in fClusters)
    // 6 nGET (unique pads out EZ in GETTree clusters + raw)  7 nGETclu (GETTree clusters only, unique)
    // 8 nSat (voxels out EZ with q>3700) 9 nClusters
    // 10 light xmin 11 xmax 12 ymin 13 ymax 14 zmin 15 zmax (pad/bin units)
    // 16 light nVox total 17 light unique pads total 18 light nVox out EZ with q>60
    // 19 maxVoxPerPad light 20 nRaw(TPCData) out EZ 21 qmax light
    ROOT::RVecF r(30, 0.f);
    float rpx=m.fRP.X()/2., rpy=m.fRP.Y()/2.; float far=-1;
    std::set<std::pair<int,int>> pads, padsGet, padsGetClu, padsLight;
    std::map<std::pair<int,int>, int> perPadLight;
    int idx = 0;
    float xmin=1e9,xmax=-1e9,ymin=1e9,ymax=-1e9,zmin=1e9,zmax=-1e9, qmax=0;
    for(auto& cl : tpc.fClusters)
    {
        for(auto& v : cl.GetRefToVoxels())
        {
            auto p = v.GetPosition();
            bool isLight = (idx == m.fLightIdx);
            if(isLight){
                xmin=std::min(xmin,p.X()); xmax=std::max(xmax,p.X()); ymin=std::min(ymin,p.Y()); ymax=std::max(ymax,p.Y());
                zmin=std::min(zmin,p.Z()); zmax=std::max(zmax,p.Z()); r[16]++; padsLight.insert({(int)p.X(),(int)p.Y()});
                perPadLight[{(int)p.X(),(int)p.Y()}]++; qmax=std::max(qmax,v.GetCharge());
                float dd=std::hypot(p.X()+0.5f-rpx,p.Y()+0.5f-rpy); if(dd>far){far=dd; r[22]=p.X()+0.5f; r[23]=p.Y()+0.5f; r[24]=p.Z()+0.5f;}
                if(outEZ(p.Y())){ if(v.GetCharge()<150) r[25]++; else if(v.GetCharge()<400) r[26]++; r[27]+=v.GetCharge(); }
            }
            if(!outEZ(p.Y())) continue;
            r[0]++;
            pads.insert({(int)p.X(),(int)p.Y()});
            if(isLight) { r[2]++; if(v.GetCharge()>60) r[18]++; }
            else if(idx == m.fHeavyIdx) r[3]++;
            else if(idx == m.fBeamIdx) r[4]++;
            else r[5]++;
            if(v.GetCharge() > 3700) r[8]++;
        }
        idx++;
    }
    for(auto& v : tpc.fRaw) if(outEZ(v.GetPosition().Y())) r[20]++;
    for(auto& cl : get.fClusters) for(auto& v : cl.GetRefToVoxels()){ auto p=v.GetPosition(); if(outEZ(p.Y())){ padsGet.insert({(int)p.X(),(int)p.Y()}); padsGetClu.insert({(int)p.X(),(int)p.Y()});} }
    for(auto& v : get.fRaw){ auto p=v.GetPosition(); if(outEZ(p.Y())) padsGet.insert({(int)p.X(),(int)p.Y()}); }
    r[1]=pads.size(); r[6]=padsGet.size(); r[7]=padsGetClu.size(); r[9]=tpc.fClusters.size();
    r[10]=xmin;r[11]=xmax;r[12]=ymin;r[13]=ymax;r[14]=zmin;r[15]=zmax; r[17]=padsLight.size();
    int mx=0; for(auto& [k,n]:perPadLight) mx=std::max(mx,n); r[19]=mx; r[21]=qmax;
    return r;
}
""")
TOP = "/media/data/S2384"
df = ROOT.RDataFrame("Final_Tree", TOP + "/PostAnalysis/Outputs/tree_ex_F_7Li_d_d_filtered.root")
d = (df.Filter("!MergerData.fLight.IsFilled()")
     .Define("D", "Diag(TPCData, GETTree_TPCData, MergerData)")
     .Define("th", "MergerData.fThetaLight").Define("TL", "MergerData.fLight.fTL").Define("rawTL", "MergerData.fLight.fRawTL")
     .Define("rpx", "MergerData.fRP.X()").Define("rpy", "MergerData.fRP.Y()").Define("rpz", "MergerData.fRP.Z()")
     .Define("phi", "MergerData.fPhiLight").Define("qave", "MergerData.fLight.fQave").Define("run", "MergerData.fRun")
     .Define("zD", "(float)zDrift").Define("Exf", "(float)Ex").Define("EV", "(float)EVertex"))
a = d.AsNumpy(["D", "th", "TL", "rawTL", "rpx", "rpy", "rpz", "phi", "qave", "run", "Exf", "EV", "zD"])
D = np.array([np.array(x) for x in a["D"]])
names = ["nAll","nUnique","nLight","nHeavy","nBeam","nOther","nGET","nGETclu","nSat","nClusters",
         "lxmin","lxmax","lymin","lymax","lzmin","lzmax","lNvox","lNpads","lNvoxOutQ60","lMaxVoxPerPad","nRawOut","lQmax","lastX","lastY","lastZ","lNlow150","lN150_400","lQsumOut","u28","u29"]
out = {n: D[:, i] for i, n in enumerate(names)}
for k in ["th", "TL", "rawTL", "rpx", "rpy", "rpz", "phi", "qave", "run", "Exf", "EV", "zD"]:
    out[k] = np.asarray(a[k], dtype=float)
here = os.path.dirname(os.path.abspath(__file__))
np.savez(os.path.join(here, "data_dd_L1.npz"), **out)
print("L1 events:", len(D))
