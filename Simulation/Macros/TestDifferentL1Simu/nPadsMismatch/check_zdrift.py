#!/usr/bin/env python3
# Recompute Pipe0 zDrift on the final tree and compare with the stored branch and with the true track-end dz
import numpy as np, ROOT
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kError
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActTPCData.h"')
ROOT.gInterpreter.Declare(r"""
ROOT::RVecF ZD(ActRoot::MergerData& m, ActRoot::TPCData& tpc){
  ROOT::RVecF r(6,-999.f);
  int idx=m.fLightIdx; if(idx<0||idx>=(int)tpc.fClusters.size()||tpc.fRPs.empty()) return r;
  auto rpVox=tpc.fRPs.front(); float maxD=-1,zE=0;
  for(auto& v: tpc.fClusters[idx].GetRefToVoxels()){auto p=v.GetPosition(); float dd=std::sqrt(std::pow(p.X()-rpVox.X(),2)+std::pow(p.Y()-rpVox.Y(),2)+std::pow(p.Z()-rpVox.Z(),2)); if(dd>maxD){maxD=dd;zE=p.Z();}}
  r[0]=110+(zE-rpVox.Z())*2.84032; r[1]=rpVox.X(); r[2]=rpVox.Y(); r[3]=rpVox.Z(); r[4]=tpc.fRPs.size(); r[5]=zE; return r;}
""")
df=ROOT.RDataFrame("Final_Tree","/media/data/S2384/PostAnalysis/Outputs/tree_ex_F_7Li_d_d_filtered.root").Filter("!MergerData.fLight.IsFilled()")
a=df.Define("Z","ZD(MergerData,TPCData)").Define("rpx","MergerData.fRP.X()").Define("rpz","MergerData.fRP.Z()").AsNumpy(["Z","zDrift","rpx","rpz"])
Z=np.array([np.array(x) for x in a["Z"]])
print("recomputed vs stored zDrift: median |diff|",np.median(np.abs(Z[:,0]-a["zDrift"])), "frac |diff|<1:",(np.abs(Z[:,0]-a["zDrift"])<1).mean())
print("fRPs.front() vs MergerData.fRP: x(pad) vs rpx/2 median diff",np.median(Z[:,1]-a["rpx"]/2)," z(bin) vs rpz/2.84 median diff",np.median(Z[:,3]-a["rpz"]/2.84032))
print("nRPs distribution",np.bincount(Z[:,4].astype(int))[:6])
