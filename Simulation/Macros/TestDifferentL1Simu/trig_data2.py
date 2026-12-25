import ROOT, numpy as np
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel=ROOT.kError
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActTPCData.h"')
ROOT.gInterpreter.Declare("""
#include <set>
ROOT::RVecI Info(ActRoot::TPCData& t, ActRoot::MergerData& m){
  // per event: [nOut all clusters, nOut light cl, nIn light cl, size light, nOut others, minClusterSize, nUniquePadsOut, nclusters, lightIdx]
  int nOut{},nOutL{},nInL{},sizeL{},nOutO{},minS{100000};
  std::set<std::pair<int,int>> pads;
  for(int i=0;i<(int)t.fClusters.size();i++){auto&c=t.fClusters[i]; minS=std::min(minS,(int)c.GetSizeOfVoxels());
    for(auto&v:c.GetRefToVoxels()){int x=v.GetPosition().X(),y=v.GetPosition().Y(); bool out=(y<56||y>71);
      if(out){nOut++;pads.insert({x,y});}
      if(i==m.fLightIdx){sizeL++; if(out)nOutL++; else nInL++;} else if(out) nOutO++;}}
  return {nOut,nOutL,nInL,sizeL,nOutO,minS,(int)pads.size(),(int)t.fClusters.size(),m.fLightIdx};
}""")
df=ROOT.RDataFrame("Final_Tree","../../../PostAnalysis/Outputs/tree_ex_F_7Li_d_d_filtered.root").Filter("!MergerData.fLight.IsFilled()")
a=np.array([list(x) for x in df.Define("I","Info(TPCData,MergerData)").AsNumpy(["I"])["I"]])
nOut,nOutL,nInL,sizeL,nOutO,minS,nUP,ncl,li=a.T
print("fraction of events with lightIdx valid:",np.mean(li>=0))
print("min cluster size over all events:",minS.min(), " distribution of min size (10..20):",np.bincount(minS,minlength=21)[10:21])
print("voxels/pad (out EZ): mean",np.mean(nOut/np.maximum(nUP,1)))
for lo,hi in [(9,10),(10,11),(11,12),(12,14),(14,20),(20,40)]:
    m=(nOut>=lo)&(nOut<hi)
    if m.sum()==0: continue
    print(f"nOut[{lo},{hi}): N={m.sum():5d} light out {nOutL[m].mean():5.1f} light in {nInL[m].mean():5.1f} lightSize {sizeL[m].mean():5.1f} others out {nOutO[m].mean():5.1f} uniquePads {nUP[m].mean():5.1f} ncl {ncl[m].mean():.2f}")
print("light cluster size distribution 10..25:",np.bincount(sizeL,minlength=26)[10:26])
print("light out-EZ distribution 0..20:",np.bincount(nOutL,minlength=21)[:21])
