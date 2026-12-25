import ROOT, numpy as np
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel=ROOT.kError
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActTPCData.h"')
ROOT.gInterpreter.Declare("""
ROOT::RVecF Feat(ActRoot::TPCData& t, ActRoot::MergerData& m){
  int n{}; float zmin{1e9},zmax{-1e9}; int up{},dn{};
  for(auto&c:t.fClusters)for(auto&v:c.GetRefToVoxels()){float y=v.GetPosition().Y(),z=v.GetPosition().Z();
    if(y<56||y>71){n++;zmin=std::min(zmin,z);zmax=std::max(zmax,z); if(y>71)up++; else dn++;}}
  float uz=0; if(m.fLightIdx>=0 && m.fLightIdx<(int)t.fClusters.size()){auto d=t.fClusters[m.fLightIdx].GetLine().GetDirection().Unit(); uz=std::abs(d.Z());}
  return {(float)n, zmax-zmin, uz, (float)(up>=dn), (float)m.fRP.X(), (float)m.fThetaLight, (float)m.fRun, (float)m.fLight.fQave};
}""")
df=ROOT.RDataFrame("Final_Tree","../../../PostAnalysis/Outputs/tree_ex_F_7Li_d_d_filtered.root").Filter("!MergerData.fLight.IsFilled()")
F=np.array([list(x) for x in df.Define("F","Feat(TPCData,MergerData)").AsNumpy(["F"])["F"]])
n,dz,uz,up,rpx,th,run,qave=F.T
def row(name,m):
    h=np.bincount(n[m].astype(int),minlength=16)[:16]
    print(f"{name:28s} N={m.sum():6d}  n=6..15: {' '.join(f'{x:4d}' for x in h[6:16])}   N(<10)/N(10-11)={h[:10].sum()/max(h[10:12].sum(),1):.3f}  N10/N11={h[10]/max(h[11],1):.2f}")
row("all",n>=0)
print("drift (z bins) span of out-EZ voxels: quantiles",np.percentile(dz,[10,50,90]))
for lo,hi in [(0,3),(3,6),(6,12),(12,25),(25,999)]: row(f"zspan [{lo},{hi}) bins",(dz>=lo)&(dz<hi))
for lo,hi in [(0,.2),(.2,.4),(.4,.6),(.6,1.01)]: row(f"|uz| [{lo},{hi})",(uz>=lo)&(uz<hi))
row("light side up (y>71)",up==1); row("light side down",up==0)
for lo,hi in [(0,80),(80,140),(140,200),(200,260)]: row(f"rp.x [{lo},{hi}) mm",(rpx>=lo)&(rpx<hi))
for lo,hi in [(60,76),(76,80),(80,84),(84,95)]: row(f"theta [{lo},{hi})",(th>=lo)&(th<hi))
for r in np.unique(run)[:40]:
    m=run==r
    if m.sum()>800: row(f"run {int(r)}",m)
