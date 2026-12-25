# Data: pad multiplicity outside the exclusion zone for L1 events, several definitions
import ROOT, numpy as np
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel=ROOT.kError
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActTPCData.h"')
ROOT.gInterpreter.Declare("""
int NClu(ActRoot::TPCData& t){int n{};for(auto&c:t.fClusters)for(auto&v:c.GetRefToVoxels()){int y=v.GetPosition().Y();if(y<56||y>71)n++;}return n;}
int NRaw(ActRoot::TPCData& t){int n{};for(auto&v:t.fRaw){int y=v.GetPosition().Y();if(y<56||y>71)n++;}return n;}
int NAll(ActRoot::TPCData& t){return NClu(t)+NRaw(t);}
int NCluTot(ActRoot::TPCData& t){int n{};for(auto&c:t.fClusters)n+=c.GetSizeOfVoxels();return n;}
""")
for ch in ['d','p']:
    df=ROOT.RDataFrame("Final_Tree",f"../../../PostAnalysis/Outputs/tree_ex_F_7Li_d_{ch}_filtered.root").Filter("!MergerData.fLight.IsFilled()")
    if ch=='p': df=df.Filter("Ex>-0.5&&Ex<0.5")
    a=df.Define("nc","NClu(TPCData)").Define("nr","NRaw(TPCData)").Define("na","NAll(TPCData)").Define("ncl","(int)TPCData.fClusters.size()").Define("th","MergerData.fThetaLight").AsNumpy(["nc","nr","na","ncl","th"])
    nc,nr,na=a['nc'],a['nr'],a['na']
    print(f"== {ch}: N={len(nc)}  min nClu={nc.min()}  raw(unclustered) out EZ: mean {nr.mean():.2f}, frac>0 {np.mean(nr>0):.3f}; nclusters mean {a['ncl'].mean():.2f}")
    h=np.bincount(nc,minlength=31)[:31]; ha=np.bincount(na,minlength=31)[:31]
    print("n   :"," ".join(f"{i:4d}" for i in range(0,31)))
    print("clu :"," ".join(f"{x:4d}" for x in h))
    print("all :"," ".join(f"{x:4d}" for x in ha))
