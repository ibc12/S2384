import ROOT, numpy as np
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel=ROOT.kError
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActTPCData.h"')
ROOT.gInterpreter.Declare("""
// all voxels of all clusters + raw (unclustered): y, q, flag(cluster=1)
ROOT::RVecF Ys(ActRoot::TPCData& t){ROOT::RVecF r;for(auto&c:t.fClusters)for(auto&v:c.GetRefToVoxels())r.push_back(v.GetPosition().Y());return r;}
ROOT::RVecF Qs(ActRoot::TPCData& t){ROOT::RVecF r;for(auto&c:t.fClusters)for(auto&v:c.GetRefToVoxels())r.push_back(v.GetCharge());return r;}
ROOT::RVecF RYs(ActRoot::TPCData& t){ROOT::RVecF r;for(auto&v:t.fRaw)r.push_back(v.GetPosition().Y());return r;}
ROOT::RVecF RQs(ActRoot::TPCData& t){ROOT::RVecF r;for(auto&v:t.fRaw)r.push_back(v.GetCharge());return r;}
""")
import sys
ch=sys.argv[1] if len(sys.argv)>1 else 'd'
df=ROOT.RDataFrame("Final_Tree",f"../../../PostAnalysis/Outputs/tree_ex_F_7Li_d_{ch}_filtered.root").Filter("!MergerData.fLight.IsFilled()")
a=df.Define("y","Ys(TPCData)").Define("q","Qs(TPCData)").Define("ry","RYs(TPCData)").Define("rq","RQs(TPCData)").Define("th","MergerData.fThetaLight").AsNumpy(["y","q","ry","rq","th"])
Y=[np.asarray(v) for v in a['y']]; Q=[np.asarray(v) for v in a['q']]
RY=[np.asarray(v) for v in a['ry']]; RQ=[np.asarray(v) for v in a['rq']]
def counts(lo,hi,T,raw=False):
    out=[]
    for i in range(len(Y)):
        y,q=Y[i],Q[i]
        if raw: y=np.concatenate([y,RY[i]]); q=np.concatenate([q,RQ[i]])
        out.append(np.sum(((y<lo)|(y>hi))&(q>T)))
    return np.array(out)
def step(n):
    h=np.bincount(n,minlength=40)[:40].astype(float)
    # step location: first bin c where h[c] >= 20% of mean(h[c+2..c+8]) ; sharpness = h[c-1]/h[c+2]
    ref=np.array([h[c+2:c+9].mean() for c in range(32)])
    c=int(np.argmax(h[:32]>=0.2*np.maximum(ref,1)))
    return c,h
print(f"== {ch} N={len(Y)}")
# one-sided: is the light going up or down? count separately the side with the light
print("---- full histograms n=0..16, T>60 (clusters only) and with raw")
for raw in [False,True]:
  for lo,hi in [(56,71),(55,71),(56,72),(55,72),(54,72),(55,73),(54,73)]:
    for T in [60]:
        h=np.bincount(counts(lo,hi,T,raw),minlength=17)[:17]
        print(f"raw={int(raw)} y[{lo},{hi}] T>{T}:", " ".join(f"{x:4d}" for x in h))
