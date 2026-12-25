#!/usr/bin/env python3
# Effective L1 trigger turn-on vs pads out of the exclusion zone (y 56-71, cluster voxels, as in the data analysis):
# ratio data / simulation WITHOUT the >=10 pads cut (Outputs/trig/dd_thr0.root, NPADS_THR=0), in theta_lab slices,
# normalised per slice on the bins n>=14 with enough data. (d,d) elastic L1, 7Li.
import os, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import ROOT
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kError
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActTPCData.h"')
ROOT.gInterpreter.Declare("int CPO(ActRoot::TPCData& t){int n{};for(auto&c:t.fClusters)for(auto&v:c.GetRefToVoxels()){int y=v.GetPosition().Y();if(y<56||y>71)n++;}return n;}")
H = os.path.dirname(os.path.abspath(__file__))
a = ROOT.RDataFrame("Final_Tree", os.path.join(H, "../../../PostAnalysis/Outputs/tree_ex_F_7Li_d_d_filtered.root")) \
    .Filter("!MergerData.fLight.IsFilled()").Define("n", "CPO(TPCData)").Define("th", "MergerData.fThetaLight").AsNumpy(["n", "th"])
s = ROOT.RDataFrame("SimulationTTree", os.path.join(H, "Outputs/trig/dd_thr0.root")).AsNumpy(["nPads", "theta3Lab"])
nd, thd, ns, ths = a["n"], a["th"], s["nPads"].astype(int), s["theta3Lab"]
e = np.array([0, 8, 10, 11, 12, 14, 17, 20, 25, 30, 40, 60])
c = 0.5 * (e[:-1] + e[1:]); c[0] = 4; c[1] = 8.5; c[2] = 10; c[3] = 11
fig, axs = plt.subplots(1, 2, figsize=(13, 4.8))
hdA, _ = np.histogram(nd, np.arange(0, 61)); hsA, _ = np.histogram(ns, np.arange(0, 61))
axs[0].step(np.arange(60), hdA / hdA.sum(), where="post", color="k", label="datos L1 (d,d)")
axs[0].step(np.arange(60), hsA / hsA.sum(), where="post", color="C0", label="sim. sin corte de pads")
axs[0].axvline(10, ls="--", color="C3", lw=1, label="corte actual ≥ 10"); axs[0].axvline(8, ls=":", color="C2", lw=1, label="≥ 8 (GET nominal)")
axs[0].set_xlabel("pads fuera de la zona de exclusión"); axs[0].set_ylabel("fracción de eventos"); axs[0].legend(fontsize=8); axs[0].set_title("(d,d) elástico L1: distribución de pads")
lines = []
for i, (lo, hi) in enumerate([(77, 79), (79, 80), (80, 81), (81, 82), (82, 83), (83, 85)]):
    md = (thd >= lo) & (thd < hi); ms = (ths >= lo) & (ths < hi)
    hd, _ = np.histogram(nd[md], e); hs, _ = np.histogram(ns[ms], e)
    ref = [j for j in range(len(hd)) if e[j] >= 14 and hd[j] >= 150]
    k = hd[ref].sum() / hs[ref].sum(); r = hd / np.maximum(hs * k, 1e-9); er = np.sqrt(hd) / np.maximum(hs * k, 1e-9)
    axs[1].errorbar(c + 0.12 * (i - 2.5), r, yerr=er, fmt="o", ms=3, label=f"θlab {lo}–{hi}°")
    lines.append(f"theta [{lo},{hi}): " + " ".join(f"{x:.2f}" for x in r))
axs[1].axhline(1, color="0.5", lw=1); axs[1].axvline(10, ls="--", color="C3", lw=1); axs[1].axvline(8, ls=":", color="C2", lw=1)
axs[1].set_xlim(0, 45); axs[1].set_ylim(0, 1.5); axs[1].set_xlabel("pads fuera de la zona de exclusión"); axs[1].set_ylabel("datos / simulación")
axs[1].set_title("Eficiencia de trigger efectiva (por franja de θlab)"); axs[1].legend(fontsize=7, ncol=2)
fig.tight_layout(); fig.savefig(os.path.join(H, "Outputs/analysis/trigger_turnon.png"), dpi=125)
with open(os.path.join(H, "Outputs/analysis/trigger_turnon.txt"), "w") as f:
    f.write("bins " + " ".join(map(str, e)) + "\n" + "\n".join(lines) + "\n")
print("\n".join(lines))
