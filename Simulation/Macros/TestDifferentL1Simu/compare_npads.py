#!/usr/bin/env python3
# Does the GET trigger (amplitude instead of integrated charge, same 3e4 threshold) still reproduce the data
# observables used to tune the threshold (Macros/Charge Threshold/PlotCorrelations_Simu_Exp_ChargeThreshold.cxx):
# nPads out of the exclusion zone vs theta3Lab and vs TL, for (d,d) and (d,p) L1?
# Data: PostAnalysis/Outputs/tree_ex_F_7Li_d_{d,p}_filtered.root, L1 (no silicon), nPads = voxels of every cluster
#       with y outside [56, 71] (same definition as the tuning macro)
# Sim : original production (Simulation/Outputs/7Li), variants baseline / getTrigger / getReadout / both
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActTPCData.h"')
ROOT.gInterpreter.Declare("""
int CountPadsOutEZ(ActRoot::TPCData& tpc)
{
    int n {};
    for(auto& cl : tpc.fClusters)
        for(auto& v : cl.GetRefToVoxels())
        {
            int iy = v.GetPosition().Y();
            if(iy < 56 || iy > 71)
                n++;
        }
    return n;
}
""")

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "../../..")
ODIR = os.path.join(HERE, "Outputs/analysis")

CH = {
    "d": dict(data="PostAnalysis/Outputs/tree_ex_F_7Li_d_d_filtered.root",
              orig="Simulation/Outputs/7Li/2H_2H_TRIUMF_Eex_0.000_nPS_0_pPS_0_L1.root",
              var={"baseline": "Outputs/dd/dd_baseline.root", "getTrigger": "Outputs/dd/dd_getTrigger.root",
                   "getReadout": "Outputs/dd/dd_getReadout.root",
                   "getTrigger,getReadout": "Outputs/dd/dd_getTrigger_getReadout.root"},
              thRange=(76, 84), thPlot=(60, 95), label="(d,d) elástico"),
    "p": dict(data="PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root",
              orig="Simulation/Outputs/7Li/2H_1H_TRIUMF_Eex_0.000_nPS_0_pPS_0_L1.root",
              var={"baseline": "Outputs/variants/v_baseline_Ex_0.root",
                   "getTrigger": "Outputs/variants/v_getTrigger_Ex_0.root",
                   "getReadout": "Outputs/variants/v_getReadout_Ex_0.root"},
              thRange=(135, 170), thPlot=(120, 180), label="(d,p) g.s."),
}
ONLY = os.environ.get("ONLY")
if ONLY:
    CH = {k: v for k, v in CH.items() if k in ONLY.split(",")}
TLRANGE = (10, 120)
NPADS = (8, 100)


def data_arrays(fn, ch):
    df = ROOT.RDataFrame("Final_Tree", os.path.join(TOP, fn))
    d = (df.Filter("!MergerData.fLight.IsFilled()")
         .Define("nPads", "CountPadsOutEZ(TPCData)")
         .Define("th", "MergerData.fThetaLight")
         .Define("TL", "MergerData.fLight.fTL"))
    if ch == "p":  # g.s. region only, as the simulation
        d = d.Filter("Ex > -0.5 && Ex < 0.5")
    a = d.AsNumpy(["nPads", "th", "TL"])
    return a["nPads"].astype(float), a["th"].astype(float), a["TL"].astype(float)


def sim_arrays(fn):
    a = ROOT.RDataFrame("SimulationTTree", fn).AsNumpy(["nPads", "theta3Lab", "TL"])
    th = a["theta3Lab"].astype(float)
    if np.nanmax(th) < 7:  # radians
        th = np.degrees(th)
    return a["nPads"].astype(float), th, a["TL"].astype(float)


def profile(x, y, edges):
    m = (y >= NPADS[0]) & (y <= NPADS[1])
    x, y = x[m], y[m]
    idx = np.digitize(x, edges) - 1
    c, mu, er = [], [], []
    for i in range(len(edges) - 1):
        s = y[idx == i]
        if len(s) < 10:
            continue
        c.append(0.5 * (edges[i] + edges[i + 1]))
        mu.append(s.mean())
        er.append(s.std() / np.sqrt(len(s)))
    return np.array(c), np.array(mu), np.array(er)


def fitpol(x, y, rng, deg):
    m = (x >= rng[0]) & (x <= rng[1]) & (y >= NPADS[0]) & (y <= NPADS[1])
    if m.sum() < 20:
        return None
    return np.polyfit(x[m], y[m], deg)


fig, axs = plt.subplots(len(CH), 2, figsize=(12, 4.3 * len(CH)), squeeze=False)
rows = []
for r, (ch, C) in enumerate(CH.items()):
    sets = []
    sets.append(("datos", data_arrays(C["data"], ch), "k", "o"))
    if os.path.exists(os.path.join(TOP, C["orig"])):
        sets.append(("original (do_simuL1)", sim_arrays(os.path.join(TOP, C["orig"])), "0.5", "s"))
    cols = {"baseline": "C0", "getTrigger": "C1", "getReadout": "C2", "getTrigger,getReadout": "C3"}
    for v, fn in C["var"].items():
        p = os.path.join(HERE, fn)
        if os.path.exists(p):
            sets.append((v, sim_arrays(p), cols[v], "^"))
    for c, (xname, rng, plot) in enumerate((("θ$_{lab}$ [°]", C["thRange"], C["thPlot"]), ("TL [mm]", TLRANGE, (0, 220)))):
        ax = axs[r, c]
        edges = np.linspace(plot[0], plot[1], 36)
        for name, (n, th, tl), col, mk in sets:
            x = th if c == 0 else tl
            pc, pm, pe = profile(x, n, edges)
            ax.errorbar(pc, pm, yerr=pe, fmt=mk + "-", ms=3, lw=1, color=col, label=name,
                        mfc="none" if name != "datos" else col)
            pf = fitpol(x, n, rng, 1 if c == 0 else 2)
            mean_in = np.mean(n[(x >= rng[0]) & (x <= rng[1]) & (n >= NPADS[0]) & (n <= NPADS[1])])
            rows.append((ch, xname.split()[0], name, mean_in, pf))
        ax.axvspan(*rng, color="0.9", zorder=0)
        ax.set_xlabel(xname)
        ax.set_ylabel("⟨nPads⟩ fuera de la zona de exclusión")
        ax.set_title(C["label"])
        ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(ODIR, "npads_data_vs_sim_GET.png"), dpi=125)

with open(os.path.join(ODIR, "npads_data_vs_sim_GET.txt"), "w") as fo:
    for ch, xn, name, mean_in, pf in rows:
        line = f"{ch} {xn:10s} {name:24s} <nPads> in fit range = {mean_in:6.2f}  fit = {np.round(pf, 4) if pf is not None else None}"
        print(line)
        fo.write(line + "\n")
