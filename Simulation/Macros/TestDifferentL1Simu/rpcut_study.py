#!/usr/bin/env python3
# Effective rp.x cut per Ex slice (L1, 7Li(d,p)).
# Data: PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root (L1 = light without silicons), rp.x = MergerData.fRP.X()
# Sim : L1 simulations with rp.x < 240 mm (production Outputs/7Li for Ex > 0, variant rpx240 for the g.s.)
# For each 1 MeV slice the simulated rp.x (true vertex, smeared with SIGRP) truncated at xc is compared in shape with the
# data in [XLO, XHI] (multinomial likelihood); xc is scanned and the minimum and its 1 sigma interval (Delta(-2lnL)=1)
# are taken as the effective cut.
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "../../..")
ODIR = os.path.join(HERE, "Outputs/analysis")
os.makedirs(ODIR, exist_ok=True)

XLO, XHI, BW = 170.0, 250.0, 2.5  # fit window and binning [mm]
SIGRP = 1.5  # assumed rp.x resolution of the data [mm] (sim rpReco/all: 0.1-1.2 mm)
XC = np.arange(210.0, 245.01, 0.5)
rng = np.random.default_rng(1)

# ---- data ----
df = ROOT.RDataFrame("Final_Tree", os.path.join(TOP, "PostAnalysis/Outputs/tree_ex_F_7Li_d_p_filtered.root"))
d = (df.Filter("!MergerData.fLight.IsFilled()").Define("rpx", "MergerData.fRP.fCoordinates.fX").AsNumpy(["rpx", "Ex"]))
drp, dex = d["rpx"].astype(float), d["Ex"].astype(float)

# ---- simulation ----
SIMDIR = os.path.join(TOP, "Simulation/Outputs/7Li")
SLICES = [(-0.5, ["0.000"]), (0.5, ["0.981"]), (1.5, ["2.255"]), (2.5, ["2.700", "3.210"]), (3.5, ["4.100"]),
          (4.5, ["4.600", "5.400"]), (5.5, ["6.100"]), (6.5, ["6.530", "7.100"]), (7.5, ["8.000"]),
          (8.5, ["8.600", "9.000"]), (9.5, ["10.000"])]


def simfile(ex):
    if ex == "0.000":
        return os.path.join(HERE, "Outputs/variants/v_rpx240_Ex_0.root")
    return os.path.join(SIMDIR, f"2H_1H_TRIUMF_Eex_{ex}_nPS_0_pPS_0_L1.root")


def sim_rp(states, lo):
    out = []
    for ex in states:
        a = ROOT.RDataFrame("SimulationTTree", simfile(ex)).AsNumpy(["vertexX", "Eex"])
        x, e = a["vertexX"], a["Eex"]
        x = x[(e >= lo) & (e < lo + 1)]
        # every state with the same weight
        out.append(x[rng.permutation(len(x))[:200000]])
    n = min(len(o) for o in out)
    return np.concatenate([o[:n] for o in out])


edges = np.arange(XLO, XHI + 1e-6, BW)
XTAIL = 215.0  # counting estimator: fraction of the window [XLO, XHI] with rp.x > XTAIL


def scan(nd, s_true, sig, fbg):
    """Shape likelihood vs xc. Template = (1-fbg) sim(true < xc, smeared sig) + fbg flat."""
    s = s_true + rng.normal(0, sig, len(s_true))
    ll, tm = [], {}
    for xc in XC:
        st, _ = np.histogram(s[s_true < xc], edges)
        p = (1 - fbg) * st / max(st.sum(), 1) + fbg / len(st)
        p = np.maximum(p, 1e-9)
        ll.append(-2 * np.sum(nd * np.log(p)))
        tm[xc] = p
    ll = np.array(ll) - min(ll)
    ib = int(np.argmin(ll))
    ok = ll <= 1.0
    return XC[ib], XC[ok].min(), XC[ok].max(), ll, tm


def counting(dx, s_true, sig):
    """Solve f_sim(xc) = f_data for f = N(rp > XTAIL) / N(XLO < rp < XHI); binomial error on f_data."""
    w = (dx > XLO) & (dx < XHI)
    n, k = int(w.sum()), int(np.sum(dx[w] > XTAIL))
    if n == 0:
        return np.nan, np.nan, np.nan
    s = s_true + rng.normal(0, sig, len(s_true))
    fs = []
    for xc in XC:
        ss = s[(s_true < xc) & (s > XLO) & (s < XHI)]
        fs.append(np.mean(ss > XTAIL) if len(ss) else 0)
    fs = np.array(fs)  # increasing with xc
    f = k / n
    df_ = np.sqrt(max(f * (1 - f), 1.0 / n) / n)
    inv = lambda y: np.interp(y, fs, XC, left=np.nan, right=np.nan)
    return float(inv(f)), float(inv(f - df_)), float(inv(f + df_))


res = []
curves = {}
for lo, states in SLICES:
    m = (dex >= lo) & (dex < lo + 1)
    dx = drp[m]
    nd, _ = np.histogram(dx, edges)
    s_true = sim_rp(states, lo)
    best, lo1, hi1, ll, tm = scan(nd, s_true, SIGRP, 0.02)
    syst = {}
    for sig in (0.5, 1.5, 3.0):
        for fb in (0.0, 0.02, 0.05):
            syst[(sig, fb)] = scan(nd, s_true, sig, fb)[0]
    cnt = counting(dx, s_true, SIGRP)
    cnt_sig = [counting(dx, s_true, sg)[0] for sg in (0.5, 3.0)]
    reach = np.percentile(s_true, 99.5)
    res.append(dict(lo=lo, states=states, N=int(m.sum()), Nwin=int(nd.sum()), Ngt220=int(np.sum(dx > 220)),
                    Ngt230=int(np.sum(dx > 230)), dmax=float(dx.max()) if len(dx) else np.nan, best=float(best),
                    lo1=float(lo1), hi1=float(hi1), simReach=float(reach),
                    systMin=float(min(syst.values())), systMax=float(max(syst.values())),
                    cnt=cnt[0], cntLo=cnt[1], cntHi=cnt[2], cntSig=cnt_sig,
                    ll230=float(ll[np.argmin(abs(XC - 230))]), ll240=float(ll[np.argmin(abs(XC - 240))])))
    curves[lo] = (ll, nd, tm[best], tm[240.0], tm[230.0])

# ---- print / save ----
with open(os.path.join(ODIR, "rpcut_slices.csv"), "w") as fo:
    fo.write("ExLo,ExHi,states,N,Nwindow,N>220,N>230,maxRPx,best,lo1sig,hi1sig,systMin,systMax,count,countLo,countHi,countSig0.5,countSig3,simReach99.5,dLL230,dLL240\n")
    for r in res:
        line = (f"{r['lo']:.1f},{r['lo'] + 1:.1f},{'/'.join(r['states'])},{r['N']},{r['Nwin']},{r['Ngt220']},{r['Ngt230']},"
                f"{r['dmax']:.1f},{r['best']:.1f},{r['lo1']:.1f},{r['hi1']:.1f},{r['systMin']:.1f},{r['systMax']:.1f},"
                f"{r['cnt']:.1f},{r['cntLo']:.1f},{r['cntHi']:.1f},{r['cntSig'][0]:.1f},{r['cntSig'][1]:.1f},{r['simReach']:.1f},{r['ll230']:.1f},{r['ll240']:.1f}")
        fo.write(line + "\n")
        print(line)

# ---- figures ----
n = len(SLICES)
fig, axs = plt.subplots(3, 4, figsize=(13, 8.5))
ctr = 0.5 * (edges[1:] + edges[:-1])
for ax, r in zip(axs.flat, res):
    ll, nd, pb, p240, p230 = curves[r["lo"]]
    N = nd.sum()
    ax.errorbar(ctr, nd, yerr=np.sqrt(nd), fmt="ko", ms=2.5, lw=0.8, label="datos L1")
    ax.step(ctr, p240 * N, where="mid", color="C1", label="sim 240")
    ax.step(ctr, p230 * N, where="mid", color="C2", ls="--", label="sim 230")
    ax.step(ctr, pb * N, where="mid", color="C0", label=f"sim mejor ({r['best']:.1f})")
    ax.set_title(f"E$_x$ ∈ [{r['lo']:.1f}, {r['lo'] + 1:.1f}) MeV  N={r['N']}", fontsize=8.5)
    ax.set_xlim(XLO, XHI)
    ax.tick_params(labelsize=7)
    ax.legend(fontsize=6)
for ax in axs.flat[len(res):]:
    ax.axis("off")
for ax in axs[-1]:
    ax.set_xlabel("rp.x [mm]")
fig.tight_layout()
fig.savefig(os.path.join(ODIR, "rpcut_slices.png"), dpi=120)
plt.close(fig)

fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
for i, r in enumerate(res):
    if r["simReach"] < 230:
        continue
    axs[0].plot(XC, curves[r["lo"]][0], label=f"[{r['lo']:.1f},{r['lo'] + 1:.1f})", color=f"C{i % 10}")
axs[0].axhline(1, color="k", lw=0.7, ls=":")
axs[0].set_ylim(0, 15)
axs[0].set_xlabel("corte rp.x$_c$ [mm]")
axs[0].set_ylabel("Δ(−2 ln L)")
axs[0].legend(fontsize=7, title="E$_x$ [MeV]", title_fontsize=7)
good = [r for r in res if r["simReach"] >= 230]
x = np.array([r["lo"] + 0.5 for r in good])
y = np.array([r["best"] for r in good])
el = y - np.array([r["lo1"] for r in good])
eh = np.array([r["hi1"] for r in good]) - y
sat = np.array([r["hi1"] >= XC[-1] for r in good])  # sims only exist up to 240: only a lower limit there
axs[1].errorbar(x[~sat], y[~sat], yerr=[el[~sat], eh[~sat]], fmt="o", color="C0", capsize=3,
                label="ajuste de forma (1σ estad.)")
axs[1].errorbar(x[sat], y[sat] - el[sat], yerr=2.5, lolims=True, fmt="o", color="C0", mfc="white", capsize=3,
                label="ajuste de forma: solo límite inferior (sim hasta 240)")
for xi, r in zip(x, good):
    axs[1].plot([xi, xi], [r["systMin"], r["systMax"]], color="C0", lw=6, alpha=0.25)
cx = np.array([r["cnt"] for r in good])
clo = np.array([r["cntLo"] for r in good])
chi = np.array([r["cntHi"] for r in good])
mm = np.isfinite(cx)
axs[1].errorbar(x[mm] + 0.15, cx[mm], yerr=[np.nan_to_num(cx[mm] - clo[mm]), np.nan_to_num(chi[mm] - cx[mm], nan=5)],
                fmt="s", color="C3", capsize=3, label=f"conteo N(rp>{XTAIL:.0f})/N")
axs[1].axhline(240, color="C1", ls="--", lw=1, label="240 mm (sim, Ex > 0)")
axs[1].axhline(230, color="C2", ls="--", lw=1, label="230 mm (sim, g.s.)")
axs[1].set_xlabel("E$_x$ [MeV] (centro de la franja)")
axs[1].set_ylabel("rp.x$_c$ [mm]")
axs[1].set_ylim(205, 248)
axs[1].legend(fontsize=6.5, loc="lower right")
fig.tight_layout()
fig.savefig(os.path.join(ODIR, "rpcut_scan.png"), dpi=120)
plt.close(fig)

import json
json.dump(res, open(os.path.join(ODIR, "rpcut_slices.json"), "w"), indent=1, default=float)
