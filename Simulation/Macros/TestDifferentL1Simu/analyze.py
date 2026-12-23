#!/usr/bin/env python3
# Analysis of the L1 simulation variants (TestDifferentL1Simu).
# Reads Outputs/variants/v_<variant>_Ex_<ex>.root and the original baseline Outputs/7Li/*_L1.root,
# writes Outputs/analysis/summary.csv/.json and the figures Outputs/analysis/*.png
import json
import math
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError

HERE = os.path.dirname(os.path.abspath(__file__))
VDIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "Outputs/variants")
ODIR = os.path.join(HERE, "Outputs/analysis")
os.makedirs(ODIR, exist_ok=True)

STATES = {
    "g0": dict(ex="0.", exf="0.000", exval=0.0, rng=(7.0, 15.5), label="g0 (g.s., XS ADWA)"),
    "v0": dict(ex="2.255", exf="2.255", exval=2.255, rng=(16.0, 22.5), label="v0 (2.255 MeV, isotropic)"),
}
VARIANTS = [
    ("baseline", "Base (código con interruptores, todo apagado)"),
    ("portions", "1 · Porciones repartidas en el paso"),
    ("heavyE", "2 · Pesado con T4Lab"),
    ("beamEmean", "3 · Ex con E del haz media"),
    ("phiFix", "4 · Corte en φ con la φ real"),
    ("polyaSeed", "5 · Semilla de la Polya"),
    ("getTrigger", "6 · Trigger con amplitud GET"),
    ("voxThr", "7a · Umbral 60 por vóxel"),
    ("getReadout", "7b · Lectura GET (1 vóxel/pad)"),
    ("noise", "8 · Ruido + ganancia pad a pad"),
    ("rangeStrag", "9a · Straggling en alcance"),
    ("rpReco", "9b · RP reconstruido"),
    ("thetaFit", "10 · θ ajustado + dispersión múltiple"),
    ("pidRawTL1D", "11a · RawTL visible, corte 1D"),
    ("pidRawTL2D", "11b · Corte 2D (RawTL, Qtot)"),
    ("pidTLvis", "11c · Cortes TLvis por |ε|"),
    ("diffT", "Extra · Difusión σ²=0.006·d"),
    ("rpx240", "Extra · rp.x < 240 mm (g0)"),
    ("beamCharge", "Extra · Carga del haz en el trigger"),
    ("all", "Todos los cambios físicos"),
]
LABEL = dict(VARIANTS)


def vfile(v, st):
    ex = STATES[st]['ex'].rstrip('.')
    return os.path.join(VDIR, f"v_{v}_Ex_{ex}.root")


def origfile(st):
    return os.path.join(HERE, f"Outputs/7Li/2H_1H_TRIUMF_Eex_{STATES[st]['exf']}_nPS_0_pPS_0_L1.root")


def eff_hists(fname):
    f = ROOT.TFile.Open(fname)
    if not f or f.IsZombie():
        return None
    e = f.Get("effCM")
    p = e.GetPassedHistogram()
    t = e.GetTotalHistogram()
    x = np.array([p.GetBinCenter(i) for i in range(1, p.GetNbinsX() + 1)])
    w = np.array([p.GetBinWidth(i) for i in range(1, p.GetNbinsX() + 1)])
    npass = np.array([p.GetBinContent(i) for i in range(1, p.GetNbinsX() + 1)])
    ntot = np.array([t.GetBinContent(i) for i in range(1, t.GetNbinsX() + 1)])
    f.Close()
    return x, w, npass, ntot


def integ(h, rng):
    x, w, npass, ntot = h
    m = (x >= rng[0]) & (x <= rng[1])
    P, T = npass[m].sum(), ntot[m].sum()
    e = P / T
    return e, math.sqrt(e * (1 - e) / T)


def read_tree(fname, cols):
    df = ROOT.RDataFrame("SimulationTTree", fname)
    have = [c for c in cols if df.HasColumn(c)]
    return {k: np.asarray(v) for k, v in df.AsNumpy(have).items()}


def fit_peak(ex, center):
    ex = ex[np.isfinite(ex)]
    h = ROOT.TH1D("hfit", "", 300, center - 1.5, center + 1.5)
    for v in ex:
        h.Fill(v)
    mu, sg = h.GetMean(), h.GetRMS()
    res = None
    for _ in range(3):
        r = h.Fit("gaus", "QNS", "", mu - 1.5 * sg, mu + 1.5 * sg)
        if int(r) != 0:
            break
        mu, sg = r.Parameter(1), abs(r.Parameter(2))
        res = (mu, r.ParError(1), sg, r.ParError(2))
    h.Delete()
    return res


def hist_of(fname, name):
    f = ROOT.TFile.Open(fname)
    h = f.Get(name)
    if not h:
        f.Close()
        return None
    h = h.Clone()
    h.SetDirectory(0)
    f.Close()
    return h


summary = {}
effcurves = {}
trees = {}
for st, S in STATES.items():
    summary[st] = {}
    effcurves[st] = {}
    trees[st] = {}
    refs = [("original", origfile(st))] + [(v, vfile(v, st)) for v, _ in VARIANTS]
    for v, fn in refs:
        if not os.path.exists(fn):
            continue
        h = eff_hists(fn)
        if h is None:
            continue
        effcurves[st][v] = h
        e, de = integ(h, S["rng"])
        efull, defull = integ(h, (0, 180))  # full range
        t = read_tree(fn, ["Eex", "theta3Lab", "theta3LabTrue", "vertexX", "rpXrec", "nPads", "TL", "RawTL",
                           "Qtot", "RawTLvis", "TLvis", "eps", "theta3CMBefore"])
        trees[st][v] = t
        pk = fit_peak(t["Eex"], S["exval"])
        hf = hist_of(fn, "hFlow")
        flow = [hf.GetBinContent(i) for i in range(1, 10)] if hf else None
        summary[st][v] = dict(eff=e, deff=de, efffull=efull, defffull=defull, nacc=int(len(t["Eex"])),
                              ngen=float(h[3].sum()), mu=pk[0] if pk else None, dmu=pk[1] if pk else None,
                              sigma=pk[2] if pk else None, dsigma=pk[3] if pk else None, flow=flow)

    base = summary[st].get("baseline")
    for v, d in summary[st].items():
        if base:
            r = d["eff"] / base["eff"]
            d["ratio"] = r
            d["dratio"] = r * math.sqrt((d["deff"] / d["eff"]) ** 2 + (base["deff"] / base["eff"]) ** 2)
            if d["sigma"] and base["sigma"]:
                d["sratio"] = d["sigma"] / base["sigma"]

# ---- extra diagnostics ----
diag = {}
for st in STATES:
    diag[st] = {}
    T = trees[st]
    for v in T:
        t = T[v]
        dd = {}
        if "theta3LabTrue" in t and len(t["theta3LabTrue"]):
            res = t["theta3Lab"] - t["theta3LabTrue"]
            res = res[np.isfinite(res)]
            dd["thetaRes_rms"] = float(np.std(res))
            q = np.percentile(res, [16, 84])
            dd["thetaRes_sig68"] = float((q[1] - q[0]) / 2)
            dd["thetaRes_mean"] = float(np.mean(res))
        if "rpXrec" in t and len(t["rpXrec"]):
            res = t["rpXrec"] - t["vertexX"]
            q = np.percentile(res, [16, 50, 84])
            dd["rpx_sig68"] = float((q[2] - q[0]) / 2)
            dd["rpx_median"] = float(q[1])
        if "nPads" in t:
            dd["nPads_mean"] = float(np.mean(t["nPads"]))
        diag[st][v] = dd
    # sFirst from the histograms
    for v in ("pidRawTL1D", "pidRawTL2D", "pidTLvis"):
        fn = vfile(v, st)
        if not os.path.exists(fn):
            continue
        hs = hist_of(fn, "hSFirst")
        if hs:
            p = hs.ProjectionY("ps", 1, 4)
            diag[st].setdefault(v, {})["sFirst_eps20"] = (p.GetMean(), p.GetRMS(), p.GetEntries())
            p2 = hs.ProjectionY("ps2", 5, 18)
            diag[st][v]["sFirst_epsgt20"] = (p2.GetMean(), p2.GetRMS(), p2.GetEntries())
    # kCalib from the log of a variant
for st in STATES:
    for v in ("getReadout", "pidRawTL2D"):
        lg = os.path.join(VDIR, f"v_{v}_Ex_{STATES[st]['ex']}_part1.log")
        if os.path.exists(lg):
            for line in open(lg, errors="ignore"):
                if "kCalib =" in line:
                    diag.setdefault("kCalib", line.strip().replace("\x1b[1m", "").replace("\x1b[33m", "").replace("\x1b[0m", ""))

json.dump(dict(summary=summary, diag=diag), open(os.path.join(ODIR, "summary.json"), "w"), indent=1, default=float)

with open(os.path.join(ODIR, "summary.csv"), "w") as fo:
    fo.write("state,variant,eff_range,deff,ratio,dratio,eff_full,mu_keV,sigma_keV,nacc\n")
    for st in STATES:
        for v, d in summary[st].items():
            fo.write(f"{st},{v},{d['eff']:.5f},{d['deff']:.5f},{d.get('ratio', float('nan')):.4f},"
                     f"{d.get('dratio', float('nan')):.4f},{d['efffull']:.5f},"
                     f"{(d['mu'] or float('nan')) * 1e3:.1f},{(d['sigma'] or float('nan')) * 1e3:.1f},{d['nacc']}\n")

# ================= FIGURES =================
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3})
COL = plt.rcParams["axes.prop_cycle"].by_key()["color"] + ["#444444", "#aa3377", "#228833", "#ccbb44"]
GROUPS = [
    ("Depósito de carga y trigger", ["portions", "heavyE", "polyaSeed", "getTrigger", "noise", "beamCharge", "diffT"]),
    ("Cluster, TL y vértice", ["voxThr", "getReadout", "rangeStrag", "rpReco", "thetaFit"]),
    ("Cortes", ["phiFix", "rpx240", "pidRawTL1D", "pidRawTL2D", "pidTLvis", "beamEmean"]),
    ("Todo junto", ["all"]),
]


def ratio_curve(st, v, rebin=2):
    x, w, p, t = effcurves[st][v]
    xb, wb, pb, tb = effcurves[st]["baseline"]
    n = len(x) // rebin * rebin
    X = x[:n].reshape(-1, rebin).mean(1)
    P = p[:n].reshape(-1, rebin).sum(1)
    Tt = t[:n].reshape(-1, rebin).sum(1)
    Pb = pb[:n].reshape(-1, rebin).sum(1)
    Tb = tb[:n].reshape(-1, rebin).sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        e = P / Tt
        eb = Pb / Tb
        r = e / eb
        dr = r * np.sqrt((1 - e) / np.maximum(P, 1) + (1 - eb) / np.maximum(Pb, 1))
    m = (P > 20) & (Pb > 20)
    return X[m], r[m], dr[m]


for st, S in STATES.items():
    if "baseline" not in effcurves[st]:
        continue
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
    for ax, (title, vs) in zip(axs.flat, GROUPS):
        for i, v in enumerate(vs):
            if v not in effcurves[st]:
                continue
            X, r, dr = ratio_curve(st, v)
            ax.errorbar(X + (i - len(vs) / 2) * 0.15, r, yerr=dr, fmt="o-", ms=2.5, lw=1, color=COL[i % len(COL)],
                        label=LABEL[v])
        ax.axhline(1, color="k", lw=0.8)
        ax.axvspan(*S["rng"], color="0.85", alpha=0.5, zorder=0)
        ax.set_title(title)
        ax.set_ylabel("ε(θ$_{CM}$) / ε$_{base}$(θ$_{CM}$)")
        ax.legend(fontsize=7, loc="best")
    for ax in axs[1]:
        ax.set_xlabel("θ$_{CM}$ [°]")
    fig.suptitle(f"{S['label']}: eficiencia de cada variante relativa a la base (zona gris: rango usado en Ang)")
    fig.tight_layout()
    fig.savefig(os.path.join(ODIR, f"eff_ratio_{st}.png"), dpi=130)
    plt.close(fig)

    # absolute efficiency
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for i, v in enumerate(["original", "baseline", "all"]):
        if v not in effcurves[st]:
            continue
        x, w, p, t = effcurves[st][v]
        with np.errstate(divide="ignore", invalid="ignore"):
            e = p / t
        m = t > 0
        lab = {"original": "do_simuL1.cxx original (8·10⁶)", "baseline": "Base, código con interruptores",
               "all": LABEL["all"]}[v]
        ax.step(x[m], e[m], where="mid", label=lab, color=COL[i])
    ax.axvspan(*S["rng"], color="0.85", alpha=0.5, zorder=0)
    ax.set_xlabel("θ$_{CM}$ [°]")
    ax.set_ylabel("ε")
    ax.set_title(S["label"])
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(ODIR, f"eff_abs_{st}.png"), dpi=130)
    plt.close(fig)

    # Ex spectra
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for i, v in enumerate(["baseline", "beamEmean", "rangeStrag", "rpReco", "thetaFit", "getReadout", "all"]):
        if v not in trees[st]:
            continue
        ex = trees[st][v]["Eex"]
        ax.hist(ex, bins=np.linspace(S["exval"] - 1, S["exval"] + 1, 101), histtype="step", density=True,
                color=COL[i], label=f"{LABEL[v]}  σ={summary[st][v]['sigma'] * 1e3:.0f} keV" if summary[st][v]["sigma"] else LABEL[v])
    ax.set_xlabel("E$_x$ [MeV]")
    ax.set_ylabel("normalizado")
    ax.set_title(S["label"])
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(ODIR, f"ex_{st}.png"), dpi=130)
    plt.close(fig)

# bar chart of integrated ratios
fig, ax = plt.subplots(figsize=(11, 4.6))
vs = [v for v, _ in VARIANTS if v != "baseline"]
for k, st in enumerate(STATES):
    xs, ys, es = [], [], []
    for i, v in enumerate(vs):
        d = summary[st].get(v)
        if d and "ratio" in d and np.isfinite(d["ratio"]) and np.isfinite(d["dratio"]):
            xs.append(i + (k - 0.5) * 0.36)
            ys.append((d["ratio"] - 1) * 100)
            es.append(d["dratio"] * 100)
    if xs:
        ax.bar(xs, ys, width=0.36, yerr=es, label=STATES[st]["label"], color=COL[k], capsize=2)
ax.axhline(0, color="k", lw=0.8)
ax.set_xticks(range(len(vs)))
ax.set_xticklabels([LABEL[v] for v in vs], rotation=40, ha="right", fontsize=7.5)
ax.set_ylabel("Δε / ε$_{base}$ [%] (rango de Ang)")
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(ODIR, "bar_eff.png"), dpi=130)
plt.close(fig)

# resolution bar
fig, ax = plt.subplots(figsize=(11, 4.2))
for k, st in enumerate(STATES):
    xs, ys = [], []
    for i, v in enumerate(vs):
        d = summary[st].get(v)
        if d and d.get("sigma"):
            xs.append(i + (k - 0.5) * 0.36)
            ys.append(d["sigma"] * 1e3)
    ax.bar(xs, ys, width=0.36, label=STATES[st]["label"], color=COL[k])
    b = summary[st].get("baseline")
    if b and b["sigma"]:
        ax.axhline(b["sigma"] * 1e3, color=COL[k], ls="--", lw=1)
ax.set_xticks(range(len(vs)))
ax.set_xticklabels([LABEL[v] for v in vs], rotation=40, ha="right", fontsize=7.5)
ax.set_ylabel("σ(E$_x$) [keV]")
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(ODIR, "bar_sigma.png"), dpi=130)
plt.close(fig)

# nPads distributions
for st in STATES:
    fig, ax = plt.subplots(figsize=(7, 4))
    for i, v in enumerate(["baseline", "heavyE", "getTrigger", "noise", "beamCharge", "diffT", "portions"]):
        fn = vfile(v, st)
        if not os.path.exists(fn):
            continue
        h = hist_of(fn, "hPads")
        if not h:
            continue
        x = np.array([h.GetBinCenter(j) for j in range(1, h.GetNbinsX() + 1)])
        y = np.array([h.GetBinContent(j) for j in range(1, h.GetNbinsX() + 1)])
        ax.step(x, y / y.sum(), where="mid", label=LABEL[v], color=COL[i])
    ax.axvline(9.5, color="k", ls="--", lw=0.8)
    ax.set_xlabel("pads encendidos fuera de la zona de exclusión")
    ax.set_ylabel("fracción")
    ax.set_title(STATES[st]["label"] + " (antes del corte en pads)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(ODIR, f"npads_{st}.png"), dpi=130)
    plt.close(fig)

# PID planes
cf = ROOT.TFile.Open(os.path.join(HERE, "../../../PostAnalysis/Cuts/pid_p_l1_7Li.root"))
cut = cf.Get("CUTG")
cx = np.array([cut.GetX()[i] for i in range(cut.GetN())])
cy = np.array([cut.GetY()[i] for i in range(cut.GetN())])
tlcuts = []
for i in range(4):
    f = ROOT.TFile.Open(os.path.join(HERE, f"../../../Macros/Charge Profile/Cuts/TLvis/tlvis_p_eps{i}.root"))
    c = f.Get("CUTG")
    tlcuts.append((np.array([c.GetX()[j] for j in range(c.GetN())]), np.array([c.GetY()[j] for j in range(c.GetN())])))
for st in STATES:
    fn = vfile("pidRawTL2D", st)
    fn2 = vfile("pidTLvis", st)
    if not (os.path.exists(fn) and os.path.exists(fn2)):
        continue
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, f_, hn, cuts_, xl in ((axs[0], fn, "hPIDraw", [(cx, cy)], "RawTL$_{vis}$ [pads]"),
                                  (axs[1], fn2, "hPIDvis", tlcuts, "TL$_{vis}$ [mm]")):
        h = hist_of(f_, hn)
        nx, ny = h.GetNbinsX(), h.GetNbinsY()
        z = np.array([[h.GetBinContent(i, j) for i in range(1, nx + 1)] for j in range(1, ny + 1)])
        ext = [h.GetXaxis().GetXmin(), h.GetXaxis().GetXmax(), h.GetYaxis().GetXmin(), h.GetYaxis().GetXmax()]
        ax.imshow(np.where(z > 0, z, np.nan), origin="lower", extent=ext, aspect="auto", cmap="viridis")
        for k, (a, b) in enumerate(cuts_):
            ax.plot(a, b, "r-" if len(cuts_) == 1 else "-", lw=1.2, color=None if len(cuts_) == 1 else COL[k + 3],
                    label=None if len(cuts_) == 1 else f"|ε| {[0, 20, 40, 50, 60][k]}–{[0, 20, 40, 50, 60][k + 1]}°")
        ax.set_xlabel(xl)
        ax.set_ylabel("Q$_{tot}$ [u. calibradas]")
        ax.set_ylim(0, 1.6e5)
        if len(cuts_) > 1:
            ax.legend(fontsize=7)
    axs[0].set_title("Simulación (todos los que llegan al corte) + corte oficial")
    axs[1].set_title("Simulación + cortes TL$_{vis}$ por |ε|")
    fig.suptitle(STATES[st]["label"])
    fig.tight_layout()
    fig.savefig(os.path.join(ODIR, f"pid_{st}.png"), dpi=130)
    plt.close(fig)

# theta and rp.x residuals
for st in STATES:
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.8))
    for i, v in enumerate(["baseline", "thetaFit", "rpReco", "all"]):
        t = trees[st].get(v)
        if t is None:
            continue
        r = t["theta3Lab"] - t["theta3LabTrue"]
        axs[0].hist(r[np.isfinite(r)], bins=np.linspace(-12, 12, 121), histtype="step", density=True, color=COL[i],
                    label=LABEL[v])
        if "rpXrec" in t:
            axs[1].hist(t["rpXrec"] - t["vertexX"], bins=np.linspace(-15, 15, 121), histtype="step", density=True,
                        color=COL[i], label=LABEL[v])
    axs[0].set_xlabel("θ$_{rec}$ − θ$_{verdadero}$ [°]")
    axs[1].set_xlabel("RP.x$_{rec}$ − RP.x$_{verdadero}$ [mm]")
    for ax in axs:
        ax.legend(fontsize=7)
    fig.suptitle(STATES[st]["label"])
    fig.tight_layout()
    fig.savefig(os.path.join(ODIR, f"residuals_{st}.png"), dpi=130)
    plt.close(fig)

print(json.dumps({st: {v: (round(d["eff"], 5), round(d.get("ratio", float("nan")), 4),
                           round((d["sigma"] or 0) * 1e3, 1)) for v, d in summary[st].items()} for st in STATES},
                 indent=0))
print(json.dumps(diag, indent=0, default=float)[:3000])
