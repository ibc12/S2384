#!/usr/bin/env python3
# Diagnostics of the <nPads> data/sim mismatch outside the fit ranges ((d,d) L1, 7Li).
# Inputs: data_dd_L1.npz (extract_data.py) and sim_dd_L1.npz (original do_simuL1 production)
import os, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
H = os.path.dirname(os.path.abspath(__file__))
SIMF = "/media/data/S2384/Simulation/Outputs/7Li/2H_2H_TRIUMF_Eex_0.000_nPS_0_pPS_0_L1.root"
if not os.path.exists(os.path.join(H, "sim_dd_L1.npz")):
    s = {k: np.asarray(v, float) for k, v in ROOT.RDataFrame("SimulationTTree", SIMF).AsNumpy().items()}
    np.savez(os.path.join(H, "sim_dd_L1.npz"), **s)
d = dict(np.load(os.path.join(H, "data_dd_L1.npz"))); s = dict(np.load(os.path.join(H, "sim_dd_L1.npz")))
d["Lxy"] = np.hypot(2 * d["lastX"] - d["rpx"], 2 * d["lastY"] - d["rpy"])
s["Lxy"] = np.hypot(s["LastPosX"] - s["vertexX"], s["LastPosY"] - s["vertexY"])
D = dict(n=d["nAll"], th=d["th"], TL=d["TL"], ex=d["Exf"], z=d["zD"])
S = dict(n=s["nPads"], th=s["theta3Lab"], TL=s["TL"], ex=s["Eex"], z=s["LastPosZ"])
# z window of the simulation (tpc.Z() = 235 mm, rp at 110 mm, 3 sigma margins ~4.4 / 4.9 mm)
ZLO, ZHI = 4.5, 230.0
zacc = (D["z"] > ZLO) & (D["z"] < ZHI)
exd, exs = np.abs(D["ex"]) < 0.5, np.abs(S["ex"]) < 0.5
out = open(os.path.join(H, "diag_nPads_summary.txt"), "w")
def P(*a):
    print(*a); print(*a, file=out)

def prof(x, y, edges, trunc):
    c, mu, er = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        yy = y[(x >= lo) & (x < hi)]
        if trunc: yy = yy[(yy >= 8) & (yy <= 100)]
        if len(yy) < 15: continue
        c.append(0.5 * (lo + hi)); mu.append(yy.mean()); er.append(yy.std() / np.sqrt(len(yy)))
    return np.array(c), np.array(mu), np.array(er)

def frac100(x, y, edges):
    c, f = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        yy = y[(x >= lo) & (x < hi)]
        if len(yy) < 15: continue
        c.append(0.5 * (lo + hi)); f.append((yy > 100).mean())
    return np.array(c), np.array(f)

eth, etl = np.arange(66, 90, 1.0), np.arange(10, 181, 5.0)
# ---------- Fig 1: truncation of the profile ----------
fig, ax = plt.subplots(2, 2, figsize=(12, 8))
for c, (k, e, lab) in enumerate((("th", eth, "θ$_{lab}$ [°]"), ("TL", etl, "TL [mm]"))):
    for X, col, nm in ((D, "k", "datos"), (S, "C0", "sim original")):
        for tr, ls, mk in ((True, "--", "s"), (False, "-", "o")):
            p = prof(X[k], X["n"], e, tr)
            ax[0, c].errorbar(*p, fmt=mk + ls, ms=3, color=col, mfc="none" if tr else col,
                              label=f"{nm} {'8≤n≤100 (como compare_npads)' if tr else 'sin corte'}")
        ax[1, c].plot(*frac100(X[k], X["n"], e), "o-", ms=3, color=col, label=nm)
    ax[0, c].axvspan(*((76, 84) if k == "th" else (10, 120)), color="0.9", zorder=0)
    ax[0, c].set_ylabel("⟨nPads⟩ fuera EZ"); ax[1, c].set_ylabel("fracción con nPads > 100")
    ax[1, c].set_xlabel(lab); ax[0, c].legend(fontsize=7)
fig.suptitle("(d,d) L1: el corte nPads≤100 del perfil elimina 30–90 % de los sucesos fuera del rango de ajuste")
fig.tight_layout(); fig.savefig(os.path.join(H, "fig1_profile_truncation.png"), dpi=120)

# ---------- Fig 2: z acceptance ----------
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
ez = np.arange(-15, 265, 5)
for X, col, nm in ((D, "k", "datos zDrift (rp→110 mm)"), (S, "C0", "sim LastPosZ")):
    m = X["TL"] > 120
    ax[0].hist(X["z"][m], ez, histtype="step", color=col, density=True, label=nm + " (TL>120)")
ax[0].axvline(0, color="C0", ls=":"); ax[0].axvline(235, color="C0", ls=":", label="sim: plano pads / cátodo (tpc.Z=235)")
ax[0].axvspan(ZHI, 260, color="C3", alpha=.1); ax[0].axvspan(-15, ZLO, color="C3", alpha=.1)
ax[0].set_xlabel("z final traza [mm]"); ax[0].legend(fontsize=7)
ax[1].hist2d(D["TL"], D["z"], bins=[np.arange(0, 181, 4), ez], cmin=1, cmap="viridis")
ax[1].axhline(ZHI, color="r", ls="--"); ax[1].axhline(ZLO, color="r", ls="--")
ax[1].set_xlabel("TL [mm]"); ax[1].set_ylabel("zDrift datos [mm]"); ax[1].set_title("datos")
ax[2].hist2d(S["TL"], S["z"], bins=[np.arange(0, 181, 4), ez], cmin=1, cmap="viridis")
ax[2].axhline(ZHI, color="r", ls="--"); ax[2].axhline(ZLO, color="r", ls="--")
ax[2].set_xlabel("TL [mm]"); ax[2].set_ylabel("LastPosZ sim [mm]"); ax[2].set_title("sim")
fig.tight_layout(); fig.savefig(os.path.join(H, "fig2_z_acceptance.png"), dpi=120)

# ---------- Fig 3: corrected comparison ----------
fig, ax = plt.subplots(2, 2, figsize=(12, 8))
sets = [(D, None, "k", "datos (todo)"), (D, zacc, "C3", "datos, z en ventana sim"),
        (D, zacc & exd, "C1", "datos, z ventana sim + |Ex|<0.5"), (S, None, "C0", "sim"), (S, exs, "C2", "sim |Ex|<0.5")]
for r, tr in enumerate((False, True)):
    for c, (k, e, lab) in enumerate((("th", eth, "θ$_{lab}$ [°]"), ("TL", etl, "TL [mm]"))):
        for X, m, col, nm in sets:
            mm = np.ones(len(X["n"]), bool) if m is None else m
            ax[r, c].errorbar(*prof(X[k][mm], X["n"][mm], e, tr), fmt="o-", ms=3, color=col, label=nm, mfc="none")
        ax[r, c].axvspan(*((76, 84) if k == "th" else (10, 120)), color="0.9", zorder=0)
        ax[r, c].set_xlabel(lab); ax[r, c].set_ylabel("⟨nPads⟩ " + ("8≤n≤100" if tr else "sin corte"))
        ax[r, c].legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(H, "fig3_corrected_profiles.png"), dpi=120)

# ---------- Fig 4: low theta events ----------
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
ax[0].hist2d(D["th"], D["TL"], bins=[np.arange(60, 92, 0.5), np.arange(0, 181, 4)], cmin=1, norm=matplotlib.colors.LogNorm())
ax[0].set_title("datos"); ax[0].set_xlabel("θ$_{lab}$"); ax[0].set_ylabel("TL [mm]")
ax[1].hist2d(S["th"], S["TL"], bins=[np.arange(60, 92, 0.5), np.arange(0, 181, 4)], cmin=1, norm=matplotlib.colors.LogNorm())
ax[1].set_title("sim"); ax[1].set_xlabel("θ$_{lab}$")
for X, col, nm in ((D, "k", "datos"), (S, "C0", "sim")):
    h, _ = np.histogram(X["th"], np.arange(60, 92, 1)); ax[2].step(np.arange(60, 91, 1), h / h.sum(), where="post", color=col, label=nm)
ax[2].set_yscale("log"); ax[2].set_xlabel("θ$_{lab}$"); ax[2].set_ylabel("fracción"); ax[2].legend()
fig.tight_layout(); fig.savefig(os.path.join(H, "fig4_lowtheta_kinematics.png"), dpi=120)

# ---------- Numbers ----------
P("N L1 data =", len(D["n"]), " N sim =", len(S["n"]))
P("\n[theta] bin: data N, mean(all), mean(8-100), f>100, <TL>, med Ex, f|Ex|>0.5 || sim same || data z-acc&|Ex|<.5 mean(all), mean(8-100) || sim |Ex|<.5")
for lo in range(66, 86, 2):
    a = (D["th"] >= lo) & (D["th"] < lo + 2); b = (S["th"] >= lo) & (S["th"] < lo + 2)
    def st(X, m):
        y = X["n"][m]
        if len(y) < 5: return "   -"
        t = y[(y >= 8) & (y <= 100)]
        return "%6d %6.1f %6.1f %4.2f %6.1f %5.2f %4.2f" % (len(y), y.mean(), t.mean(), (y > 100).mean(), X["TL"][m].mean(), np.median(X["ex"][m]), (np.abs(X["ex"][m]) > .5).mean())
    def st2(X, m):
        y = X["n"][m]
        if len(y) < 5: return "  -"
        t = y[(y >= 8) & (y <= 100)]; return "%5d %6.1f %6.1f" % (len(y), y.mean(), t.mean())
    P("%2d-%2d | %s || %s || %s || %s" % (lo, lo + 2, st(D, a), st(S, b), st2(D, a & zacc & exd), st2(S, b & exs)))
P("\n[TL] bin: data N, mean(all), mean(8-100), f>100, f(z>230), f(z<4.5) || sim N, mean(all), mean(8-100), f>100 || data z-acc: N mean(all) mean(8-100)")
for lo in range(80, 175, 10):
    a = (D["TL"] >= lo) & (D["TL"] < lo + 10); b = (S["TL"] >= lo) & (S["TL"] < lo + 10)
    y, ys, yz = D["n"][a], S["n"][b], D["n"][a & zacc]
    tr = lambda v: v[(v >= 8) & (v <= 100)].mean() if ((v >= 8) & (v <= 100)).sum() > 5 else np.nan
    P("%3d-%3d | %5d %6.1f %6.1f %4.2f %4.2f %4.2f || %6d %6.1f %6.1f %4.2f || %5d %6.1f %6.1f" % (
        lo, lo + 10, len(y), y.mean(), tr(y), (y > 100).mean(), (D["z"][a] > ZHI).mean(), (D["z"][a] < ZLO).mean(),
        len(ys), ys.mean() if len(ys) else np.nan, tr(ys), (ys > 100).mean() if len(ys) else np.nan, len(yz), yz.mean() if len(yz) else np.nan, tr(yz)))
P("\nData fraction outside sim z window: z>%.0f: %.4f, z<%.1f: %.4f (total %.4f)" % (ZHI, (D["z"] > ZHI).mean(), ZLO, (D["z"] < ZLO).mean(), 1 - zacc.mean()))
P("Data zDrift range (1-99%%): %s ; sim LastPosZ: %s" % (np.percentile(D["z"], [0, 1, 99, 100]).round(1), np.percentile(S["z"], [0, 1, 99, 100]).round(1)))
P("Fraction of data outside sim z window per theta_lab bin:")
for lo in range(72, 86, 1):
    a = (D["th"] >= lo) & (D["th"] < lo + 1)
    if a.sum() > 20: P("   %d-%d N=%5d f_out=%.3f" % (lo, lo + 1, a.sum(), 1 - zacc[a].mean()))
P("In fit ranges: theta 76-84 f_out=%.4f, TL 10-120 f_out=%.4f" % (1 - zacc[(D['th'] > 76) & (D['th'] < 84)].mean(), 1 - zacc[(D['TL'] > 10) & (D['TL'] < 120)].mean()))
# composition
P("\nComposition (means): data nLight %.1f nHeavy %.1f nBeam %.2f nOther %.2f | sim nLight %.1f nHeavy %.1f" % (
    d["nLight"].mean(), d["nHeavy"].mean(), d["nBeam"].mean(), d["nOther"].mean(), s["nPadsLight"].mean(), s["nPadsHeavy"].mean()))
P("data: voxels/pad max (light) =", d["lMaxVoxPerPad"].max(), "; <saturated voxels out EZ> = %.2f; <nGET unique pads incl. noise> - <nAll> = %.2f; <nClusters> = %.2f" % (
    d["nSat"].mean(), (d["nGET"] - d["nAll"]).mean(), d["nClusters"].mean()))
P("Pads per XY length (Lxy bins, mm): data nLight vs sim nPadsLight")
for lo in range(20, 130, 20):
    a = (d["Lxy"] >= lo) & (d["Lxy"] < lo + 20); b = (s["Lxy"] >= lo) & (s["Lxy"] < lo + 20)
    P("   Lxy %3d-%3d: data %.1f  sim %.1f" % (lo, lo + 20, d["nLight"][a].mean(), s["nPadsLight"][b].mean()))
out.close()
