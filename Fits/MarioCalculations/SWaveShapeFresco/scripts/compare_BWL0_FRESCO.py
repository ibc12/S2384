#!/usr/bin/env python3
"""
Compara la forma de onda s de FRESCO (runs/<tag>_e9/sigbu_e.out: bines de 50 keV en Erel = [0, 9] MeV,
hasta el limite cinematico Erel ~ 9.07 MeV) con la
Breit-Wigner con penetrabilidad l=0 de Physics-Classes/src/FitModel.cxx (InitLambda, sin gaussiana):
Gamma(Ex) = Gamma0 sqrt((Ex-Sn)/(Er-Sn)), BW = Gamma/2pi / ((Ex-Er)^2 + Gamma^2/4).
Ambas normalizadas a area 1 en Ex = Sn + [0, 9] MeV.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize, minimize_scalar

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SN = 2.03262
TAGS = {"a-10.31": -10.31, "a-5.38": -5.38, "a-3.23": -3.23, "a-1.90": -1.90}
GSCAN = [0.5, 1.0, 2.0, 4.0]
# Valores iniciales de Fits/7Li_dp/Fit_lDependent.cxx para los BWL l=0
REFS = {"v1": (2.85, 0.5), "v4": (4.6, 0.65)}


def bwl0(ex, er, g0):
    ed, err = ex - SN, er - SN
    G = np.where((ed > 0) & (err > 1e-6), g0 * np.sqrt(np.clip(ed, 0, None) / max(err, 1e-6)), 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        y = G / (2 * np.pi) / ((ex - er) ** 2 + G ** 2 / 4)
    return np.nan_to_num(y)


def norm(x, y):
    a = np.trapz(y, x)
    return y / a if a > 0 else y * 0


def main():
    lines = ["# BW l=0 (FitModel.cxx) vs forma s de FRESCO, area 1 en Ex = Sn + [0, 9] MeV",
             "# tag  | Gamma0 fijo: Er_opt rms ... | optimo global: Er Gamma0 rms | v1(2.85,0.5) rms | v4(4.6,0.65) rms"]
    fig, axs = plt.subplots(2, 2, figsize=(11.5, 8), sharex=True)
    exf = np.linspace(SN + 1e-4, SN + 9, 2000)
    cm = plt.cm.viridis(np.linspace(0.1, 0.85, len(GSCAN)))
    for ax, (tag, a_s) in zip(axs.flat, TAGS.items()):
        d = np.loadtxt(os.path.join(HERE, "runs", f"{tag}_e9", "sigbu_e.out"), comments="&", usecols=(0, 1))
        ex, ys = SN + d[:, 0], d[:, 1]
        ys = norm(ex, ys)

        def rms(er, g0):
            if g0 <= 0 or er <= SN + 1e-3:
                return 1e9
            return np.sqrt(np.mean((norm(ex, bwl0(ex, er, g0)) - ys) ** 2)) / ys.max()

        ers, gs = np.linspace(SN + 0.05, SN + 8, 80), np.linspace(0.1, 25, 100)
        M = np.array([[rms(e, g) for e in ers] for g in gs])
        ig, ie = np.unravel_index(np.argmin(M), M.shape)
        res = minimize(lambda p: rms(*p), [ers[ie], gs[ig]], method="Nelder-Mead")
        erb, gb = res.x
        row = f"{tag:8s} |"
        ax.plot(ex, ys, "ko", ms=2.5, label="FRESCO + averg", zorder=5)
        for c, g in zip(cm, GSCAN):
            r = minimize_scalar(lambda e: rms(e, g), bounds=(SN + 0.01, SN + 7), method="bounded")
            row += f" G0={g}: Er={r.x:.3f} rms={r.fun:.3f} |"
            ax.plot(exf, norm(exf, bwl0(exf, r.x, g)), color=c, lw=1.1,
                    label=fr"$\Gamma_0$={g}, E$_r$={r.x:.2f} (rms {r.fun:.2f})")
        ax.plot(exf, norm(exf, bwl0(exf, erb, gb)), "r-", lw=2,
                label=fr"óptimo: E$_r$={erb:.2f}, $\Gamma_0$={gb:.1f} (rms {res.fun:.3f})")
        row += f" opt: Er={erb:.3f} G0={gb:.3f} rms={res.fun:.4f} |"
        for (k, (er, g)), ls in zip(REFS.items(), ("--", ":")):
            rr = rms(er, g)
            row += f" {k}: rms={rr:.3f} |"
            ax.plot(exf, norm(exf, bwl0(exf, er, g)), "b" + ls, lw=1,
                    label=fr"{k} inicial: E$_r$={er}, $\Gamma_0$={g} (rms {rr:.2f})")
        lines.append(row)
        ax.axvline(SN, color="gray", ls=":", lw=1)
        ax.set_ylim(0, 1.6 * ys.max())
        ax.set_title(fr"$a_s$ = {a_s:.2f} fm", fontsize=10)
        ax.legend(fontsize=6.5, loc="upper right")
        ax.grid(alpha=0.3)
    for a in axs[1]:
        a.set_xlabel(r"E$_x$($^8$Li) [MeV]")
    for a in axs[:, 0]:
        a.set_ylabel("normalizado a area 1 [1/MeV]")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "BWL0_vs_FRESCO.png"), dpi=150)
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(HERE, "shapes", "BWL0_vs_FRESCO.txt"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
