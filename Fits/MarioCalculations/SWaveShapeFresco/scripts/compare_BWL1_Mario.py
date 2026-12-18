#!/usr/bin/env python3
"""
Compara la forma l=1 (input de Mario: 3+, onda p, pozo n+7Li V0 = 30.1061 MeV) con la
Breit-Wigner con penetrabilidad l=1 de Physics-Classes/src/FitModel.cxx (InitLambda, sin gaussiana).

* Datos: runs/mario_l1_e9/sigbu_e.out (mismo pozo, bines de 0.1 MeV hasta Erel = 9 MeV, el limite
  cinematico) y, para comprobar, el sigbu_e.out original de Mario (hasta Erel = 2.37 MeV).
* Er fija a la energia de resonancia del pozo: delta_{p3/2}(Er) = 90 deg, del desfase n+7Li
  calculado con FRESCO (phaseshift_Mario_l1/fort.45). Se barre Gamma0.
* Todas las curvas normalizadas a area 1 en el rango comun de Ex.

Eje de Mario: bin k -> Erel = 0.068 + 0.1 (k-1); x de averg = et + 0.068 -> Erel = x - 2.292.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize, minimize_scalar

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SN = 2.03262
HBARC = 197.3269804
R = (7 ** (1 / 3) + 1) * 1.25          # como en Fits/7Li_dp/Fit_lDependent.cxx
MU = 7 * 1 / (7 + 1) * 931.5
K = 2 * MU * R * R / HBARC ** 2
GSCAN = [0.5, 1.0, 2.0, 3.0, 4.0, 6.0]


def pen_l1(ex, er):
    ed, err = ex - SN, er - SN
    out = np.zeros_like(ex)
    m = (ed > 0) & (err > 1e-6)
    e = ed[m]
    out[m] = (e / err) ** 1.5 * (2 * e / (err + e)) * (1 + K * err) / (1 + K * e)
    return out


def bwl1(ex, er, g0):
    G = g0 * pen_l1(ex, er)
    return G / (2 * np.pi) / ((ex - er) ** 2 + G ** 2 / 4)


def norm(x, y):
    return y / np.trapz(y, x)


def phase_shift():
    d = np.array([l.split()[:2] for l in open(os.path.join(HERE, "phaseshift_Mario_l1", "fort.45"))], float)
    E = d[:, 0]
    dl = np.unwrap(2 * np.radians(d[:, 1])) / 2        # FRESCO da delta mod 180
    deg = np.degrees(dl)
    i = np.argmax(deg >= 90)
    e90 = np.interp(90, deg[i - 1:i + 1], E[i - 1:i + 1])
    der = np.gradient(dl, E)
    g90 = 2 / np.interp(e90, E, der)
    j = np.argmax(der)
    return E, deg, e90, g90, E[j], 2 / der[j]


def main():
    Eps, dps, e90, g90, emx, gmx = phase_shift()
    ER = SN + e90

    d = np.loadtxt(os.path.join(HERE, "runs", "mario_l1_e9", "sigbu_e.out"), comments="&", usecols=(0, 1))
    ex = SN + d[:, 0]
    y = norm(ex, d[:, 1])
    dm = np.loadtxt(os.path.join(HERE, "sigbu_e.out"), comments="&", usecols=(0, 1))
    exm = SN + dm[:, 0] - 2.292
    # Mario escalado para que coincida en area con el calculo extendido en su rango
    msk = (ex >= exm[0]) & (ex <= exm[-1])
    ym = dm[:, 1] * np.trapz(y[msk], ex[msk]) / np.trapz(dm[:, 1], exm)

    def rms(er, g0):
        if g0 <= 0 or er <= SN + 1e-3:
            return 1e9
        return np.sqrt(np.mean((norm(ex, bwl1(ex, er, g0)) - y) ** 2)) / y.max()

    rows = [f"# BW l=1 (FitModel.cxx) vs FRESCO 3+ l=1 (pozo de Mario), area 1 en Ex = [{ex[0]:.3f}, {ex[-1]:.3f}] MeV",
            f"# R={R:.3f} fm, mu={MU:.2f} MeV, s=Sn={SN} MeV",
            f"# Desfase p3/2 del pozo: delta=90 deg en Erel={e90:.3f} (Ex={ER:.3f}), 2/(d delta/dE)={g90:.3f} MeV;"
            f" max. pendiente en Erel={emx:.3f} (Ex={SN + emx:.3f}), 2/(d delta/dE)={gmx:.3f} MeV",
            f"# Er fija = {ER:.3f} MeV (Ex)", "# Gamma0  rms/max"]
    for g in GSCAN + [g90]:
        rows.append(f"{g:7.3f}  {rms(ER, g):.4f}")
    r1 = minimize_scalar(lambda g: rms(ER, g), bounds=(0.05, 30), method="bounded")
    gb = r1.x
    rows.append(f"# optimo con Er fija: Gamma0 = {gb:.3f} MeV, rms = {r1.fun:.4f}")
    r2 = minimize(lambda p: rms(*p), [ER, gb], method="Nelder-Mead")
    erf, gf = r2.x
    rows.append(f"# referencia, Er libre: Er = {erf:.3f} (Erel {erf - SN:.3f}), Gamma0 = {gf:.3f}, rms = {r2.fun:.4f}")
    txt = "\n".join(rows)
    print(txt)
    open(os.path.join(HERE, "shapes", "BWL1_vs_Mario.txt"), "w").write(txt + "\n")

    exf = np.linspace(SN + 1e-4, ex[-1], 2000)
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.7), gridspec_kw={"width_ratios": [1.25, 1.25, 0.9]})
    ax = axs[0]
    ax.plot(ex, y, "ko", ms=3, label="FRESCO, pozo de Mario (0.1 MeV, hasta Erel=9)", zorder=5)
    ax.plot(exm, ym, "s", mfc="none", mec="tab:orange", ms=5, label="sigbu_e.out de Mario (misma área)", zorder=6)
    cm = plt.cm.viridis(np.linspace(0, 0.9, len(GSCAN)))
    for c, g in zip(cm, GSCAN):
        ax.plot(exf, norm(exf, bwl1(exf, ER, g)), color=c, lw=1.2, label=fr"$\Gamma_0$={g} (rms {rms(ER, g):.2f})")
    ax.plot(exf, norm(exf, bwl1(exf, ER, gb)), "r-", lw=2, label=fr"mejor $\Gamma_0$={gb:.2f} (rms {r1.fun:.3f})")
    ax.axvline(ER, color="gray", ls="--", lw=1)
    ax.set_title(fr"E$_r$ fija = {ER:.3f} MeV ($\delta_{{p3/2}}$ = 90°)")
    ax.set_xlabel(r"E$_x$($^8$Li) [MeV]")
    ax.set_ylabel("normalizado a área 1 [1/MeV]")
    ax.set_ylim(0, 1.5 * y.max())
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)

    ax = axs[1]
    ax.plot(ex, y, "ko", ms=3, label="FRESCO", zorder=5)
    ax.plot(exf, norm(exf, bwl1(exf, ER, gb)), "r-", lw=2,
            label=fr"E$_r$={ER:.2f} fija, $\Gamma_0$={gb:.2f} (rms {r1.fun:.3f})")
    ax.plot(exf, norm(exf, bwl1(exf, ER, g90)), "m--", lw=1.3,
            label=fr"E$_r$={ER:.2f}, $\Gamma_0$=2/(d$\delta$/dE)={g90:.2f} (rms {rms(ER, g90):.3f})")
    ax.plot(exf, norm(exf, bwl1(exf, erf, gf)), "b:", lw=1.5,
            label=fr"E$_r$ libre: {erf:.2f}, $\Gamma_0$={gf:.2f} (rms {r2.fun:.3f})")
    ax.set_title("Mejores BW l=1")
    ax.set_xlabel(r"E$_x$($^8$Li) [MeV]")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)

    ax = axs[2]
    ax.plot(SN + Eps, dps, "k-")
    ax.axhline(90, color="gray", ls=":")
    ax.axvline(ER, color="gray", ls="--")
    ax.set_xlim(SN, ex[-1])
    ax.set_xlabel(r"E$_x$($^8$Li) [MeV]")
    ax.set_ylabel(r"$\delta_{p3/2}$ [deg]")
    ax.set_title(r"Desfase n+$^7$Li, pozo de Mario")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "BWL1_vs_Mario.png"), dpi=150)


if __name__ == "__main__":
    main()
