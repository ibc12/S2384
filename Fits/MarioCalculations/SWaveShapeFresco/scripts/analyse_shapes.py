#!/usr/bin/env python3
"""
Analiza las distribuciones en energia s-wave obtenidas con FRESCO + averg.

Para cada run en runs/<tag>/sigbu_e.out:
  * lee Erel (col 1, ya respecto al umbral n+7Li, ver merge_fort13.py),
    dsigma/dE (col 2, mb/MeV) y el sigma acumulado (col 3),
  * escribe shapes/<tag>_shape.dat  (Erel, Ex, dsigma/dE, forma normalizada a area 1),
  * ajusta la forma con:
      (A) formula propuesta en el correo (GEMINI):
              f(E) = N sqrt(E) / [ (E - E0)^2 + g E ]
          (= Breit-Wigner con Gamma(E) = 2 sqrt(g E), es decir, el BWL l=0
           de Physics-Classes con Gamma0 = 2 sqrt(g Er) y Er = E0)
      (B) limite de interaccion en el estado final (Watson-Migdal) con la
          expansion de alcance efectivo (Ec. 2 de Johansson et al.):
              f(E) = N sin^2(delta)/k,  k cot(delta) = -1/a + r0 k^2/2
          con a y r0 libres,
  * hace las figuras de figs/ y escribe shapes/fit_results.txt.

Tambien compara la validacion del input original de Mario (3+, onda p).
"""
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SN = 2.03262
HBARC = 197.3269804
MU = 7.016003 * 1.008665 / (7.016003 + 1.008665) * 931.494  # MeV

# a_s y r0 del pozo (resultados_profundidad_s.txt, scatlen, nLigados=1)
POT_INFO = {"a-10.31": (59.3504, -10.3092, 8.18487),
            "a-5.38": (57.4292, -5.38266, 10.4557),
            "a-3.23": (55.753, -3.23261, 14.1581),
            "a-1.90": (54.0916, -1.89537, 22.2345)}
ELOW = 1.5  # MeV, rango de los ajustes "de umbral"
COLORS = {"a-10.31": "#1f77b4", "a-5.38": "#d62728", "a-3.23": "#2ca02c", "a-1.90": "#9467bd"}


def read_sigbu(path):
    d = []
    for l in open(path):
        p = l.split()
        if len(p) >= 3 and p[0] != "&":
            d.append([float(v) for v in p[:3]])
    return np.array(d)


def gemini(E, N, E0, g):
    E = np.clip(E, 0, None)
    return N * np.sqrt(E) / ((E - E0) ** 2 + g * E)


def kof(E):
    return np.sqrt(2 * MU * np.clip(E, 1e-12, None)) / HBARC


def fsi(E, N, a, r0):
    k = kof(E)
    kcot = -1.0 / a + 0.5 * r0 * k * k
    sin2 = k * k / (k * k + kcot * kcot)
    return N * sin2 / k


def normalise(E, y):
    return y / np.trapz(y, E)


def fit_run(tag, E, y):
    ipk = np.argmax(y)
    res = {}
    pA, _ = curve_fit(gemini, E, y, p0=[y[ipk] * E[ipk], E[ipk], E[ipk]],
                      bounds=([0, -5, 1e-4], [np.inf, 10, 50]), maxfev=20000)
    res["A"] = pA
    a0, r00 = POT_INFO.get(tag.split("_")[0], (0, -5, 5))[1:]
    pB, _ = curve_fit(fsi, E, y, p0=[1.0, a0, r00], bounds=([0, -100, 0], [np.inf, -0.01, 60]), maxfev=20000)
    res["B"] = pB
    for k, f in (("A", gemini), ("B", fsi)):
        r = f(E, *res[k]) - y
        res[k + "_rms"] = np.sqrt(np.mean(r ** 2)) / y.max()
    # Ajustes restringidos a la zona del umbral (E < ELOW)
    m = E < ELOW
    Em, ym = E[m], y[m]
    pAl, _ = curve_fit(gemini, Em, ym, p0=pA, bounds=([0, -5, 1e-4], [np.inf, 10, 50]), maxfev=20000)
    res["Al"] = pAl
    # B con a y r0 fijos a los del pozo: solo la normalizacion libre
    fB = lambda e, N: fsi(e, N, a0, r00)
    pBf, _ = curve_fit(fB, Em, ym, p0=[1.0])
    res["Bf"] = [pBf[0], a0, r00]
    for k, f in (("Al", gemini), ("Bf", fsi)):
        r = f(Em, *res[k]) - ym
        res[k + "_rms"] = np.sqrt(np.mean(r ** 2)) / ym.max()
    return res


def main():
    os.makedirs(os.path.join(HERE, "shapes"), exist_ok=True)
    os.makedirs(os.path.join(HERE, "figs"), exist_ok=True)
    runs = {}
    for fn in sorted(glob.glob(os.path.join(HERE, "runs", "*", "sigbu_e.out"))):
        tag = os.path.basename(os.path.dirname(fn))
        runs[tag] = read_sigbu(fn)

    out = open(os.path.join(HERE, "shapes", "fit_results.txt"), "w")
    out.write("# Ajustes de la forma FRESCO (normalizada a area 1 en Erel=[0,8] MeV)\n")
    out.write("# A: N sqrt(E)/((E-E0)^2+gE)  ->  equivalente BWL l=0: Er_x = Sn+E0, Gamma0 = 2 sqrt(g E0)\n")
    out.write("# B: N sin^2(delta)/k, k cot(delta) = -1/a + r0 k^2/2\n")
    out.write("# tag  sigma_tot(mb)  E_peak  FWHM  | A: E0 g  Ex_r Gamma0  rms | B: a r0  rms | pot: a r0 "
              "| A(E<1.5): E0 g rms | B(E<1.5, a y r0 del pozo): rms\n")

    summary = {}
    for tag, d in runs.items():
        E, dsde, cum = d[:, 0], d[:, 1], d[:, 2]
        y = normalise(E, dsde)
        with open(os.path.join(HERE, "shapes", f"{tag}_shape.dat"), "w") as f:
            f.write(f"# {tag}: s-wave 7Li(d,p)8Li(1-) FRESCO bins (prior, ADWA), Sn={SN}\n")
            f.write("# Erel(MeV)  Ex(MeV)  dsigma/dE(mb/MeV)  shape(area=1, 1/MeV)\n")
            for e, s, n in zip(E, dsde, y):
                f.write(f"{e:9.4f} {e + SN:9.4f} {s:12.5e} {n:12.5e}\n")
        ipk = np.argmax(y)
        half = np.where(y >= y[ipk] / 2)[0]
        fwhm = E[half[-1]] - E[half[0]]
        r = fit_run(tag, E, y)
        N, E0, g = r["A"]
        G0 = 2 * np.sqrt(g * E0) if E0 > 0 else np.nan
        pot = POT_INFO.get(tag.split("_")[0], (np.nan,) * 3)
        E0l, gl = r["Al"][1], r["Al"][2]
        out.write(f"{tag:12s} {cum[-1]:8.3f} {E[ipk]:6.3f} {fwhm:6.3f} | {E0:7.4f} {g:7.4f} {SN + E0:7.4f} {G0:7.4f} "
                  f"{r['A_rms']:.4f} | {r['B'][1]:8.3f} {r['B'][2]:7.3f} {r['B_rms']:.4f} | {pot[1]:8.3f} {pot[2]:7.3f} "
                  f"| {E0l:7.4f} {gl:7.4f} {r['Al_rms']:.4f} | {r['Bf_rms']:.4f}\n")
        summary[tag] = dict(E=E, y=y, dsde=dsde, cum=cum, fit=r, peak=E[ipk], fwhm=fwhm)
    out.close()
    print(open(os.path.join(HERE, "shapes", "fit_results.txt")).read())

    main_tags = [t for t in POT_INFO if t in summary]
    Ef = np.linspace(1e-4, 8, 2000)

    # Fig 1: formas (absolutas y normalizadas)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for t in main_tags:
        s = summary[t]
        lab = f"$a_s$ = {POT_INFO[t][1]:.2f} fm ($V_0$={POT_INFO[t][0]:.2f} MeV)"
        ax[0].plot(s["E"], s["dsde"], "o-", ms=2.5, lw=1, color=COLORS[t], label=lab)
        ax[1].plot(s["E"] + SN, s["y"], "-", lw=1.5, color=COLORS[t], label=lab)
    ax[0].set_xlabel(r"$E_{rel}$ (n+$^7$Li) [MeV]")
    ax[0].set_ylabel(r"d$\sigma$/d$E$ [mb/MeV]")
    ax[0].set_title("FRESCO (bines de 50 keV, prior, ADWA)")
    ax[1].set_xlabel(r"$E_x(^8$Li) [MeV]")
    ax[1].set_ylabel("forma normalizada [1/MeV]")
    ax[1].axvline(SN, color="gray", ls=":", lw=1)
    ax[1].set_title("Formas normalizadas a area 1")
    for a in ax:
        a.legend(fontsize=8)
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "shapes.png"), dpi=150)

    # Fig 2: ajustes
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
    for a, t in zip(axs.flat, main_tags):
        s = summary[t]
        r = s["fit"]
        a.plot(s["E"], s["y"], "o", ms=3, color="k", label="FRESCO + averg")
        a.plot(Ef, gemini(Ef, *r["A"]), "-", color="#d62728",
               label=rf"A: $\sqrt{{E}}/[(E-E_0)^2+gE]$, $E_0$={r['A'][1]:.3f}, $g$={r['A'][2]:.3f}")
        a.plot(Ef, fsi(Ef, *r["B"]), "--", color="#1f77b4",
               label=rf"B: $\sin^2\delta/k$, $a$={r['B'][1]:.2f} fm, $r_0$={r['B'][2]:.2f} fm")
        a.set_title(rf"$a_s$(pozo) = {POT_INFO[t][1]:.2f} fm, $r_0$(pozo) = {POT_INFO[t][2]:.2f} fm", fontsize=10)
        a.legend(fontsize=7.5)
        a.grid(alpha=0.3)
    for a in axs[1]:
        a.set_xlabel(r"$E_{rel}$ [MeV]")
    for a in axs[:, 0]:
        a.set_ylabel("forma [1/MeV]")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "fits.png"), dpi=150)

    # Fig 2b: zona del umbral
    fig, axs = plt.subplots(1, len(main_tags), figsize=(3.2 * len(main_tags), 3.6), sharey=False)
    El = np.linspace(1e-4, ELOW, 500)
    for a, t in zip(np.atleast_1d(axs), main_tags):
        s = summary[t]
        r = s["fit"]
        m = s["E"] < ELOW
        a.plot(s["E"][m], s["y"][m], "o", ms=3, color="k", label="FRESCO")
        a.plot(El, gemini(El, *r["Al"]), "-", color="#d62728",
               label=rf"A: $E_0$={r['Al'][1]:.2f}, $g$={r['Al'][2]:.2f}")
        a.plot(El, fsi(El, *r["Bf"]), "--", color="#1f77b4", label=r"B: $a$, $r_0$ del pozo")
        a.set_title(rf"$a_s$ = {POT_INFO[t][1]:.2f} fm", fontsize=10)
        a.set_xlabel(r"$E_{rel}$ [MeV]")
        a.legend(fontsize=7)
        a.grid(alpha=0.3)
    np.atleast_1d(axs)[0].set_ylabel("forma [1/MeV]")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figs", "fits_threshold.png"), dpi=150)

    # Fig 3: sensibilidad a isc
    if "a-5.38_isc4" in summary and "a-5.38" in summary:
        fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
        s2, s4 = summary["a-5.38"], summary["a-5.38_isc4"]
        ax[0].plot(s2["E"], s2["dsde"], "-", label="isc=2  (peso $e^{-i\\delta}$)")
        ax[0].plot(s4["E"], s4["dsde"], "--", label="isc=4  (peso $T(k)^*$)")
        ax[0].set_ylabel(r"d$\sigma$/d$E$ [mb/MeV]")
        ax[0].legend()
        ax[1].plot(s2["E"], s4["dsde"] / s2["dsde"] - 1, "-")
        ax[1].set_ylabel("isc4 / isc2 - 1")
        for a in ax:
            a.set_xlabel(r"$E_{rel}$ [MeV]")
            a.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, "figs", "isc_check.png"), dpi=150)

    # Fig 4: validacion con el input de Mario (3+)
    vm = os.path.join(HERE, "validation_Mario3plus", "sigbu_e.out")
    if os.path.exists(vm):
        a1 = read_sigbu(os.path.join(HERE, "sigbu_e.out"))
        a2 = read_sigbu(vm)
        fig, ax = plt.subplots(figsize=(6, 3.8))
        ax.plot(a1[:, 0], a1[:, 1], "o", label="sigbu_e.out de Mario")
        ax.plot(a2[:, 0], a2[:, 1], "-", label="recalculado aqui (mismo input)")
        ax.plot(a2[:, 0], a2[:, 1] * np.trapz(a1[:, 1], a1[:, 0]) / np.trapz(a2[:, 1], a2[:, 0]), ":",
                label="recalculado, misma area")
        ax.set_xlabel("x de averg (= et - be$_1$) [MeV]")
        ax.set_ylabel(r"d$\sigma$/d$E$ [mb/MeV]")
        ax.set_title(r"Validacion: $3^+$ onda p (7Lidp8Li_bins.in)")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, "figs", "validation_Mario.png"), dpi=150)


if __name__ == "__main__":
    main()
