#!/usr/bin/env python3
# Longitudinal diffusion study (runDiffL.sh): efficiency, Ex peak, TL, RawTL, nPads for g0, v0 and (d,d)
# with and without sigma_L = sigma_T. Writes Outputs/analysis/diffL_summary.txt
import math, os, re
import numpy as np
import ROOT
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kError
H = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(H, "Outputs/diffL")
SAMPLES = {
    "g0": dict(rng=(7.0, 15.5), ex=0.0, f=lambda b: f"{D}/dp_{b}_Ex_0.root",
               ref={"baseline": f"{H}/Outputs/variants/v_baseline_Ex_0.root"}),
    "v0": dict(rng=(16.0, 22.5), ex=2.255, f=lambda b: f"{D}/dp_{b}_Ex_2.255.root",
               ref={"baseline": f"{H}/Outputs/variants/v_baseline_Ex_2.255.root"}),
    "dd": dict(rng=(0, 180), ex=0.0, f=lambda b: f"{D}/dd_{b}.root",
               ref={"baseline": f"{H}/Outputs/dd/dd_baseline.root"}),
}
VARS = [("baseline", "baseline (σL = 0)"), ("diffL", "baseline + σL"),
        ("getTrigger_getReadout", "GET (σL = 0)"), ("getTrigger_getReadout_diffL", "GET + σL"),
        ("getTrigger_getReadout_diffL_calibAmp", "GET + σL + kCalib(amplitud)")]

def eff(fn, rng):
    f = ROOT.TFile.Open(fn); e = f.Get("effCM"); p = e.GetPassedHistogram(); t = e.GetTotalHistogram()
    P = T = 0.
    for i in range(1, p.GetNbinsX() + 1):
        if rng[0] <= p.GetBinCenter(i) <= rng[1]:
            P += p.GetBinContent(i); T += t.GetBinContent(i)
    f.Close(); e = P / T
    return e, math.sqrt(e * (1 - e) / T)

def peak(x, c):
    h = ROOT.TH1D("h", "", 300, c - 1.5, c + 1.5)
    for v in x[np.isfinite(x)]: h.Fill(v)
    mu, sg = h.GetMean(), h.GetRMS()
    for _ in range(3):
        r = h.Fit("gaus", "QNS", "", mu - 1.5 * sg, mu + 1.5 * sg)
        mu, sg = r.Parameter(1), abs(r.Parameter(2))
    h.Delete(); return mu, sg

def kcal(fn):
    import glob
    b = os.path.basename(fn).split("_Ex_")[0].replace(".root", "")
    for lg in sorted(glob.glob(os.path.join(os.path.dirname(fn), b + "_Ex_*part1.log"))) + [fn.replace(".root", ".log")]:
        if os.path.exists(lg):
            for l in open(lg, errors="ignore"):
                m = re.search(r"kCalib = ([0-9.e-]+)", l)
                if m: return float(m.group(1))
    return float("nan")

out = []
for st, S in SAMPLES.items():
    out.append(f"\n== {st} ==  ε range {S['rng']}")
    out.append(f"{'':40s} {'ε':>8s} {'±':>7s} {'Δε/ε GET':>9s} {'Ex μ(keV)':>9s} {'σ(keV)':>7s} {'<TL>':>7s} {'<RawTL>':>8s} {'<nPads>':>8s} {'kCalib':>10s}")
    res = {}
    for v, lab in VARS:
        fn = S["ref"].get(v, S["f"](v))
        if not os.path.exists(fn): out.append(f"{lab:40s} missing {fn}"); continue
        e, de = eff(fn, S["rng"])
        t = ROOT.RDataFrame("SimulationTTree", fn).AsNumpy(["Eex", "TL", "RawTL", "nPads"])
        mu, sg = peak(np.asarray(t["Eex"]), S["ex"])
        res[v] = (e, de)
        ref = res.get("getTrigger_getReadout") if "getTrigger" in v else res.get("baseline")
        d = "" if ref is None or ref is res[v] else f"{100 * (e / ref[0] - 1):+.2f}±{100 * math.hypot(de / e, ref[1] / ref[0]):.2f}%"
        out.append(f"{lab:40s} {e:8.5f} {de:7.5f} {d:>9s} {1000 * mu:9.1f} {1000 * sg:7.1f} {np.mean(t['TL']):7.2f} {np.mean(t['RawTL']):8.2f} {np.mean(t['nPads']):8.2f} {kcal(fn):10.4g}")
txt = "\n".join(out); print(txt)
open(os.path.join(H, "Outputs/analysis/diffL_summary.txt"), "w").write(txt + "\n")
