#!/usr/bin/env python3
# L1 PID (RawTL vs Qtot): simulation (d and p) next to the experimental L1 PID.
#  - simulation: hPIDraw of the PID variants of do_simuL1_variants (visible light cluster with the GET readout,
#    Qtot in calibrated units, filled after every acceptance cut and before the PID cut)
#      d: (d,d) elastic           Outputs/pid/dd_pidRawTL2D.root
#      p: 8Li states 0, 0.981, 2.255, 3.21, 5.4, 6.53, 8.0 MeV (variants/v_pidRawTL2D_Ex_*, pid/dp_pidRawTL2D_Ex_*)
#  - data: PostAnalysis/Outputs/tree_preprocess_F_7Li.root, L1 = GATCONF == 8 and light cluster (as Pipe1_PID)
#  - the simulated clouds are used as probability densities and sampled with the number of data events inside the
#    official d and p L1 cuts; the p events are split among the simulated states with the Ex distribution of the L1
#    (d,p) data (tree_ex_F_7Li_d_p, each event to the nearest simulated Ex)
# Output: Outputs/analysis/pid_L1_sim_vs_data.png and pid_L1_sim_vs_data.txt
import os
import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetPalette(ROOT.kViridis)
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActMergerData.h"')
ROOT.gInterpreter.Declare('#include "/home/ivan/ActRootV2/Data/inc/ActModularData.h"')

H = os.path.dirname(os.path.abspath(__file__))
P = "/media/data/S2384/PostAnalysis/"
OD = os.path.join(H, "Outputs/analysis")
SIM_D = os.path.join(H, "Outputs/pid/dd_pidRawTL2D.root")
SIM_P = {0.0: "Outputs/variants/v_pidRawTL2D_Ex_0.root", 0.981: "Outputs/pid/dp_pidRawTL2D_Ex_0.981.root",
         2.255: "Outputs/variants/v_pidRawTL2D_Ex_2.255.root", 3.21: "Outputs/pid/dp_pidRawTL2D_Ex_3.21.root",
         5.4: "Outputs/pid/dp_pidRawTL2D_Ex_5.4.root", 6.53: "Outputs/pid/dp_pidRawTL2D_Ex_6.53.root",
         8.0: "Outputs/pid/dp_pidRawTL2D_Ex_8.0.root"}
rng = np.random.default_rng(12345)
ROOT.gRandom.SetSeed(12345)
log = []


def hpid(fn, name):
    if not os.path.exists(fn):
        return None
    try:  # a job still running leaves an unreadable file
        f = ROOT.TFile.Open(fn)
    except OSError:
        return None
    if not f or f.IsZombie() or not f.Get("hPIDraw"):
        return None
    h = f.Get("hPIDraw").Clone(name)
    h.SetDirectory(0)
    f.Close()
    return h


def cut(name):
    f = ROOT.TFile.Open(P + f"Cuts/{name}.root")
    g = f.Get("CUTG").Clone(name)
    f.Close()
    return g


cutD, cutP = cut("pid_d_l1_7Li"), cut("pid_p_l1_7Li")
for g, c in ((cutD, ROOT.kRed), (cutP, ROOT.kOrange + 7)):
    g.SetLineColor(c)
    g.SetLineWidth(2)

# ---- data ----
df = ROOT.RDataFrame("PreProcessed_Tree", P + "Outputs/tree_preprocess_F_7Li.root")
df = df.Filter('ModularData.Get("GATCONF") == 8 && MergerData.fLightIdx != -1')
a = df.Define("x", "MergerData.fLight.fRawTL").Define("q", "MergerData.fLight.fQtotal").AsNumpy(["x", "q"])
xd, qd = a["x"], a["q"]
inD = np.array([cutD.IsInside(x, q) for x, q in zip(xd, qd)], bool)
inP = np.array([cutP.IsInside(x, q) for x, q in zip(xd, qd)], bool)
nD, nP = int(inD.sum()), int(inP.sum())
log.append(f"data L1 events: {len(xd)}; inside d cut: {nD}; inside p cut: {nP}")
hData = ROOT.TH2D("hData", "Datos L1;RawTL [pad units];Q_{tot} [u. calibradas]", 200, 0, 120, 400, 0, 3e5)
for x, q in zip(xd, qd):
    hData.Fill(x, q)

# Ex composition of the L1 (d,p) data
ex = ROOT.RDataFrame("Final_Tree", P + "Outputs/tree_ex_F_7Li_d_p.root").Filter(
    "!MergerData.fLight.IsFilled()").AsNumpy(["Ex"])["Ex"]
exSim = np.array(sorted(SIM_P))
nearest = exSim[np.argmin(np.abs(ex[:, None] - exSim[None, :]), axis=1)]
comp = {e: int((nearest == e).sum()) for e in exSim}
log.append(f"(d,p) L1 data events with Ex: {len(ex)}; assigned to simulated states: {comp}")

# ---- simulation ----
hSimD = hpid(SIM_D, "hSimD")
hP = {e: hpid(os.path.join(H, f), f"hSimP_{e}") for e, f in SIM_P.items()}
missing = [e for e, h in hP.items() if h is None]
if missing:
    log.append(f"WARNING: missing p simulations for Ex = {missing}; their events go to the nearest available state")
    avail = np.array([e for e in exSim if hP[e] is not None])
    comp2 = {e: 0 for e in avail}
    for e, n in comp.items():
        comp2[avail[np.argmin(np.abs(avail - e))]] += n
    comp = comp2
# full-statistics p cloud with the data composition (each state normalised to its number of data events)
hSimP = None
for e, n in comp.items():
    h = hP[e].Clone(f"w_{e}")
    h.Scale(n / h.Integral())
    if hSimP is None:
        hSimP = h.Clone("hSimP")
        hSimP.SetDirectory(0)
    else:
        hSimP.Add(h)
# sampled simulation with the data statistics: nD deuterons + nP protons (p split as the data Ex composition)
hSamp = ROOT.TH2D("hSamp", "Simulaci#acute{o}n muestreada (N de los datos);RawTL [pad units];Q_{tot} [u. calibradas]",
                  200, 0, 120, 400, 0, 3e5)


def sample(h, n, out):
    xs, ys = np.zeros(n), np.zeros(n)
    import ctypes
    cx, cy = ctypes.c_double(0), ctypes.c_double(0)
    for i in range(n):
        h.GetRandom2(cx, cy)
        out.Fill(cx.value, cy.value)
        xs[i], ys[i] = cx.value, cy.value
    return xs, ys


sampD = sample(hSimD, nD, hSamp) if hSimD else (np.array([]), np.array([]))
nPs = sum(comp.values())
scaleP = nP / nPs
sampP = [np.array([]), np.array([])]
for e, n in comp.items():
    k = int(round(n * scaleP))
    s = sample(hP[e], k, hSamp)
    sampP[0] = np.concatenate([sampP[0], s[0]])
    sampP[1] = np.concatenate([sampP[1], s[1]])


# ---- numbers: mean Qtot vs RawTL inside each cut (data vs sampled simulation) ----
def prof(x, q, g, edges):
    m = np.array([g.IsInside(a, b) for a, b in zip(x, q)], bool) if len(x) else np.zeros(0, bool)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = m & (x >= lo) & (x < hi)
        out.append((np.mean(q[s]) if s.sum() > 5 else np.nan, s.sum()))
    return out, m


edges = np.arange(0, 125, 10)
pdD, mdD = prof(xd, qd, cutD, edges)
pdP, mdP = prof(xd, qd, cutP, edges)
psD, msD = prof(sampD[0], sampD[1], cutD, edges)
psP, msP = prof(sampP[0], sampP[1], cutP, edges)
log.append(f"sampled sim: d {len(sampD[0])} events, {msD.sum()} inside the d cut ({100 * msD.mean() if len(msD) else 0:.1f} %); "
           f"p {len(sampP[0])} events, {msP.sum()} inside the p cut ({100 * msP.mean() if len(msP) else 0:.1f} %)")
log.append("RawTL bin | <Qtot> d data | d sim | ratio || <Qtot> p data | p sim | ratio   (inside the official cuts)")
for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
    rD = psD[i][0] / pdD[i][0] if pdD[i][0] == pdD[i][0] and psD[i][0] == psD[i][0] else np.nan
    rP = psP[i][0] / pdP[i][0] if pdP[i][0] == pdP[i][0] and psP[i][0] == psP[i][0] else np.nan
    log.append(f"{lo:3.0f}-{hi:3.0f} | {pdD[i][0]:9.0f} ({pdD[i][1]:5d}) | {psD[i][0]:9.0f} | {rD:5.2f} || "
               f"{pdP[i][0]:9.0f} ({pdP[i][1]:4d}) | {psP[i][0]:9.0f} | {rP:5.2f}")

# where do the sampled sim protons outside the p cut sit?
xo = sampP[0][~msP]
qo = sampP[1][~msP]
inDo = np.array([cutD.IsInside(x, q) for x, q in zip(xo, qo)], bool)
log.append(f"sim p outside the p cut: {len(xo)}; RawTL > 80: {(xo > 80).sum()}; inside the d cut: {inDo.sum()}; "
           f"RawTL < 18: {(xo < 18).sum()}")
for e in sorted(hP):
    if hP[e] is None:
        continue
    h = hP[e]
    b80 = h.GetXaxis().FindBin(80.001)
    tot = h.Integral()
    log.append(f"  sim p Ex={e}: fraction RawTL > 80 = {h.Integral(b80, h.GetNbinsX() + 1, 0, h.GetNbinsY() + 1) / tot if tot else 0:.3f}")
log.append(f"data L1, RawTL > 80 and Qtot < 1.2e5 (p-like long tracks): {((xd > 80) & (qd < 1.2e5)).sum()}")

# ---- figure ----
c = ROOT.TCanvas("c", "", 1800, 1150)
c.Divide(3, 2)
ymax = 2.2e5
pads = [(hSimD, "Simulaci#acute{o}n (d,d) el#acute{a}stico (estad#acute{i}stica completa)"),
        (hSimP, "Simulaci#acute{o}n (d,p) 0-8 MeV, pesos en E_{x} de los datos"),
        (hData, f"Datos L1 ({len(xd)} sucesos)"),
        (hSamp, f"Simulaci#acute{{o}}n muestreada: {len(sampD[0])} d + {len(sampP[0])} p"),
        (hData.Clone("hData2"), "Datos L1 (misma escala)")]
for i, (h, t) in enumerate(pads):
    c.cd(i + 1)
    ROOT.gPad.SetLogz()
    ROOT.gPad.SetRightMargin(0.13)
    ROOT.gPad.SetLeftMargin(0.13)
    if h is None:
        continue
    h.SetTitle(t + ";RawTL [pad units];Q_{tot} [u. calibradas]")
    h.GetYaxis().SetRangeUser(0, ymax)
    h.GetXaxis().SetRangeUser(0, 110)
    h.Draw("colz")
    cutD.Draw("l same")
    cutP.Draw("l same")
# panel 6: <Qtot> vs RawTL, data vs sampled simulation
c.cd(6)
ROOT.gPad.SetLeftMargin(0.13)
cen = 0.5 * (edges[:-1] + edges[1:])
mg = ROOT.TMultiGraph()
leg = ROOT.TLegend(0.55, 0.13, 0.89, 0.36)
keep = []
for vals, col, mk, lab in ((pdD, ROOT.kRed, 20, "d datos"), (psD, ROOT.kRed, 24, "d simulaci#acute{o}n"),
                           (pdP, ROOT.kOrange + 7, 21, "p datos"), (psP, ROOT.kOrange + 7, 25, "p simulaci#acute{o}n")):
    g = ROOT.TGraph()
    for xc, (m, n) in zip(cen, vals):
        if m == m:
            g.AddPoint(xc, m)
    g.SetMarkerColor(col)
    g.SetLineColor(col)
    g.SetMarkerStyle(mk)
    g.SetMarkerSize(1.3)
    mg.Add(g, "PL")
    leg.AddEntry(g, lab, "p")
    keep.append(g)
mg.SetTitle("<Q_{tot}> dentro de los cortes oficiales;RawTL [pad units];<Q_{tot}> [u. calibradas]")
mg.Draw("A")
leg.Draw()
c.SaveAs(os.path.join(OD, "pid_L1_sim_vs_data.png"))
txt = "\n".join(log)
print(txt)
open(os.path.join(OD, "pid_L1_sim_vs_data.txt"), "w").write(txt + "\n")
