#!/usr/bin/env python3
"""
Genera los inputs de FRESCO para obtener la forma en energia de una s-wave
no resonante en 7Li(d,p)8Li* (n + 7Li en el continuo) a partir de muchos
bines de continuo estrechos, siguiendo la receta de Mario
(Fits/MarioCalculations/SWaveShapeFresco/7Lidp8Li_bins.in).

Cambios respecto a la plantilla de Mario (que era para el 3+ en onda p):
  * l=0, j=1/2 y J^pi del 8Li configurable (1- o 2-; 7Li g.s. 3/2- x s1/2).
  * El pozo n+7Li (kp=3, p1) es el de la busqueda por longitud de
    dispersion (resultados_profundidad_s.txt), no hay resonancia.
  * qval explicito (Q del g.s.) y et = Sn + Erel nominal de cada bin, de modo
    que el Q de cada bin es el fisico: Q_bin = Q_gs - Sn - Erel.
  * El calculo se parte en "chunks" (subconjuntos de bines) que se pueden
    correr en paralelo: en DWBA a un paso (iter=1) cada estado final es
    independiente, asi que el resultado es identico a un unico input.

Uso:
  make_inputs.py --tag a-5.38 --p1 57.4292 --out runs/a-5.38 [--J 1] \
                 [--emin 0.0] [--emax 6.0] [--de 0.1] [--nchunks 12] [--isc 2]
"""
import argparse
import os

SN = 2.03262          # MeV, S_n(8Li)
BD = 2.22457          # MeV, energia de ligadura del deuteron
QGS = SN - BD         # Q(7Li(d,p)8Li g.s.)

HEADER = """{title}
NAMELIST
&FRESCO hcm=0.05 rmatch=60 rsp=60 rintp=0.1 hnl=0.1 rnl={rnl:.2f} centre=0.0 jtmin=0.0 jtmax=17 absend=-1.0
thmin=0.00 thmax=180.00 thinc=1.00 iter=1 nnu=36 cutr=-8
chans=1 xstabl=1 smats=4
elab=14.532/
&PARTITION namet='7li' masst=7.0144 zt=3 namep='d' massp=2.0141 zp=1 nex=1 /
&STATES jt=1.5 bandt=-1 ep=0.0 cpot=1 jp=1.0 bandp=1 ep=0.0000 /
&PARTITION namet='8li' masst=8.0208 zt=3 namep='p' massp=1.0078 zp=1 qval={qval:.5f} nex={nex} /
"""

POTS = """&partition /
&POT kp=1 ap=7.000 at=0.000 rc=1.3 /
&POT kp=1 type=1  shape=9 p1=1 p2=1/
&POT kp=2 ap=8.000 at=0.000 rc=1.778 /
&POT kp=2 type=1 p1=56.995 p2=1.101 p3=0.677 p4=0.841 p5=1.101 p6=0.677 /
&POT kp=2 type=2 p4=9.617 p5=1.311 p6=0.523 /
&POT kp=3 ap=7 rc=1.25 /
&POT kp=3 type=1 p1={p1} p2=1.25 p3=0.65 /
&POT kp=3 type=3 p1=6 p2=1.25 p3=0.65 /
&POT kp=5 ap=7.000 at=0.000 rc=1.896 /
&POT kp=5 type=1 p1=55.353 p2=1.092 p3=0.677 p4=0.772 p5=1.092 p6=0.677 /
&POT kp=5 type=2 p4=8.871 p5=1.312 p6=0.522 /
! Reid soft core potential T = 0 for deuteron overlap
&POT kp=6 type=0 p(1:3)= 1.0   0.0000   1.2500 /
&POT kp=6 type=1 shape=5 p(1:3)= 1.0  0.0000  1.0 / ! Volume
&POT kp=6 type=3 shape=5 p(1:3)= 1.0  0.0000  1.0 / ! SO projectile
&POT kp=6 type=4 shape=5 p(1:3)= 1.0  0.0000  1.0 / ! SO target
&POT kp=6 type=7 shape=5 p(1:3)= 1.0  0.0000  1.0 / ! n-p tensor force
&pot /
"""

TAIL = """&Overlap kn1={kd1} kn2={kd2} ic1=1 ic2=2 in=1 kind=3 nn=1 l=0 lmax=2 sn=0.5 ia=1 ib=1 j=0.5 kbpot=6 be=2.2245 isc=1 ipc=0 nam=1 ampl=1 /
&overlap /
&Coupling icto=-2 icfrom=1 kind=7 ip1=1 ip2=-1 ip3=5 /
&CFP /
&coupling /
"""


def bin_centres(emin, emax, de):
    """Centros de bines contiguos de anchura de en Erel = [emin, emax]."""
    n = int(round((emax - emin) / de))
    return [emin + de * (i + 0.5) for i in range(n)]


def write_input(path, title, erels, p1, J, de, isc, nk, l=0, j=0.5, band=-1, rnl=25.0):
    nex = len(erels)
    with open(path, "w") as f:
        f.write(HEADER.format(title=title, qval=QGS, nex=nex, rnl=rnl))
        for i, e in enumerate(erels):
            extra = "" if i == 0 else " copyp=1"
            f.write(f"&STATES jt={J:.1f} bandt={band} et={SN + e:.4f} cpot=2 jp=0.5 bandp=1{extra} /\n")
        f.write(POTS.format(p1=p1))
        for i, e in enumerate(erels, start=1):
            f.write(f"&Overlap kn1={i} ic1=2 ic2=1 in=2 kind=0 nn=1 l={l} sn=0.5 ia=1 ib={i} j={j} "
                    f"kbpot=3 be={-e:.4f} nk={nk}\n")
            f.write(f"isc={isc} ipc=0 er={-de:.5f} dm=1.0087 nam=1 ampl=1 /\n")
        f.write(TAIL.format(kd1=nex + 1, kd2=nex + 2))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--p1", type=float, required=True, help="profundidad Woods-Saxon n+7Li (MeV)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--J", type=float, default=1.0, help="espin del estado de 8Li (1 o 2, paridad -)")
    ap.add_argument("--emin", type=float, default=0.0)
    ap.add_argument("--emax", type=float, default=6.0)
    ap.add_argument("--de", type=float, default=0.1)
    ap.add_argument("--nchunks", type=int, default=12)
    ap.add_argument("--isc", type=int, default=2)
    ap.add_argument("--nk", type=int, default=100)
    ap.add_argument("--l", type=int, default=0, help="l del neutron en n+7Li (0 = onda s)")
    ap.add_argument("--j", type=float, default=0.5, help="j del neutron")
    ap.add_argument("--rnl", type=float, default=25.0, help="anchura no local (fm); >87 cerca del limite cinematico")
    ap.add_argument("--parity", type=int, default=-1, help="paridad del estado de 8Li (bandt)")
    a = ap.parse_args()

    erels = bin_centres(a.emin, a.emax, a.de)
    os.makedirs(a.out, exist_ok=True)
    nch = min(a.nchunks, len(erels))
    # Reparto alterno (round-robin) para que todos los chunks tarden parecido
    chunks = [erels[i::nch] for i in range(nch)]
    for ic, ch in enumerate(chunks):
        d = os.path.join(a.out, f"chunk{ic:02d}")
        os.makedirs(d, exist_ok=True)
        par = "+" if a.parity > 0 else "-"
        title = f"7Li(d,p)8Li({a.J:.0f}{par}) l={a.l} bins {a.tag} p1={a.p1} chunk {ic}"
        write_input(os.path.join(d, "fresco.in"), title, sorted(ch), a.p1, a.J, a.de, a.isc, a.nk,
                    a.l, a.j, a.parity, a.rnl)
    with open(os.path.join(a.out, "config.txt"), "w") as f:
        f.write(f"tag {a.tag}\np1 {a.p1}\nJ {a.J}\nemin {a.emin}\nemax {a.emax}\nde {a.de}\n"
                f"isc {a.isc}\nnk {a.nk}\nl {a.l}\nj {a.j}\nparity {a.parity}\nrnl {a.rnl}\nnbins {len(erels)}\nnchunks {nch}\nSn {SN}\nQgs {QGS}\n")
    print(f"{a.out}: {len(erels)} bines en {nch} chunks")


if __name__ == "__main__":
    main()
