#!/usr/bin/env python3
"""
Une los fort.13 de todos los chunks de un run en un unico fort.13 con el
formato que espera averg.f (Mario):

  linea 1 : titulo
  linea 2 : (3i3,1p,e12.4,0p,f8.4)  PEL EXL NCHAN ELAB BEPROJ
  part. 1 : (2i4) IC NEX  + NEX lineas (canal elastico)
  part. 2 : (2i4) IC NEX  + NEX lineas (2(f5.1,i3,f8.4),1p,e12.4)

averg calcula x = ENEX - BEPROJ. En el fichero de Mario BEPROJ = be del
primer bin (-0.068) y las et eran etiquetas, por lo que habia que restar una
constante a x. Aqui escribimos BEPROJ = Sn (umbral n+7Li) y et = Sn + Erel,
asi que la primera columna de sigbu_e.out es directamente Erel (energia
n+7Li respecto al umbral). Es exactamente el "restar un valor constante a las
x" del correo, hecho ya en la entrada.

Uso: merge_fort13.py RUNDIR   (escribe RUNDIR/fort.13)
"""
import glob
import os
import sys


def read_f13(path):
    with open(path) as f:
        lines = [l.rstrip("\n") for l in f]
    title, head = lines[0], lines[1]
    i = 2
    parts = []
    while i < len(lines) and lines[i].strip():
        ic, nex = int(lines[i][0:4]), int(lines[i][4:8])
        parts.append((ic, lines[i + 1:i + 1 + nex]))
        i += 1 + nex
    return title, head, parts


def main():
    rundir = sys.argv[1]
    cfg = dict(l.split() for l in open(os.path.join(rundir, "config.txt")))
    sn = float(cfg["Sn"])
    files = sorted(glob.glob(os.path.join(rundir, "chunk*", "fort.13")))
    if not files:
        sys.exit(f"No hay fort.13 en {rundir}/chunk*")
    elastic = None
    states = []
    for fn in files:
        title, head, parts = read_f13(fn)
        for ic, ls in parts:
            if ic == 1:
                elastic = ls
            else:
                states += ls
    # ordenar por energia del blanco (columna ENEXT, formato 2(f5.1,i3,f8.4): chars 25-32)
    states.sort(key=lambda l: float(l[24:32]))
    pel, exl, nchan = int(head[0:3]), int(head[3:6]), int(head[6:9])
    elab = float(head[9:21])
    with open(os.path.join(rundir, "fort.13"), "w") as f:
        f.write(" Integrated cross sections for all states (merged chunks)\n")
        f.write(f"{pel:3d}{exl:3d}{nchan:3d}{elab:12.4E}{sn:8.4f}\n")
        f.write(f"{1:4d}{len(elastic):4d}\n")
        f.write("\n".join(elastic) + "\n")
        f.write(f"{2:4d}{len(states):4d}\n")
        f.write("\n".join(states) + "\n")
    print(f"{rundir}/fort.13: {len(states)} bines de {len(files)} chunks")


if __name__ == "__main__":
    main()
