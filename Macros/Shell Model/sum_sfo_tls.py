#!/usr/bin/env python3
"""
Suma de factores espectroscópicos C²S de los outputs sfo-tls (Li8 <-> Li7 + n).

Uso:
    python suma_sfo_tls.py                      # lee log_*.txt del directorio actual
    python suma_sfo_tls.py "ruta/log_*.txt"     # otro patrón
    python suma_sfo_tls.py --orbitas p1/2 p3/2 d3/2 d5/2

Por cada archivo y cada orbital calcula:
  * suma simple          Σ C²S
  * suma ponderada       Σ (2Jf+1)/(2Ji+1) · C²S      (la que entra en la regla de suma)
"""
import glob
import re
import sys
from collections import defaultdict

# --- expresiones regulares -------------------------------------------------
# orbit :   0  1  1  1    n 0p_1/2
RE_ORBIT = re.compile(r"^\s*orbit\s*:\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([np])\s+(\S+)")
# 2(   1)  -12.225 3(   1)  -12.037   0.188    0.0212
RE_DATA = re.compile(
    r"^\s*(\d+)\(\s*(\d+)\)\s+(-?\d+\.\d+)\s+"   # 2Jf (idx) Ef
    r"(\d+)\(\s*(\d+)\)\s+(-?\d+\.\d+)\s+"       # 2Ji (idx) Ei
    r"(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$"           # Ex  C²S
)
RE_FILE = re.compile(r"_tr_j(\d+)([np])_j(\d+)([np])")


def shell_key(label):
    """'0p_1/2' -> ('p', '1/2', n=0) ; devuelve (nombre sin n, etiqueta completa)."""
    m = re.match(r"(\d+)([a-z])_?(\d+/2)", label)
    if not m:
        return label, label
    n, l, j = m.groups()
    return f"{l}{j}", label          # 'p1/2', '0p_1/2'


def parse(fname):
    """Devuelve dict {etiqueta_orbital: [(2Jf, 2Ji, C2S), ...]}."""
    data = defaultdict(list)
    cur = None
    with open(fname, errors="replace") as fh:
        for line in fh:
            m = RE_ORBIT.match(line)
            if m:
                cur = m.group(6)
                continue
            m = RE_DATA.match(line)
            if m and cur is not None:
                tjf, tji = int(m.group(1)), int(m.group(4))
                c2s = float(m.group(8))
                data[cur].append((tjf, tji, c2s))
    return data


def main():
    args = sys.argv[1:]
    wanted = ["p1/2", "p3/2", "d3/2", "d5/2"]
    if "--orbitas" in args:
        i = args.index("--orbitas")
        wanted = args[i + 1:]
        args = args[:i]
    pattern = args[0] if args else "log_*.txt"
    files = sorted(glob.glob(pattern),
                   key=lambda f: (int(RE_FILE.search(f).group(1)) if RE_FILE.search(f) else 0, f))
    if not files:
        sys.exit(f"No se encontraron archivos con el patrón {pattern!r}")

    tot_simple = defaultdict(float)
    tot_pond = defaultdict(float)
    found_any = defaultdict(list)

    print(f"{'archivo':<14}{'orbital':<10}{'N_estados':>9}{'ΣC²S':>12}{'Σ(2Jf+1)/(2Ji+1)·C²S':>24}")
    print("-" * 69)
    for f in files:
        mf = RE_FILE.search(f)
        short = f"j{mf.group(1)}{mf.group(2)}" if mf else f
        data = parse(f)
        hit = False
        for label, rows in data.items():
            key, _ = shell_key(label)
            if key not in wanted:
                continue
            hit = True
            s = sum(c for _, _, c in rows)
            w = sum((tjf + 1) / (tji + 1) * c for tjf, tji, c in rows)
            print(f"{short:<14}{label:<10}{len(rows):>9}{s:>12.4f}{w:>24.4f}")
            tot_simple[key] += s
            tot_pond[key] += w
            found_any[key].append(short)
        if not hit:
            print(f"{short:<14}(sin información de {', '.join(wanted)})")

    print("\n=== TOTAL sobre todos los archivos ===")
    print(f"{'orbital':<10}{'ΣC²S':>12}{'Σ pond.':>14}   archivos")
    for key in wanted:
        print(f"{key:<10}{tot_simple[key]:>12.4f}{tot_pond[key]:>14.4f}   {' '.join(found_any[key])}")
    print(f"{'p1/2+p3/2':<10}{tot_simple['p1/2'] + tot_simple['p3/2']:>12.4f}"
          f"{tot_pond['p1/2'] + tot_pond['p3/2']:>14.4f}")
    print(f"{'d3/2+d5/2':<10}{tot_simple['d3/2'] + tot_simple['d5/2']:>12.4f}"
          f"{tot_pond['d3/2'] + tot_pond['d5/2']:>14.4f}")


if __name__ == "__main__":
    main()