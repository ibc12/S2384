#!/usr/bin/env bash
# Genera y corre todos los escaneos s-wave (J=1-, l=0, j=1/2).
# Profundidades p1 de kp=3 tomadas de
#   Fits/MarioCalculations/DepthSearcher/MyDepthSearcher/resultados_profundidad_s.txt
#   (criterio scatlen, nLigados=1: el mismo ramal que usan los inputs s12 de fresco_scan_s)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
COMMON="--J 1 --emin 0.0 --emax 8.0 --de 0.05 --nk 100 --nchunks 12"
#            tag        p1        a_s(fm)
RUNS=("a-10.31 59.3504"   # -10.31
      "a-5.38  57.4292"   #  -5.38  (Ex=2.85 en el ajuste)
      "a-3.23  55.753"    #  -3.23  (Ex=4.30 en el ajuste)
      "a-1.90  54.0916")  #  -1.90
for r in "${RUNS[@]}"; do
    set -- $r
    python3 scripts/make_inputs.py --tag "$1" --p1 "$2" --out "runs/$1" $COMMON --isc 2
    scripts/run_fresco.sh "runs/$1"
done
# Test de sensibilidad al peso de los bines (isc=4: T(k)*, como en el input de Mario)
python3 scripts/make_inputs.py --tag a-5.38_isc4 --p1 57.4292 --out runs/a-5.38_isc4 $COMMON --isc 4
scripts/run_fresco.sh runs/a-5.38_isc4
