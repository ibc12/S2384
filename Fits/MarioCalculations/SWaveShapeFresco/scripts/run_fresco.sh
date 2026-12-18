#!/usr/bin/env bash
# Corre todos los chunks de un run de bines en paralelo, une los fort.13 y
# ejecuta averg (de Mario) para obtener sigbu_e.out.
#
# Uso: scripts/run_fresco.sh RUNDIR [NPROC]
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FRESCO="${FRESCO:-/home/ivan/Other Programs/fresco/install/fresco}"
RUNDIR="$(cd "$1" && pwd)"
NPROC="${2:-$(nproc)}"

[[ -x "$HERE/averg" ]] || gfortran -O2 -std=legacy -o "$HERE/averg" "$HERE/averg.f"

run_chunk() {
    cd "$1"
    cp "$HERE/fort.4_ADWA_JT" fort.4     # potencial deuteron ADWA (Johnson-Tandy), shape=9
    "$FRESCO" < fresco.in > fresco.out 2> fresco.err
    echo "  hecho $(basename "$1")"
}
export -f run_chunk
export HERE FRESCO

echo "FRESCO en $RUNDIR con $NPROC procesos"
SECONDS=0
ls -d "$RUNDIR"/chunk* | xargs -P "$NPROC" -I{} bash -c 'run_chunk "$@"' _ {}
echo "FRESCO: ${SECONDS} s"

python3 "$HERE/scripts/merge_fort13.py" "$RUNDIR"
cd "$RUNDIR"
"$HERE/averg" < fort.13 > averg.log
echo "sigbu_e.out escrito en $RUNDIR"
