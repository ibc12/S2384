#!/usr/bin/env bash
# Rango extendido hasta el limite cinematico (Erel_max ~ 9.07 MeV con Ed = 14.532 MeV):
#  * Input de Mario (3+, onda p, pozo V0 = 30.1061) recalculado con bines de 0.1 MeV en Erel = [0, 9].
#  * Onda s: bines extra (rnl = 90 fm: con 25 FRESCO para cerca del limite) en Erel = [8, 9] que se unen a los de runs/<tag> (0-8 MeV) en runs/<tag>_e9.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
if [[ "${1:-}" != "--skip-l1" ]]; then
python3 scripts/make_inputs.py --tag mario_l1_e9 --p1 30.1061 --J 3 --l 1 --j 1.5 --parity 1 \
    --emin 0 --emax 9 --de 0.1 --isc 4 --nk 200 --out runs/mario_l1_e9
scripts/run_fresco.sh runs/mario_l1_e9
fi
for r in "a-10.31 59.3504" "a-5.38 57.4292" "a-3.23 55.753" "a-1.90 54.0916"; do
    set -- $r
    python3 scripts/make_inputs.py --tag "$1_ext" --p1 "$2" --out "runs/$1_ext" --J 1 \
        --emin 8.0 --emax 9.0 --de 0.05 --nk 100 --nchunks 10 --isc 2 --rnl 90
    scripts/run_fresco.sh "runs/$1_ext"
    d="runs/$1_e9"
    rm -rf "$d"; mkdir -p "$d"
    sed 's/^emax .*/emax 9.0/' "runs/$1/config.txt" > "$d/config.txt"
    for c in runs/$1/chunk*; do ln -s "../../$c" "$d/$(basename $c)"; done
    for c in runs/$1_ext/chunk*; do ln -s "../../$c" "$d/ext_$(basename $c)"; done
    # merge_fort13 busca chunk*/fort.13: renombrar los enlaces ext_ -> chunkE..
    for c in "$d"/ext_chunk*; do mv "$c" "$d/chunkE${c##*ext_chunk}"; done
    python3 scripts/merge_fort13.py "$d"
    (cd "$d" && ../../averg < fort.13 > averg.log)
done
