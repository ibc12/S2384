#!/bin/bash
# Trigger turn-on study: baseline with NO pad-multiplicity cut (NPADS_THR=0), (d,d) elastic and (d,p) g.s., 4 x 1.25e5 each
cd "$(dirname "$0")"
root -l -b -q -e '.L do_simuL1_variants.cxx+O' > logs/compile_trig.log 2>&1
export NPADS_THR=0
for p in 1 2 3 4; do
  f=Outputs/trig/dd_thr0_part$p
  root -l -b -q -x "do_simuL1_variants.cxx+O(\"7Li\",\"2H\",\"2H\",\"7Li\",0,0,52.906,0.,false,\"$f.root\",\"baseline\",1.25e5)" > $f.log 2>&1 &
  f=Outputs/trig/dp_thr0_part$p
  root -l -b -q -x "do_simuL1_variants.cxx+O(\"7Li\",\"2H\",\"1H\",\"8Li\",0,0,52.906,0.,false,\"$f.root\",\"baseline\",1.25e5)" > $f.log 2>&1 &
done
wait
hadd -f Outputs/trig/dd_thr0.root Outputs/trig/dd_thr0_part{1,2,3,4}.root > /dev/null
hadd -f Outputs/trig/dp_thr0.root Outputs/trig/dp_thr0_part{1,2,3,4}.root > /dev/null
echo DONE
