#!/bin/bash
# g0 with only the |eps| < 60 cut added (4 x 5e5 in parallel) -> Outputs/variants/v_eps60_Ex_0.root
cd "$(dirname "$0")"
OUT=Outputs/variants
for p in 1 2 3 4; do
  f=$OUT/v_eps60_Ex_0._part$p
  root -l -b -q -x "do_simuL1_variants.cxx+O(\"7Li\",\"2H\",\"1H\",\"8Li\",0,0,52.906,0.,false,\"$f.root\",\"eps60\",5e5)" > $f.log 2>&1 &
done
wait
hadd -f $OUT/v_eps60_Ex_0.root $OUT/v_eps60_Ex_0._part{1,2,3,4}.root > /dev/null
echo DONE
