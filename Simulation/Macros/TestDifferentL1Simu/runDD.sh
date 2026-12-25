#!/bin/bash
# (d,d) elastic L1 (Ex = 0, XS elastic_DA1pcorr) with the GET variants, 2e6 each, in parallel -> Outputs/dd/
cd "$(dirname "$0")"
for v in baseline getTrigger getReadout getTrigger,getReadout; do
  f=Outputs/dd/dd_${v/,/_}
  root -l -b -q -x "do_simuL1_variants.cxx+O(\"7Li\",\"2H\",\"2H\",\"7Li\",0,0,52.906,0.,false,\"$f.root\",\"$v\",2e6)" > $f.log 2>&1 &
done
wait
echo DONE
