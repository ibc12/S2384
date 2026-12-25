#!/bin/bash
# (d,p) L1 with the PID variant (simulated RawTLvis vs Qtot, hPIDraw) for more 8Li states, to build the simulated
# proton PID cloud with the Ex composition of the data. g0 and v0 come from Outputs/variants/v_pidRawTL2D_*.
cd "$(dirname "$0")"
export CALIB_N=3000
for ex in 0.981 3.21 5.4 6.53 8.0; do
  f=Outputs/pid/dp_pidRawTL2D_Ex_$ex
  root -l -b -q -x "do_simuL1_variants.cxx+O(\"7Li\",\"2H\",\"1H\",\"8Li\",0,0,52.906,$ex,false,\"$f.root\",\"pidRawTL2D\",2e6)" > $f.log 2>&1 &
done
wait
echo DONE
