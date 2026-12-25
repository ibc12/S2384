#!/bin/bash
# (d,d) runs that depend on kCalib, rerun after fixing CalibrateGain (always a proton track, as the data calibration)
# + (d,d) with a PID variant to get the simulated L1 PID (hPIDraw). CALIB_N = 3000. Old outputs in */old_calibD/
cd "$(dirname "$0")"
export CALIB_N=3000
a='"7Li","2H","2H","7Li",0,0,52.906,0.'
job() { root -l -b -q -x "do_simuL1_variants.cxx+O($a,false,\"$1.root\",\"$2\",2e6)" > $1.log 2>&1; }
job Outputs/dd/dd_getReadout getReadout &
job Outputs/dd/dd_getTrigger_getReadout getTrigger,getReadout &
job Outputs/diffL/dd_getTrigger_getReadout getTrigger,getReadout &
job Outputs/diffL/dd_getTrigger_getReadout_diffL getTrigger,getReadout,diffL &
job Outputs/diffL/dd_getTrigger_getReadout_diffL_calibAmp getTrigger,getReadout,diffL,calibAmp &
job Outputs/pid/dd_pidRawTL2D pidRawTL2D &
wait
echo DONE
