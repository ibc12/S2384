#!/bin/bash
# Longitudinal diffusion study: GET variants with sigma_L = sigma_T (diffL) and kCalib from the GET amplitude
# (calibAmp). g0 1 x 2e6, v0 4 x 2e6, (d,d) 1 x 2e6 per variant -> Outputs/diffL/. CALIB_N = 3000 everywhere.
cd "$(dirname "$0")"
OUT=Outputs/diffL; mkdir -p $OUT
export CALIB_N=3000 OUT
V="getTrigger,getReadout getTrigger,getReadout,diffL getTrigger,getReadout,diffL,calibAmp diffL"
jobs=$OUT/jobs.txt; : > $jobs
for v in $V; do echo "dp $v 0. 1" >> $jobs; for p in 1 2 3 4; do echo "dp $v 2.255 $p" >> $jobs; done; echo "dd $v 0. 1" >> $jobs; done
run() { r=$1; v=$2; ex=$3; p=$4; f=$OUT/${r}_${v//,/_}_Ex_${ex}_part${p}
  if [ $r == dp ]; then a='"7Li","2H","1H","8Li"'; else a='"7Li","2H","2H","7Li"'; fi
  root -l -b -q -x "do_simuL1_variants.cxx+O($a,0,0,52.906,$ex,false,\"$f.root\",\"$v\",2e6)" > $f.log 2>&1; }
export -f run
cat $jobs | xargs -P ${NJOBS:-11} -L 1 bash -c 'run $0 $1 $2 $3'
for v in $V; do b=${v//,/_}; hadd -f $OUT/dp_${b}_Ex_2.255.root $OUT/dp_${b}_Ex_2.255_part{1,2,3,4}.root > /dev/null
  cp $OUT/dp_${b}_Ex_0._part1.root $OUT/dp_${b}_Ex_0.root; cp $OUT/dd_${b}_Ex_0._part1.root $OUT/dd_${b}.root; done
echo DONE
