#!/bin/bash
# Production of the variants: g0 (Ex = 0, ADWA XS) 1 x 2e6 and v0 (Ex = 2.255, isotropic) 4 x 2e6 per variant
cd "$(dirname "$0")"
OUT=Outputs/variants; mkdir -p $OUT logs
root -l -b -q -e '.L do_simuL1_variants.cxx+O' > logs/compile.log 2>&1
V="baseline portions heavyE beamEmean phiFix polyaSeed getTrigger voxThr getReadout noise rangeStrag rpReco thetaFit pidRawTL1D pidRawTL2D pidTLvis diffT rpx240 beamCharge all"
jobs=jobs.txt; : > $jobs
for v in $V; do echo "$v 0. 1" >> $jobs; done
for v in $V; do [ $v == rpx240 ] && continue; for p in 1 2 3 4; do echo "$v 2.255 $p" >> $jobs; done; done
run() { v=$1; ex=$2; p=$3; f=$OUT/v_${v}_Ex_${ex}_part${p};
  root -l -b -q -x "do_simuL1_variants.cxx+O(\"7Li\",\"2H\",\"1H\",\"8Li\",0,0,52.906,$ex,false,\"$f.root\",\"$v\",2e6)" > $f.log 2>&1; }
export -f run; export OUT
cat $jobs | xargs -P ${NJOBS:-10} -L 1 bash -c 'run $0 $1 $2'
# merge v0 parts
for v in $V; do [ $v == rpx240 ] && continue; hadd -f $OUT/v_${v}_Ex_2.255.root $OUT/v_${v}_Ex_2.255_part{1,2,3,4}.root > /dev/null; done
for v in $V; do cp $OUT/v_${v}_Ex_0._part1.root $OUT/v_${v}_Ex_0.root; done
echo DONE
