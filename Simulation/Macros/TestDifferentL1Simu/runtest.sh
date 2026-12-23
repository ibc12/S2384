#!/bin/bash
# usage: runtest.sh variant ex niter outdir
v=$1; ex=$2; n=$3; od=$4
mkdir -p $od
root -l -b -q -x "do_simuL1_variants.cxx+O(\"7Li\",\"2H\",\"1H\",\"8Li\",0,0,52.906,$ex,false,\"$od/v_${v//,/+}_Ex_${ex}.root\",\"$v\",$n)" > $od/v_${v//,/+}_Ex_${ex}.log 2>&1
