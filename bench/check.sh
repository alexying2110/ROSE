#!/bin/bash
# check.sh [smoke|smoke_notss|bench|all]: run the NEW rose on the datasets and diff
# against the golden outputs of the original (baseline/<ds>/out). Exit 1 on any diff.
set -uo pipefail
ROOT=/Users/yingalex/code/optimizer/rose
export PATH=/Users/yingalex/code/optimizer/.mamba/envs/rose-dev/bin:$PATH
which=${1:-all}; rc=0
run() { # ds regions rankby control tss
  local ds=$1 W=$ROOT/bench/check_$1; rm -rf $W; mkdir -p $W; cd $W; cp $2 .
  local ctl=(); [ -n "$4" ] && ctl=(-c $4)
  /usr/bin/time -l rose call $3 -r $(basename $2) ${ctl[@]+"${ctl[@]}"} -g hg38 -s 12500 -t $5 -o out \
    > run.log 2> time.log || { echo "$ds: rose failed"; tail time.log; rc=1; return; }
  echo "$ds: $(awk '/real/{print $1" s"}' time.log), peak RSS $(awk '/maximum resident/{printf "%.0f MB", $1/1048576}' time.log)"
  $ROOT/bench/compare.sh $ROOT/baseline/$ds/out $W/out > compare.txt || rc=1
  echo "$ds: $(grep -c '^ok' compare.txt) identical, $(grep -vc '^ok' compare.txt) different"; grep -v '^ok' compare.txt
}
D=$ROOT/data  # tool-level data dir (see data/SOURCES.md)
[[ $which == smoke || $which == all ]] && run smoke $D/smoke/smoke_peaks.bed $D/smoke/smoke_chip.bam $D/smoke/smoke_input.bam 2500
[[ $which == smoke_notss || $which == all ]] && run smoke_notss $D/smoke/smoke_peaks.bed $D/smoke/smoke_chip.bam "" 0
[[ $which == bench || $which == all ]] && run bench $D/bench/chr1_peaks.gff $D/bench/GM12878_H3K27ac_rep1.bam $D/bench/GM12878_input_rep1.bam 2500
exit $rc
