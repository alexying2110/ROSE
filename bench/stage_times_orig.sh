#!/bin/bash
# Per-stage timings of the ORIGINAL ROSE on the bench dataset, run sequentially
# (ROSE_main.py runs bamToGFF jobs in the background and sleeps/polls, so its
# end-to-end wall time is meaningless). Usage: stage_times_orig.sh <run_label>
set -euo pipefail
ROOT=/Users/yingalex/code/optimizer/rose
ORIG=$ROOT/baseline/orig
export MAMBA_ROOT_PREFIX=/Users/yingalex/code/optimizer/.mamba
export PATH=$MAMBA_ROOT_PREFIX/envs/rose-orig/bin:$ORIG/bin:$PATH
export PYTHONPATH=$ORIG/lib:$ORIG/bin
W=$ROOT/bench/work_orig_$1; rm -rf $W; mkdir -p $W/out/gff $W/out/mappedGFF; cd $W
ln -s $ORIG/annotation annotation
cp $ROOT/data/bench/chr1_peaks.gff .
cp chr1_peaks.gff out/gff/
B=$ROOT/data/bench
R=$B/GM12878_H3K27ac_rep1.bam; C=$B/GM12878_input_rep1.bam
ST=chr1_peaks_12.5KB_STITCHED_TSS_DISTAL
T="/usr/bin/time -l"
log=$ROOT/bench/stage_times_orig_$1.txt; : > $log
stage() { local name=$1; shift; $T "$@" > $W/$name.stdout 2> $W/$name.time;
  echo -e "$name\t$(awk '/real/{print $1}' $W/$name.time)\t$(awk '/maximum resident/{print $1}' $W/$name.time)" | tee -a $log; }
stage stitch python -c "
import ROSE_main, ROSE_utils
c,_=ROSE_main.regionStitching('chr1_peaks.gff',12500,2500,'annotation/hg38_refseq.ucsc',True)
ROSE_utils.unParseTable(ROSE_utils.locusCollectionToGFF(c),'out/gff/$ST.gff','\t')"
for bam in $R $C; do n=$(basename $bam)
  stage bamToGFF_stitched_$n ROSE_bamToGFF.py -f 1 -e 200 -r -m 1 -b $bam -i out/gff/$ST.gff -o out/mappedGFF/${ST}_${n}_MAPPED.gff
  stage bamToGFF_peaks_$n ROSE_bamToGFF.py -f 1 -e 200 -r -m 1 -b $bam -i chr1_peaks.gff -o out/mappedGFF/chr1_peaks_${n}_MAPPED.gff
done
stage mapCollection python -c "
import ROSE_main, ROSE_utils
c,_=ROSE_main.regionStitching('chr1_peaks.gff',12500,2500,'annotation/hg38_refseq.ucsc',True)
ref=ROSE_utils.gffToLocusCollection('chr1_peaks.gff')
ROSE_main.mapCollection(c,ref,['$R','$C'],'out/mappedGFF/','out/${ST}_REGION_MAP.txt',refName='$ST')"
stage callSuper ROSE_callSuper.R out/ out/${ST}_REGION_MAP.txt chr1_peaks GM12878_input_rep1.bam
stage geneMapper_super ROSE_geneMapper.py -g hg38 -i out/chr1_peaks_SuperStitched.table.txt -r TRUE -c
stage geneMapper_all ROSE_geneMapper.py -g hg38 -i out/chr1_peaks_AllStitched.table.txt -r TRUE -c
for f in $(cd $ROOT/baseline/bench/out && ls *.txt mappedGFF/* gff/*); do
  if cmp -s <(grep -v '^#Created on' $W/out/$f) <(grep -v '^#Created on' $ROOT/baseline/bench/out/$f); then echo "same $f"; else echo "DIFF $f"; fi
done | tee -a $log
