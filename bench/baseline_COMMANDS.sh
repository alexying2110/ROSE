#!/bin/bash
# Golden outputs from the ORIGINAL, unmodified stjude/ROSE (commit d845b98, Python 3 port).
# Usage: COMMANDS.sh smoke|bench|smoke_notss
# Original code copy: baseline/orig (git archive of upstream master d845b98).
# Env: micromamba env rose-orig (python 3.11.18), system samtools 1.25, R 4.6.1.
set -euo pipefail
ROOT=/Users/yingalex/code/optimizer/rose
ORIG=$ROOT/baseline/orig
export MAMBA_ROOT_PREFIX=/Users/yingalex/code/optimizer/.mamba
export PATH=$MAMBA_ROOT_PREFIX/envs/rose-orig/bin:$ORIG/bin:$PATH
export PYTHONPATH=$ORIG/lib
ds=$1
run=$ROOT/baseline/$ds
rm -rf "$run"; mkdir -p "$run"; cd "$run"
# ROSE resolves annotation/ relative to the current working directory.
ln -s $ORIG/annotation annotation
case $ds in
  smoke)
    cp $ROOT/data/smoke/smoke_peaks.bed .
    ROSE_main.py -g hg38 -i smoke_peaks.bed -r $ROOT/data/smoke/smoke_chip.bam \
      -c $ROOT/data/smoke/smoke_input.bam -o out -s 12500 -t 2500 ;;
  smoke_notss)
    cp $ROOT/data/smoke/smoke_peaks.bed .
    ROSE_main.py -g hg38 -i smoke_peaks.bed -r $ROOT/data/smoke/smoke_chip.bam \
      -o out -s 12500 -t 0 ;;
  bench)
    cp $ROOT/data/bench/chr1_peaks.gff .
    ROSE_main.py -g hg38 -i chr1_peaks.gff -r $ROOT/data/bench/GM12878_H3K27ac_rep1.bam \
      -c $ROOT/data/bench/GM12878_input_rep1.bam -o out -s 12500 -t 2500 ;;
esac
