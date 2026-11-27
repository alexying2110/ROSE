#!/bin/bash
# compare.sh <golden_out_dir> <new_out_dir>: diff every table ROSE writes.
# Canonicalisation: the "#Created on <date>" line written by ROSE_callSuper.R
# (tables) and the date inside the track description of *_withSuper.bed are
# masked. Everything else must be byte-identical. PNG plots are exempt.
g=$1; n=$2; rc=0
mask() { sed -E 's/Created on [A-Z][a-z]{2} [0-9]{2} [0-9]{4}/Created on DATE/' "$1"; }
for f in $(cd "$g" && find . -type f ! -name '*.png' | sort); do
  if [ ! -f "$n/$f" ]; then echo "MISSING $f"; rc=1;
  elif cmp -s <(mask "$g/$f") <(mask "$n/$f"); then echo "ok      $f";
  else echo "DIFF    $f"; rc=1; fi
done
for f in $(cd "$g" && find . -name '*.png'); do [ -s "$n/$f" ] || { echo "MISSING plot $f"; rc=1; }; done
exit $rc
