#!/bin/bash
# usage: batch.sh METHOD "NAME WFN CONSTRAINT" ... ; runs original (run.sh) and C++ in parallel, nt=1 each
set -u
E=/home/ruigengji/openMTF/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples
X=/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf
m=$1; shift
echo "--- batch method=$m $(date '+%F %T')" >> times.log
for spec in "$@"; do
  read -r name wfn c <<< "$spec"
  ./run.sh "$name" "$wfn" &
  ( t0=$(date +%s); OMP_NUM_THREADS=1 timeout 3600 $X charge $E/$wfn --method $m --cmbis-constraint $c > cpp_$name.txt 2>&1; echo "cpp $name rc=$? $(( $(date +%s)-t0 ))s" >> times.log ) &
done
wait
