#!/bin/bash
# usage: run_one.sh STEM ; runs C++ charge methods 5..9 for the p3r_m1 case STEM
set -u
stem=$1
X=/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf
wfn=$(python3 -I -c "import tomllib,sys;print(tomllib.load(open(sys.argv[1],'rb'))['wavefunction'])" /home/kasuga/scratch/openMTF_p0/refdata/cases/p3r_m1/$stem.toml)
case $wfn in /*) ;; *) wfn=/home/kasuga/scratch/openMTF_p0/$wfn;; esac
mkdir -p "$stem"
for m in 5 6 7 8 9; do OMP_NUM_THREADS=1 timeout 900 $X charge "$wfn" --method $m > "$stem/cpp_$m.txt" 2>&1; done
