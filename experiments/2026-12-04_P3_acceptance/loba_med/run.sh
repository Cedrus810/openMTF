#!/bin/bash
# usage: run.sh MOL FILE NT
set -u
B=/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux
ulimit -s unlimited
t0=$(date +%s)
env -u DISPLAY OMP_NUM_THREADS=$3 timeout 900 /lib64/ld-linux-x86-64.so.2 $B/Multiwfn $B/examples/$2 -nt $3 -set settings_outmedinfo1.ini < in.txt > ${1}_nt$3.out 2>&1
echo "$(date '+%F %T') $1 nt$3 rc=$? $(( $(date +%s)-t0 ))s" >> times.log
