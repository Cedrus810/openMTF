#!/bin/bash
# usage: run.sh NAME WFN ; runs original Multiwfn with NAME.stdin, nt=1
set -u
B=/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux
ulimit -s unlimited
echo "START $(date "+%F %T") $1" >> times.log
t0=$(date +%s)
env -u DISPLAY OMP_NUM_THREADS=1 OMP_STACKSIZE=200M timeout 7200 /lib64/ld-linux-x86-64.so.2 $B/Multiwfn $B/examples/$2 -nt 1 -set /home/ruigengji/openMTF/refdata/settings.ini < $1.stdin > $1.out 2>&1
echo "END $(date '+%F %T') $1 rc=$? $(( $(date +%s)-t0 ))s" >> times.log
