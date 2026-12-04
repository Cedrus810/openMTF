#!/bin/bash
# usage: ref.sh DIR WFN ; runs original Multiwfn with DIR/in.txt
set -u
cd "$1"
B=/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux
ulimit -s unlimited
t0=$(date +%s)
env -u DISPLAY OMP_NUM_THREADS=1 OMP_STACKSIZE=200M timeout 1200 /lib64/ld-linux-x86-64.so.2 $B/Multiwfn $B/examples/$2 -nt 1 -set /home/ruigengji/openMTF/refdata/settings.ini < in.txt > ref.out 2>&1
echo "$(date '+%F %T') $1 ref_rc=$? $(( $(date +%s)-t0 ))s" >> ../times.log
