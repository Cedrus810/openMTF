#!/bin/bash
# usage: run_ref.sh CASE_DIR ; runs the original Multiwfn with CASE_DIR/in.txt on the grid file named in main.txt
set -u
cd "$1"
B=/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux
ulimit -s unlimited
t0=$(date +%s)
env -u DISPLAY OMP_NUM_THREADS=1 timeout 300 /lib64/ld-linux-x86-64.so.2 $B/Multiwfn "$(cat main.txt)" -nt 1 -set /home/ruigengji/openMTF/refdata/settings.ini < in.txt > ref.out 2>&1
rc=$?
echo "$(date '+%F %T') $(basename $1) rc=$rc $(( $(date +%s)-t0 ))s" >> ../../ref_times.log
