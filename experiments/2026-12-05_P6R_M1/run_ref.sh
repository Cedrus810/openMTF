#!/bin/bash
# usage: run_ref.sh CASE_DIR ; original Multiwfn (nt=1) on examples/<main.txt> with CASE_DIR/in.txt
set -u
cd "$1"
B=/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux
ulimit -s unlimited
ulimit -v 16000000  # 16 GB cap: never let a reference run take the node into OOM (2026-12-04 aNCI incident)
SET=/home/ruigengji/openMTF/refdata/settings.ini
[ -f settings.txt ] && SET=$(cat settings.txt)  # e.g. the ispecial=2 copy
t0=$(date +%s)
M=$(cat main.txt); [ "${M:0:1}" = / ] || M=$B/examples/$M
env -u DISPLAY OMP_NUM_THREADS=1 timeout 3000 /lib64/ld-linux-x86-64.so.2 $B/Multiwfn $M -nt 1 -set $SET < in.txt > ref.out 2>&1
rc=$?
echo "$(date '+%F %T') $(basename $1) rc=$rc $(( $(date +%s)-t0 ))s" >> ../../ref_times.log
