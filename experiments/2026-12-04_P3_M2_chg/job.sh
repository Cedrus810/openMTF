#!/bin/bash
# usage: job.sh DIR WFN METHOD ; runs original (stdin in DIR/in.txt) then C++ with --chg
set -u
cd "$1"
B=/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux
X=/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf
ulimit -s unlimited
t0=$(date +%s)
env -u DISPLAY OMP_NUM_THREADS=1 OMP_STACKSIZE=200M timeout 1200 /lib64/ld-linux-x86-64.so.2 $B/Multiwfn $B/examples/$2 -nt 1 -set /home/ruigengji/openMTF/refdata/settings.ini < in.txt > ref.out 2>&1
r1=$?
extra=""; [ "$3" = 15 ] && extra="--atmrad atmrad"
OMP_NUM_THREADS=1 timeout 1200 $X charge $B/examples/$2 --method $3 --chg cpp.chg $extra > cpp.out 2>&1
echo "$(date '+%F %T') $1 ref_rc=$r1 cpp_rc=$? $(( $(date +%s)-t0 ))s" >> ../times.log
