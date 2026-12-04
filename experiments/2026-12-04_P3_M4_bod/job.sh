#!/bin/bash
set -u
m=$1; f=$2; f1=$3; f2=$4
mkdir -p $m && cd $m
B=/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux
X=/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf
printf "15\n3\n0\n9\n20\n1\n\n1,2\nn\n20\n3\n\n$f1\n$f2\nn\n0\nq\n" > in.txt
ulimit -s unlimited
t0=$(date +%s)
env -u DISPLAY OMP_NUM_THREADS=1 timeout 1800 /lib64/ld-linux-x86-64.so.2 $B/Multiwfn $B/examples/$f -nt 1 -set /home/ruigengji/openMTF/refdata/settings.ini < in.txt > ref.out 2>&1
r=$?
E=$B/examples/$f
OMP_NUM_THREADS=1 $X aom $E --out cpp_AOM.txt > cpp_aom.out 2>&1
{ OMP_NUM_THREADS=1 $X bondorder $E --method 20 --bod-mode 1 --atoms 1,2 --bod-file AOM.txt; OMP_NUM_THREADS=1 $X bondorder $E --method 20 --bod-mode 3 --frag1 $f1 --frag2 $f2 --bod-file AOM.txt; } > cpp_bod_refaom.out 2>&1
{ OMP_NUM_THREADS=1 $X bondorder $E --method 20 --bod-mode 1 --atoms 1,2 --bod-file cpp_AOM.txt; OMP_NUM_THREADS=1 $X bondorder $E --method 20 --bod-mode 3 --frag1 $f1 --frag2 $f2 --bod-file cpp_AOM.txt; } > cpp_bod_cppaom.out 2>&1
echo "$(date '+%F %T') $m ref_rc=$r $(( $(date +%s)-t0 ))s" >> ../times.log
