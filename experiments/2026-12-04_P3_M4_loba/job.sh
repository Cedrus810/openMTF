#!/bin/bash
set -u
m=$1; f=$2
mkdir -p $m && cd $m
B=/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux
X=/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf
printf '8\n100\n50\n30\nm\n-1\n1,2\n50\nm\n0\n-10\nq\n' > in.txt
ulimit -s unlimited
t0=$(date +%s)
env -u DISPLAY OMP_NUM_THREADS=1 timeout 900 /lib64/ld-linux-x86-64.so.2 $B/Multiwfn $B/examples/$f -nt 1 -set /home/ruigengji/openMTF/refdata/settings.ini < in.txt > ref.out 2>&1
r=$?
E=$B/examples/$f
{ OMP_NUM_THREADS=1 $X orbcomp $E --method 100 --loba-threshold 50; OMP_NUM_THREADS=1 $X orbcomp $E --method 100 --loba-threshold 30; OMP_NUM_THREADS=1 $X orbcomp $E --method 100 --mloba; OMP_NUM_THREADS=1 $X orbcomp $E --method 100 --loba-threshold 50 --frag1 1,2; OMP_NUM_THREADS=1 $X orbcomp $E --method 100 --mloba --frag1 1,2; } > cpp.out 2>&1
echo "$(date '+%F %T') $m ref_rc=$r $(( $(date +%s)-t0 ))s" >> ../times.log
