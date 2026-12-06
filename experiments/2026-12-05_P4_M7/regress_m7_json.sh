#!/bin/bash
# 2026-12-05: regression of P4 M1/M2/M4/M5 after the CLI --json change (outputs must equal the previous build's)
set -uo pipefail
E=/home/kasuga/scratch/openMTF_p0/experiments
CLI=/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf
export OMP_NUM_THREADS=1
ts() { date '+%F %T'; }
echo "$(ts) START"
for d in 2026-12-04_P4R_M1 2026-12-04_P4R_M2 2026-12-04_P4R_M4 2026-12-05_P4R_M5; do
  for c in $E/$d/cases/*/; do [ -d $c/cpp ] && rm -rf $c/cpp_prev && cp -a $c/cpp $c/cpp_prev; done
done
echo "$(ts) backup done"
(cd $E/2026-12-04_P4R_M1 && python3 run_cpp.py > regress_m1.log 2>&1; echo "$(ts) M1 $(tail -1 regress_m1.log)") &
(cd $E/2026-12-04_P4R_M2 && python3 run_cpp.py > regress_m2.log 2>&1; echo "$(ts) M2 $(tail -1 regress_m2.log)") &
(cd $E/2026-12-04_P4R_M4 && python3 run_cpp.py cases $CLI --jobs 8 > regress_m4_run.log 2>&1 && cd /home/ruigengji/openMTF && python3 $E/2026-12-04_P4R_M4/cmp2.py $E/2026-12-04_P4R_M4/cases $CLI > $E/2026-12-04_P4R_M4/regress_m4.log 2>&1; echo "$(ts) M4 $(tail -1 $E/2026-12-04_P4R_M4/regress_m4.log)") &
(cd $E/2026-12-05_P4R_M5 && python3 run_cpp.py cases $CLI --jobs 8 > regress_m5_run.log 2>&1 && python3 cmp.py cases --rules CLI > regress_m5.log 2>&1; echo "$(ts) M5 $(tail -1 regress_m5.log)") &
wait
for d in 2026-12-04_P4R_M1 2026-12-04_P4R_M2 2026-12-04_P4R_M4 2026-12-05_P4R_M5; do
  n=0; for c in $E/$d/cases/*/; do [ -d $c/cpp_prev ] && { diff -rq $c/cpp_prev $c/cpp > /dev/null || { n=$((n+1)); diff -rq $c/cpp_prev $c/cpp | head -3; }; }; done
  echo "$(ts) $d cases with changed files: $n"
done
echo "$(ts) END"
