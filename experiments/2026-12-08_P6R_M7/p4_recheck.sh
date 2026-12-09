#!/bin/bash
# P4 acceptance re-check after P6 (2026-12-09): P4-R M1-M6 comparisons with the current build, logs in $O/p4recheck/.
# Same commands as experiments/2026-12-07_P6R_M5/step5_rerun.sh (P4 part) plus the P4 M1 runner.
set -uo pipefail
E=/home/ruigengji/openMTF/experiments
S=/home/kasuga/scratch/openMTF_p0/experiments
O=$S/2026-12-08_P6R_M7
L=$O/p4recheck
C=/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf
export OMP_NUM_THREADS=1
mkdir -p $L
ts() { date '+%F %T'; }
t0=$(date +%s)
echo "$(ts) START"
(python3 $S/2026-12-04_P4R_M1/run_cpp.py > $L/p4m1.log 2>&1; echo "$(ts) p4m1: $(tail -1 $L/p4m1.log)") &
(P=$S/2026-12-07_P6R_M5/regress/p4/experiments/2026-12-04_P4R_M2 && cp $E/2026-12-04_P4R_M2/run_cpp.py $P/ && cd $P && python3 run_cpp.py > $L/p4m2.log 2>&1; echo "$(ts) p4m2: $(tail -1 $L/p4m2.log)") &
(cd $E/2026-12-04_P4R_M3 && python3 run_cpp.py $S/2026-12-04_P4R_M3/cases $C --jobs 4 > $L/p4m3_run.log 2>&1 && python3 cmp.py $S/2026-12-04_P4R_M3/cases > $L/p4m3.log 2>&1; echo "$(ts) p4m3: $(tail -1 $L/p4m3.log)") &
(cd $E/2026-12-04_P4R_M4 && python3 run_cpp.py $S/2026-12-04_P4R_M4/cases $C --jobs 4 > $L/p4m4_run.log 2>&1 && python3 cmp2.py $S/2026-12-04_P4R_M4/cases $C > $L/p4m4.log 2>&1; echo "$(ts) p4m4: $(tail -1 $L/p4m4.log)") &
(cd $E/2026-12-05_P4R_M5 && python3 run_cpp.py $S/2026-12-05_P4R_M5/cases $C --jobs 4 > $L/p4m5_run.log 2>&1 && PYTHONPATH=/home/kasuga/scratch/openMTF_build/python python3 cmp.py $S/2026-12-05_P4R_M5/cases --rules $C > $L/p4m5.log 2>&1; echo "$(ts) p4m5: $(tail -1 $L/p4m5.log)") &
(cd $E/2026-12-05_P4R_M6 && python3 run_cpp.py $S/2026-12-05_P4R_M6/cases $C --jobs 4 > $L/p4m6_run.log 2>&1 && python3 cmp.py $S/2026-12-05_P4R_M6/cases > $L/p4m6.log 2>&1; echo "$(ts) p4m6: $(tail -1 $L/p4m6.log)") &
wait
echo "$(ts) END total $(( $(date +%s) - t0 )) s"
