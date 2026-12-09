#!/bin/bash
# P6 M7 step 5 (2026-12-09): P6 full regression M1-M7 (+ M5 topo/basin/surface/8->8 and ctest), logs in $O/step5/.
set -uo pipefail
REPO=/home/ruigengji/openMTF
E=$REPO/experiments
S=/home/kasuga/scratch/openMTF_p0/experiments
O=$S/2026-12-08_P6R_M7
L=$O/step5
C=/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf
M5=$S/2026-12-07_P6R_M5
export OMP_NUM_THREADS=1
mkdir -p $L
ts() { date '+%F %T'; }
t0=$(date +%s)
echo "$(ts) START"
H=$E/2026-12-05_P6R_M1
(cd $H && python3 run_cpp.py $S/2026-12-05_P6R_M1 $C > $L/m1.log 2>&1; echo "$(ts) m1: $(tail -1 $L/m1.log)") &
(cd $H && python3 run_cpp.py $S/2026-12-05_P6R_M2 $C > $L/m2_m4.log 2>&1; echo "$(ts) m2-m4: $(tail -1 $L/m2_m4.log)") &
(cd $H && python3 run_cpp.py $M5 $C > $L/m5.log 2>&1; echo "$(ts) m5: $(tail -1 $L/m5.log)") &
(cd $E/2026-12-04_P4R_M4 && python3 run_cpp.py $M5/topo $C --jobs 4 > $L/m5_topo_run.log 2>&1 && python3 cmp2.py $M5/topo $C > $L/m5_topo.log 2>&1; echo "$(ts) m5 topo: $(tail -1 $L/m5_topo.log)") &
(cd $E/2026-12-05_P4R_M5 && python3 run_cpp.py $M5/basin $C --jobs 4 > $L/m5_basin_run.log 2>&1 && PYTHONPATH=/home/kasuga/scratch/openMTF_build/python python3 cmp.py $M5/basin --rules $C > $L/m5_basin.log 2>&1; echo "$(ts) m5 basin: $(tail -1 $L/m5_basin.log)") &
(cd $E/2026-12-05_P4R_M6 && python3 run_cpp.py $M5/surface $C --jobs 4 > $L/m5_surface_run.log 2>&1 && python3 cmp.py $M5/surface > $L/m5_surface.log 2>&1; echo "$(ts) m5 surface: $(tail -1 $L/m5_surface.log)"
 cd $E/2026-12-07_P6R_M5 && python3 cmp_orbcomp.py $M5 $C > $L/m5_orbcomp.log 2>&1; echo "$(ts) m5 orbcomp: $(tail -1 $L/m5_orbcomp.log)") &
(cd $H && python3 run_cpp.py $S/2026-12-07_P6R_M6 $C > $L/m6.log 2>&1; echo "$(ts) m6: $(tail -1 $L/m6.log)") &
(cd $H && python3 run_cpp.py $O $C > $L/m7.log 2>&1; echo "$(ts) m7: $(tail -1 $L/m7.log)") &
(cd /home/kasuga/scratch/openMTF_build && ctest -j 8 > $L/ctest.log 2>&1; echo "$(ts) ctest: $(grep 'tests passed' $L/ctest.log)") &
wait
echo "$(ts) END total $(( $(date +%s) - t0 )) s"
