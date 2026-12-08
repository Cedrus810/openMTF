#!/bin/bash
# P6-R M5 step 5 (2026-12-07): full rerun of the M5 comparisons and the regressions, logs in $O/step5/.
# Phase 1 (concurrent): M1-framework cases, topo, basin, surface + 8->8 composition, P3 checks, P4 M2-M6.
# Phase 2: ctest, P2 points / point_report / grids.
set -uo pipefail
REPO=/home/ruigengji/openMTF
E=$REPO/experiments
S=/home/kasuga/scratch/openMTF_p0/experiments
O=$S/2026-12-07_P6R_M5
L=$O/step5
R=$O/regress5
C=/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf
B=/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux
export OMP_NUM_THREADS=1
mkdir -p $L $R
ts() { date '+%F %T'; }
t0=$(date +%s)
echo "$(ts) START"

(cd $E/2026-12-05_P6R_M1 && python3 run_cpp.py $O $C > $L/cases.log 2>&1; echo "$(ts) cases: $(tail -1 $L/cases.log)") &
(cd $E/2026-12-04_P4R_M4 && python3 run_cpp.py $O/topo $C --jobs 4 > $L/topo_run.log 2>&1 && python3 cmp2.py $O/topo $C > $L/topo.log 2>&1; echo "$(ts) topo: $(tail -1 $L/topo.log)") &
(cd $E/2026-12-05_P4R_M5 && python3 run_cpp.py $O/basin $C --jobs 4 > $L/basin_run.log 2>&1 && PYTHONPATH=/home/kasuga/scratch/openMTF_build/python python3 cmp.py $O/basin --rules $C > $L/basin.log 2>&1; echo "$(ts) basin: $(tail -1 $L/basin.log)") &
(cd $E/2026-12-05_P4R_M6 && python3 run_cpp.py $O/surface $C --jobs 4 > $L/surface_run.log 2>&1 && python3 cmp.py $O/surface > $L/surface.log 2>&1; echo "$(ts) surface: $(tail -1 $L/surface.log)"
 cd $E/2026-12-07_P6R_M5 && python3 cmp_orbcomp.py $O $C > $L/orbcomp.log 2>&1; echo "$(ts) orbcomp: $(tail -1 $L/orbcomp.log)") &

# P3: grid charges (p3_m1_parity), Hirshfeld-I/MBIS .chg and FBO/IBSI text vs the 12-04 outputs, isolated cMBIS/EMBIS vs 12-03
(cd $REPO && python3 -I tools/parity/p3_m1_parity.py --cli $C --out $R/p3m1.csv > $L/p3m1.log 2>&1; echo "$(ts) p3m1: $(tail -1 $L/p3m1.log)") &
(mkdir -p $R/p3chg && cd $E/2026-12-04_P3_M2_chg && for d in *_m15 *_m20; do m=${d##*_m}; mol=${d%_m*}; f=$(ls $B/examples/$mol.* | grep -E "\.(fch|wfn)$" | head -1)
   (cd $R/p3chg && $C charge $f --method $m --chg $d.chg --atmrad $B/examples/atmrad > $d.out 2>&1; cmp -s $d.chg $E/2026-12-04_P3_M2_chg/$d/cpp.chg && echo "same $d" || echo "DIFF $d")
 done > $L/p3chg.log 2>&1; echo "$(ts) p3chg: $(grep -c same $L/p3chg.log) same, $(grep -c DIFF $L/p3chg.log) DIFF") &
(mkdir -p $R/p3bo && cd $E/2026-12-04_P3_M2_bondorder && for d in benzene H2O O2 CH3Cl; do for m in 7 10; do [ -f $d/cpp_$m.txt ] || continue; f=$(ls $B/examples/$d.* | grep -E "\.(fch|wfn)$" | head -1)
   (cd $R/p3bo && $C bondorder $f --method $m > ${d}_$m.txt 2>&1; cmp -s ${d}_$m.txt $E/2026-12-04_P3_M2_bondorder/$d/cpp_$m.txt && echo "same $d $m" || { echo "DIFF $d $m"; diff ${d}_$m.txt $E/2026-12-04_P3_M2_bondorder/$d/cpp_$m.txt | head -6; })
 done; done > $L/p3bo.log 2>&1; echo "$(ts) p3bo: $(grep -c ^same $L/p3bo.log) same, $(grep -c ^DIFF $L/p3bo.log) DIFF") &
(mkdir -p $R/cmbis && cd $R/cmbis && D=$E/2026-12-03_P3_M2_cmbis && $C charge $B/examples/benzene.fch --method 21 --cmbis-constraint 0 > c0.txt 2>&1; $C charge $B/examples/benzene.fch --method 21 --cmbis-constraint 10 > c10.txt 2>&1; $C charge $B/examples/benzene.fch --method 22 --cmbis-constraint 0 > e_c0.txt 2>&1
 { for f in c0 c10; do echo "== $f"; diff $f.txt $D/cpp_$f.txt; done; echo "== e_c0"; diff e_c0.txt $D/cpp_e_benzene_c0.txt; } > $L/cmbis.diff 2>&1
 echo "$(ts) cmbis: diff lines $(grep -c '^[<>]' $L/cmbis.diff)") &

# P4 M2 (run_cpp.py uses repo-relative paths; the copy in regress/p4 links the cases), M3-M6
(P=$O/regress/p4/experiments/2026-12-04_P4R_M2 && cp $E/2026-12-04_P4R_M2/run_cpp.py $P/ && cd $P && python3 run_cpp.py > $L/p4m2.log 2>&1; echo "$(ts) p4m2: $(tail -1 $L/p4m2.log)") &
(cd $E/2026-12-04_P4R_M3 && python3 run_cpp.py $S/2026-12-04_P4R_M3/cases $C --jobs 4 > $L/p4m3_run.log 2>&1 && python3 cmp.py $S/2026-12-04_P4R_M3/cases > $L/p4m3.log 2>&1; echo "$(ts) p4m3: $(tail -1 $L/p4m3.log)") &
(cd $E/2026-12-04_P4R_M4 && python3 run_cpp.py $S/2026-12-04_P4R_M4/cases $C --jobs 4 > $L/p4m4_run.log 2>&1 && python3 cmp2.py $S/2026-12-04_P4R_M4/cases $C > $L/p4m4.log 2>&1; echo "$(ts) p4m4: $(tail -1 $L/p4m4.log)") &
(cd $E/2026-12-05_P4R_M5 && python3 run_cpp.py $S/2026-12-05_P4R_M5/cases $C --jobs 4 > $L/p4m5_run.log 2>&1 && PYTHONPATH=/home/kasuga/scratch/openMTF_build/python python3 cmp.py $S/2026-12-05_P4R_M5/cases --rules $C > $L/p4m5.log 2>&1; echo "$(ts) p4m5: $(tail -1 $L/p4m5.log)") &
(cd $E/2026-12-05_P4R_M6 && python3 run_cpp.py $S/2026-12-05_P4R_M6/cases $C --jobs 4 > $L/p4m6_run.log 2>&1 && python3 cmp.py $S/2026-12-05_P4R_M6/cases > $L/p4m6.log 2>&1; echo "$(ts) p4m6: $(tail -1 $L/p4m6.log)") &
wait
echo "$(ts) phase 1 done"

(cd /home/kasuga/scratch/openMTF_build && ctest -j 16 > $L/ctest.log 2>&1; echo "$(ts) ctest: $(grep 'tests passed' $L/ctest.log)")
cd $REPO
python3 -I tools/parity/p2_parity.py --cli $C --refroot /home/kasuga/scratch/openMTF_p0 --out $R/p2_points --jobs 16 > $L/p2_points.log 2>&1; echo "$(ts) p2_points: $(tail -1 $L/p2_points.log)"
python3 -I tools/parity/p2_point_report_parity.py --cli $C --refroot /home/kasuga/scratch/openMTF_p0 --out $R/p2_point_report --jobs 32 > $L/p2_point_report.log 2>&1; echo "$(ts) p2_point_report: $(tail -1 $L/p2_point_report.log)"
python3 -I tools/parity/p2_grids_parity.py --cli $C --refroot /home/kasuga/scratch/openMTF_p0 --out $R/p2_grids --jobs 16 > $L/p2_grids.log 2>&1; echo "$(ts) p2_grids: $(tail -1 $L/p2_grids.log)"
echo "$(ts) END total $(( $(date +%s) - t0 )) s"
