#!/bin/bash
set -uo pipefail
B=/home/kasuga/scratch/openMTF_build
ts(){ date '+%F %T'; }
echo "[$(ts)] START"
cmake --build $B -j 16 2>&1 | tail -3
export OMP_NUM_THREADS=16
cd $B
echo "[$(ts)] catch2 [matrix]"
./tests/openmtf_tests "[matrix]" 2>&1 | tail -4
echo "[$(ts)] ctest"
ctest -j 8 2>&1 | tail -8
echo "[$(ts)] python"
cd /home/ruigengji/openMTF && OPENMTF_PYTHONPATH=$B/python OPENMTF_CLI=$B/apps/openmtf/openmtf python3 -m unittest tests.test_python_api 2>&1 | tail -15
echo "[$(ts)] END"
