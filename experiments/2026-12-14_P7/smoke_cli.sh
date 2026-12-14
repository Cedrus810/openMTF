#!/bin/bash
# P7 CLI smoke: every view of `python3 -m openmtf.viz` once, from CLI files and from wavefunctions.
# usage: smoke_cli.sh <build dir> <examples dir> <out dir> <python>
set -eo pipefail
B=$1; EX=$2; OUT=$3; PY=$4
export PYTHONPATH=$B/python OMP_NUM_THREADS=8
V="$PY -m openmtf.viz"
mkdir -p "$OUT" && cd "$OUT"
M=$B/apps/openmtf/openmtf
$M line $EX/H2O.fch --func 1 --atoms 1,2 --npts 300 --out line.txt > /dev/null
$M plane $EX/H2O.fch --func 9 --atoms 1,2,3 --n 150,150 --out plane_elf.txt > /dev/null
$M grid $EX/benzene.fch --func 4 --orbital 21 --quality medium --cube benzene_homo.cub > /dev/null
$M weak $EX/H2O.fch --option 1 --scatter > /dev/null
$V line line.txt -o line.png --unit angstrom --y-range 0,2
$V line $EX/H2O.fch --func 3 --atoms 1,2 --npts 400 --log-y -o lap_line.pdf
$V plane plane_elf.txt --kind fill+contour --levels elf --molecule $EX/H2O.fch -o plane_elf.png
$V plane $EX/benzene.fch --func 1 --axis xy --at 0 --n 150,150 --kind contour+gradient --unit angstrom -o plane_benzene.png
$V scatter output.txt --xlabel 'sign(lambda2)rho (a.u.)' --ylabel RDG --x-range -0.05,0.05 --y-range 0,2 -o scatter.png
$V cube benzene_homo.cub --iso 0.03 --size 1000,1000 -o benzene_homo.png
$V cube benzene_homo.cub --iso 0.03 --size 1000,1000 --style mesh --angles 90,90 -o benzene_homo_top.png
$V cube benzene_homo.cub --iso 0.03 -o benzene_homo.gltf
$V mol $EX/benzene.fch --labels --size 1000,1000 -o benzene_mol.png
$V topo $EX/benzene.fch --ring-paths --labels --size 1000,1000 -o benzene_topo.png
$V surface $EX/benzene.fch --mapped 1 --range -0.03,0.03 --labels --size 1000,1000 -o benzene_esp.png
$V basin $EX/H2O.fch --func 9 --grid-mode 1 --min-value 0.3 --size 1000,1000 -o h2o_elf_basins.png
$V scene benzene_topo.png.scene.json -o benzene_topo_replay.png
$V scene plane_elf.png.scene.json -o plane_elf_replay.png
ls -la *.png *.pdf *.gltf *.scene.json | awk '{print $5, $9}'
