// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// openmtf info  <file> [--json]
// openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]
//               [--orbitals i,j,...] [--nthreads N] [--json]
//   --points-file: one point per line "x y z" or "x,y,z"; orbital indices are 1-based (as in Multiwfn).
#include <cmath>
#include <cstdarg>
#include <algorithm>
#include <limits>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <string>
#include <map>
#include <vector>

#include "fortran_fmt.hpp"
#include "openmtf/command_spec.hpp"
#include "openmtf/population_commands.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/orbloc.hpp"
#include "openmtf/adndp.hpp"
#include "openmtf/cda.hpp"
#include "openmtf/cdft.hpp"
#include "openmtf/ets_nocv.hpp"
#include "openmtf/eda.hpp"
#include "openmtf/threads.hpp"
#include "openmtf/io.hpp"
#include "openmtf/wfn_write.hpp"
#include "openmtf/export.hpp"
#include "openmtf/qcinput.hpp"
#include "openmtf/otherfunc.hpp"
#include "openmtf/scfmon.hpp"
#include "openmtf/cp2k_input.hpp"
#include "openmtf/modwfn.hpp"
#include "openmtf/orbtools.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/nbo.hpp"
#include "openmtf/cmbis.hpp"
#include "openmtf/fuzzy.hpp"
#include "openmtf/topology.hpp"
#include "openmtf/basin.hpp"
#include "openmtf/surface.hpp"
#include "openmtf/geometry.hpp"
#include "openmtf/fuzzy_bond.hpp"
#include "openmtf/esp_fit.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/gridproc.hpp"
#include "openmtf/weak.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/point_report.hpp"
#include "openmtf/pilot_commands.hpp"
#include "openmtf/batch5_commands.hpp"
#include "openmtf/render.hpp"
#include "openmtf/session_commands.hpp"

using namespace openmtf;

namespace {

void usage() {
  std::fprintf(stderr,
               "usage:\n"
               "  openmtf help <command>      (options generated from the command registry)\n"
               "  openmtf commands [--json]   (list the command registry)\n"
               "  openmtf info  <file> [--json | --json-envelope | --json-legacy] [--with-coef]\n"
               "  openmtf orthonorm <file> [--json | --json-envelope | --json-legacy]     (T4: max |C S C^T - I| over orbitals present in the file)\n"
               "  openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]\n"
               "                [--orbitals i,j,...] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
               "  openmtf func  <file> --func N (--xyz X Y Z | --points-file F) [--unit bohr|angstrom]\n"
               "                [--orbital k] [--edr-d D] [--user N] [--user-par NAME=VALUE] [--ref x,y,z[A]] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
               "                (Multiwfn real-space function N = 1..25, 44 or 100 = user-defined function --user; k is 1-based as in Multiwfn)\n"
               "  openmtf point-report <file> (--xyz X Y Z [--unit bohr|angstrom] | --atom N) [--func N]\n"
               "                [--orbital k] [--user N] [--user-par NAME=VALUE] [--alie-decomp] [--json | --json-envelope | --json-legacy]\n"
               "  openmtf integrate <file> --func N [--radpot 75] [--sphpot 434] [--radcut 10] [--per-atom] [--orbital k] [--edr-d D] [--user N] [--user-par NAME=VALUE]\n"
               "                [--ref x,y,z[A]] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
               "  openmtf intgrid   <file> [--radpot 75] [--sphpot 434] [--radcut 10] [--out intpt.txt] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
               "  openmtf line  <file> --func N (--atoms a,b [--aug 1.5] | --points x1,y1,z1,x2,y2,z2[A]) [--unit bohr|angstrom]\n"
               "                [--npts N] [--out line.txt] [--orbital k] [--edr-d D] [--user N] [--user-par NAME=VALUE] [--ref x,y,z[A]] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
               "  openmtf plane <file> --func N (--points \"P1;P2;P3\" | --atoms a,b,c | --axis xy|xz|yz --at V)\n"
               "                [--unit bohr|angstrom] [--n 100,100] [--aug 4.5] [--parallel-atoms a,b,c --distance D --length L] [--out plane.txt]\n"
                "                [--orbital k] [--edr-d D] [--user N] [--user-par NAME=VALUE] [--ref x,y,z[A]] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
               "  openmtf grid  <file> --func N (--quality low|medium|high | --counts nx,ny,nz | --origin x,y,z --spacing d[,dy,dz] --n nx,ny,nz)\n"
               "                [--unit bohr|angstrom] [--aug 6] [--cube out.cub] [--vti out.vti] [--vasp out.vasp] [--stats]\n"
                "                [--orbital k] [--edr-d D] [--user N] [--user-par NAME=VALUE] [--ref x,y,z[A]] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
               "                (periodic systems: --quality and --spacing D alone cover the cell along its vectors;\n"
               "                 --origin x,y,z --lengths a,b,c [--spacing D] is setgrid option 9)\n"
               "                (common: --orbital k --ref x,y,z[A] --esp-code --nthreads N)\n"
                "  openmtf charge <file> --method 1|2|5|6|7|8|9|10|11|12|13|15|16|-16|17|18|19|20|21|22|23|24 [--frag1 1,3-5] [--atmrad DIR] [--chg FILE] [--net-charge Q] [--eem-set 1-4] [--qeq-variant 1-3] [--eqeq] [--atoms LIST] [--esp-type 1|2] [--fit-radii 1|2] [--mk-density D] [--mk-layers a,b,..] [--chelpg-spacing B] [--chelpg-extension B] [--resp-one-stage] [--resp-grid 1|2] [--resp-eqv 0|2] [--resp-eqv-file F] [--resp-chgcons-file F] [--cmbis-grid Q] [--cmbis-constraint N] [--cmbis-dblint] [--cmbis-plot FILE] [--cmbis-mpl] [--pbc-grid 1] [--pbc-spacing 0.2] [--out FILE] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
                "  openmtf orbcomp <file> --method 1|2|3|4|5|6|8|9|10|100 [--orbitals 1,2] [--loba-threshold P] [--mloba] [--frag1 ...] [--frag2 ...] [--atmrad DIR] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
                "  openmtf chgint <file.chg> --frag1 LIST --frag2 LIST [--json | --json-envelope | --json-legacy]\n"
                "  openmtf aom <file> [--out AOM.txt] [--pbc-spacing S] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
                "  openmtf bondorder <file> --method 1|2|3|4|5|6|7|8|10|11|20 [--atoms ...] [--bod-mode 1-4] [--bod-file F] [--bod-energy 0|1|2] [--bod-fock F] [--bod-out NAdOs.mwfn] [--ibsi-grid 1-5] [--ibsi-igm 1|2|-1] [--orbital K] [--out bndmat.txt] [--mcbo-type 0|1|2] [--frag1 ...] [--frag2 ...] [--pbc-spacing S] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
                "  openmtf nbo <NBO-output> [--json | --json-envelope | --json-legacy]\n"
                 "  openmtf excitation <Gaussian/ORCA/plain-text-output> [--details] [--wfn FILE] [--state N] [--tdm] [--nto] [--tdm-type 1|2] [--tdm-out tdmat.txt] [--nto-out NTO.mwfn]\n"
                 "                  [--delta-r] [--delta-r-out delta_r.txt] [--dipole-decomp] [--transdip-out transdip.txt] [--trdip-out trdipcontri.txt]\n"
                 "                  [--dipole-type electric|magnetic] [--state2 N] [--atom-dipole-matrix] [--state-dipoles] [--ground-only]\n"
                 "                  [--natural-orbitals] [--no-threshold 0.01] [--g-factor ecd|cpl]\n"
                 "                  [--ifct] [--ifct-out IFCT.txt] [--cts] [--frag LIST ...]\n"
                 "                  [--transcharge] [--major-transitions] [--major-threshold 5] [--major-out FILE]\n"
                 "                  [--lambda] [--lambda-out lambda.txt] [--lambda-threshold 0]\n"
                 "                  [--ghost-hunter] [--ghost-grid-quality 1] [--ghost-aug3d 6] [--ghost-cross-threshold 0.01]\n"
                 "                  [--ghost-nthreads 1] [--ghost-cubes] [--ghost-out ghost_hunter.txt]\n"
                 "                  [--hole-electron] [--he-cubes all|LIST] [--he-magnetic] [--he-coulomb] [--he-out hole_electron.txt]\n"
                 "                  [--he-mo] [--he-basis] [--he-atoms mulliken|hirshfeld] [--he-threshold 0.5]\n"
                 "                  [--set-coeff 'I->J=C' ...] [--pairs C] [--export-state FILE] [--tdm-symmetrize none|mean|sqrt2]\n"
                 "                  [--transition-matrix 1-4] [--tm-spin total|alpha|beta] [--tm-hydrogens] [--tm-normalize]\n"
                 "                  [--ct] [--ct-cubes]   (--ct: the input is a density-difference grid file)\n"
                  "                  [--density-polarization] [--charge x,y,z,q ...] [--polar-spacing 0.2] [--polar-aug3d 6]\n"
                  "                  [--polar-state 1] [--polar-nthreads 1] [--polar-cubes] [--polar-out density_polarization.txt]\n"
                 "                  [--json | --json-envelope | --json-legacy]\n"
                  "  openmtf spectrum <Gaussian/ORCA/BDF/CP2K/plain-text-file> --type ir|raman|uv-vis|ecd|vcd|roa|nmr\n"
                  "                [--broadening lorentzian|gaussian|pseudo-voigt] [--fwhm X] [--gaussian-weight 0.5]\n"
                  "                [--scale X] [--shift X] [--points 3000] [--xlow X --xhigh X]\n"
                  "                [--unit cm-1|ev|nm|1000cm-1|ppm] [--rotatory-form length|velocity] [--roa-type 1-6]\n"
                  "                [--incident-frequency 1] [--curve-out spectrum_curve.txt] [--line-out spectrum_line.txt]\n"
                  "                [--transition-out transinfo.txt] [--uv-direction 0-7] [--uv-vector X,Y,Z]\n"
                  "                [--contributions] [--contribution-threshold X] [--contribution-out spectrum_contributions.txt]\n"
                  "                [--element E] [--shift-mode shielding|reference|scaling] [--reference X] [--slope X]\n"
                  "                [--intercept X] [--degeneracy X] [--weight X] [--mix FILE=WEIGHT ...]\n"
                  "                [--no-normalize-mix] [--curve-all-out curveall.txt] [--json | --json-envelope | --json-legacy]\n"
                "  openmtf dos <file> [--type dos|cohp|ldos|ldos-line|pes] [--unit au|ev] [--spin alpha|beta|both]\n"
                "                [--broadening lorentzian|gaussian|pseudo-voigt] [--gaussian-weight 0.5] [--fwhm X] [--scale X] [--shift X|homo]\n"
                "                [--xlow X] [--xhigh X] [--points 3000] [--method mulliken|scpa|hirshfeld|becke] [--frag LIST ...]\n"
                "                [--frag-basis LIST ...] [--frag-mo LIST ...] [--no-opdos] [--opdos-nearest] [--degeneracy EV]\n"
                "                [--set energy|occ|strength|fwhm:LIST:VALUE ...] [--fock-file F] [--lowdin] [--point X Y Z]\n"
                "                [--from X Y Z --to X Y Z] [--line-points 200] [--levels] [--curve-out F] [--line-out F] [--levels-out F]\n"
                "                [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
                "  openmtf polar <file> [--type parse|sos|vectors|density|inputs] [--order alpha|beta|gamma|delta]\n"
                "                [--task 1-7] [--unit au|si|esu] [--frequency K] [--shg] [--hrs-angle DEG] [--tensors]\n"
                "                [--freq W1,W2,...[nm]] [--states N] [--scan-states] [--states-step N] [--scan-freq A,B,STEP] [--freq-file F]\n"
                "                [--scan-w1 A,B,N --scan-w2 A,B,N] [--levels N|N,M|N-M]\n"
                "                [--structure F] [--sphere-radius R] [--sphere-points 600] [--arrow-scale 0.015] [--arrow-radius 0.025]\n"
                "                [--vector-scale 0.05] [--vector-radius 0.15] [--no-color] [--longest L]\n"
                "                [--direction x|y|z] [--wfx-dir DIR] [--contribution] [--grid-quality 1-3] [--grid-n NX,NY,NZ]\n"
                "                [--grid-spacing S] [--cube-out F] [--charge Q] [--multiplicity M] [--nthreads N]\n"
                "                [--json | --json-envelope | --json-legacy]\n"
                "  openmtf weak <file> --option 1|2|4|5 [--grid-quality 1-3] [--scatter] [--cubes] [--set-within lo,hi,v]\n"
                "                [--set-outside lo,hi,v] [--restore] [--screen-covalent] [--f2-range lo,hi] [--nthreads N]\n"
                "                [--json | --json-envelope | --json-legacy]\n"
                "  openmtf igm <file> --type 1|-1|2 --frag LIST [--frag LIST ...] [--sl2r 1|2] [--grid-quality 1-3] [--vdwscl S]\n"
                "                [--screen-intra lo,hi] [--set-dg lo,hi,v] [--set-dginter lo,hi,v] [--scatter] [--cubes]\n"
                "                [--pairs i,j] [--pair-grid 1-5] [--pdb] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
                "                (main menu 20 -> 10/-10/11)\n"
                "  openmtf aigm <traj.xyz> --type 1|-1 --frag LIST --frag LIST [...] [--frames first,last] [--grid-quality 1-3]\n"
                "                [--vdwscl S] [--scatter] [--cubes] [--avgrdg] [--tfi] [--std] [--nthreads N] [--json | --json-envelope | --json-legacy]   (main menu 20 -> 12/-12)\n"
                "  openmtf anci <traj.xyz> [--frames first,last] [--grid-quality 1-3] [--scatter] [--cubes] [--tfi] [--avgdens]\n"
                "                [--nthreads N] [--json | --json-envelope | --json-legacy]   (main menu 20 -> 3)\n"
                "  openmtf vdwpot <file> [--probe Z] [--grid-quality 1-3] [--cubes] [--nthreads N] [--json | --json-envelope | --json-legacy]   (main menu 20 -> 6)\n"
                "  openmtf fuzzy <file> --task 1|2|3|33|4|44|5|6|7|8|9|10|11|12|13|101|99|102|103|104 [--partition 1-5] [--radius -1|1|2|3|4]\n"
                "                [--radius-set Z,R] [--becke-iter N] [--aom-grid 1|2] [--atoms LIST] [--flu-ref Z1,Z2,V] [--func N]\n"
                "                [--orbital k] [--user N] [--user-par NAME=VALUE]... [--frag1 LIST] [--frag2 LIST] [--ring LIST]... [--set LIST]... [--orbitals LIST]\n"
                "                [--info 1|2|3] [--free Z=path]... [--to-file] [--atomwfn DIR] [--atmrad DIR] [--all-orbitals] [--ispecial2]\n"
                "                [--radpot N --sphpot N --radcut R] [--no-auto-grid] [--no-files] [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
                "                [--pbc-spacing S] [--pbc-partition-spacing S] [--fom-mayer T]   (main menu 15)\n"
                "  openmtf topo <file> [actions in menu order]   (main menu 2; also --nthreads N, --json | --json-envelope | --json-legacy):\n"
                "                --func N [--orbital k --user N --user-par NAME=VALUE --iri-type 1|2 first] --cps-full\n"
                "                --set name=value --restore-defaults --search-atoms LIST --search-frags L1 L2 --search 2|3|4|5\n"
                "                --start x,y,z[,A] --start-atoms i[,j] --start-file F --sphere center|all|LIST --paths 8|9\n"
                "                --summary --cp-summary b|a --cps-txt --load-cps F --add-cp x,y,z,t --delete-cps MODE[:ARGS]\n"
                "                --cpprop N --paths-summary --path-detail N --delete-paths LIST --paths-txt --load-paths F\n"
                "                --retain L1 L2 y|n --bpcp --surfaces N --surpath N --shannon LIST --curvature P DIR --measure SPEC\n"
                "  openmtf basin <file> [actions in menu order]  (main menu 17; also --nthreads N, --json | --json-envelope | --json-legacy):\n"
                "                --method 1|2|3 --minima --clus-value PCT [--user N --user-par NAME=VALUE before --gen, --integrate, --mixed]\n"
                "                --clus-dist N --lowval 1|2|3 [grid: --grid-mode 1-8 --grid-ext 1:D|2:S|3:ISO --spacing D\n"
                "                --counts nx,ny,nz --origin x,y,z --step dx,dy,dz --center x,y,z[,A]|aI[,aJ] --lengths a,b,c]\n"
                "                --gen FUNC [--orbital k first] --regen --load --cluster LIST --info --info-nosort --measure SPEC\n"
                "                --attfile 1-4 --cubes a|LIST:IGRID|b:MONO:DI|c:LIST:VAL --export --integrate FUNC|0|-1:F.cub\n"
                "                --multipoles N|-1|-2 --lidi 1|2[:y] --bom 1|2 --aom 1|2 --mixed 1|2|3:FUNC --mixed-multipoles [y]\n"
                "                --extbasin A:B[,A:B] --help-helv LIST[:ELF:RHO] --orbcomp Q[;Q...] --elf-labels\n"
                "                --centers-from basinana.txt (option 3 expansion centers of another session)\n"
                "                --aim-charges QUALITY [--chg] --aim-di QUALITY\n"
                "  openmtf surface <file> [actions in menu order]  (main menu 12; also --nthreads N, --json | --json-envelope | --json-legacy):\n"
                "                --surface 1:ISO|2:FUNC:ISO|5:ATOMS|6:ATOMS|10:CUBE:ISO\n"
                "                [--orbital k --user N --user-par NAME=VALUE first] --mapped N[:ARG] (3:file.chg, 5:d, 6:n,start,inc, -1 user-defined) --spacing D --vdw-scale S\n"
                "                --toggle-elim [CRIT] --nbisec N --analyze | --analyze-nomap; post-processing: --surf-cube\n"
                "                --extrema-txt --extrema-pdb --discard-min R --discard-max R --vtx-pdb [S] --vtx-pdb-conect [S]\n"
                "                --vtx-txt --vtx-pqr --area-range FRAG;lo,hi;n[;unit] --dist SPEC --atom-props [y] --frag-props LIST[:y]\n"
                "                --mapfunc-cube --extreme-area type,idx,crit --surf-basins --tri-pdb --discard-ext T:LIST\n"
                "                --merge-ext T:LIST --contact-in LIST[:EL] --contact-out LIST[:EL] --contacts [files] --element-contacts\n"
                "  openmtf gridproc <grid-file> --option 0-20 [--value V] [--value2 V] [--range a,b] [--range2 a,b] [--file2 F]\n"
                "                [--calc 1-22] [--var X|Y|Z] [--atoms LIST] [--frag1 LIST] [--frag2 LIST] [--points 9 numbers]\n"
                "                [--tol T] [--no-project] [--region 0-3] [--vrange a,b] [--cyl 7 numbers] [--sphere 4 numbers]\n"
                "                [--dir X|Y|Z] [--interp curve,pos] [--fractions a,b,c] [--wrap] [--dup n1,n2,n3] [--dup-atoms]\n"
                "                [--export out.cub] [--vasp-second] [--chg-density] [--locpot-esp] [--locpot-au]\n"
                "                [--nthreads N] [--json | --json-envelope | --json-legacy]   (main menu 13; lengths in Angstrom as in the original prompts)\n"
                "  openmtf geom <file> [actions in menu order]  (structure files and main menu 26/25): --export-xyz|pdb|cif F\n"
                "                --size --size-pdb --mpp --ring --fragdist --avgbond --bla --props --point-report --distmap --mcvol --free-region --cavity\n"
                "                --homa ACTS; operations: --translate --center --rotate --apply-matrix --align --mirror --invert\n"
                "                --plane --scale --reorder --add-atom --remove --crop --connect --restore; cells: --set-cell\n"
                "                --supercell --whole --scale-cell --wrap --translate-axes --center-cell --extract --boundary\n"
                "                --swap-axes --orthocell --transform-cell --primcell --slab --hetero --displace SPEC --eda-ff\n"
                "                --connmat --export-xyz F --export-pdb F --export-cif F [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
                "                (argument syntax: geometry.hpp)\n"
                "  openmtf modwfn <file> [actions in order]  (main menu 6, 100/200/300/1000 items, 19): --write-wfn|fch|mwfn F\n"
                "                --list-gtf --list-basis --list-orb --orb --cmat --pmat --intmat --fock --fock-export; edits:\n"
                "                --keep-atoms --drop-atoms --swap-gtf --gtf-center|type|exp|coef --set-coef --occ --orbtype --energy\n"
                "                --swap-orb --ene-occ --translate --translate-dup --rotate-xyz --zero-inner --irrep --invert\n"
                "                --split-spin --aufbau; orbital tools: --ab-overlap --orb-centroid --biortho --orb-energy\n"
                "                --lowdin-occ --fch-no --orb-int --combine --intermol-ovlp --orb-corres --coul-exc --atm-bond-dip\n"
                "                --multipole --orb-as-basis --frag-nucatt --swap-occ-ene --edf-info --sanity --hf-energy --gtf-eri\n"
                "                --orb-eri --promol-wfn --orbloc KEYS --eda-sbl --export-xyz F --fod --gtf-type T --gtf-exp E --gtf-coef C\n"
                "                --write-wfn F --write-fch F --write-mwfn F [--nthreads N] [--json | --json-envelope | --json-legacy]\n"
                "                (argument syntax: modwfn.hpp, orbtools.hpp, orbloc.hpp)\n"
                "  openmtf export <file> --format pdb|pqr|pdb-boundary|xyz|chg|cml|cif|gro|poscar|wfx|wfn|molden|fch|mwfn|mkl|47|cp2k-overlap|gjf|gamess|nwchem|mopac|mrcc|cfour|molpro|molcas|qchem|dalton|qe|orca|psi4|cp2k|bndmat-gjf\n"
                "                --out F [--orca] [--bohr] [--fock gen|FILE] [--date TEXT] [--mwfn-matrices 0|1|2]\n"
                "                [--zmat 0|1|2] [--guess] [--custom Q,M,ATOMS] [--bq Q,M,ATOMS] [--template FILE]\n"
                "                [--mopac KEYS] [--dalton-guess N] [--mol-out FILE] [--bndmat FILE] [--orca-input KEYS]\n"
                "                [--psi4 KEYS] [--cp2k KEYS] [--nthreads N] [--json | --json-envelope | --json-legacy] (100 -> 2 file writers)\n"
                "  openmtf scfmon <Gaussian output> [--last N] [--nthreads N] [--json | --json-envelope | --json-legacy]   (100 -> 6 SCF convergence table)\n"
                "  openmtf adndp <NBO-output> --actions \"A;B;...\" [--nthreads N] [--json | --json-envelope | --json-legacy]   (main menu 14; actions: adndp.hpp)\n"
                "  openmtf cdft <file> --actions \"A;B;...\" [--nthreads N] [--json | --json-envelope | --json-legacy]   (main menu 22; actions: cdft.hpp)\n"
                "  openmtf other <file> --actions \"A;B;...\" [--nthreads N] [--json | --json-envelope | --json-legacy]  (100/200/300 analyses of P6 M7; actions: otherfunc.hpp)\n"
                "                actions: hfforce corridx ei=I,J fermi=.. sphrad moment=.. sdi=.. cvb=D,H,A rdf=.. intdiff2=.. intdiffabs=..\n"
                "                fukui-shannon=FILE2 fukui-shannon-grid ked intpt=y|n atmrad multicube=.. lolipop=.. orbfit=.. scatter=..\n"
                "                stm=.. fitfunc=.. domain=.. mcbo-search=N|THRES ringring=.. ringrot=.. fitatm=..  (syntax: otherfunc.hpp)\n"
                "  openmtf etsnocv <complex> --frags \"F1;F2;...\" --actions \"A;B;...\" [--nthreads N] [--json | --json-envelope | --json-legacy]   (main menu 23; actions: ets_nocv.hpp)\n"
                "  openmtf cda <complex> --frags \"F1;F2;...\" --actions \"A;B;...\" [--nthreads N] [--json | --json-envelope | --json-legacy]   (main menu 16; actions: cda.hpp)\n"
                "  --nthreads N: number of threads, default 1; 0 = number of physical cores (OMP_NUM_THREADS is not used)\n");
}

std::string g17(double x) {
  char b[40];
  std::snprintf(b, sizeof b, "%.17g", x);
  return b;
}

std::string json_str(const std::string& s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '"' || c == '\\') o += '\\';
    if (static_cast<unsigned char>(c) < 0x20) {
      char b[8];
      std::snprintf(b, sizeof b, "\\u%04x", c);
      o += b;
      continue;
    }
    o += c;
  }
  return o + "\"";
}

std::string json_num(double x) { return std::isfinite(x) ? g17(x) : "null"; }
std::string json_vec3(const Vec3& v) { return "[" + json_num(v[0]) + "," + json_num(v[1]) + "," + json_num(v[2]) + "]"; }

std::string strf(const char* fmt, ...) {
  char b[512];
  va_list ap;
  va_start(ap, fmt);
  std::vsnprintf(b, sizeof b, fmt, ap);
  va_end(ap);
  return b;
}

// Output of the P4 subcommands (aigm, anci, vdwpot, igm, weak, gridproc, topo, basin, surface): the screen text is
// printed as it comes, or with --json collected into one object {"command", "report" (the screen text), "files"
// (written, in order), the command's structured results}; an error then gives {"command", "error", "report"}.
struct CliOutput {
  bool json = false;
  std::string command, text, fields;
  std::vector<std::string> files;
  void print(const std::string& s) {
    if (json) text += s;
    else std::fputs(s.c_str(), stdout);
  }
  void file(const std::string& path, const std::string& content) {
    std::ofstream o(path);
    if (!o) throw std::runtime_error("cannot write " + path);
    o << content;
    files.push_back(path);
  }
  void add(const std::string& key, const std::string& json_value) { fields += "," + json_str(key) + ":" + json_value; }
  void add_grid(const Vec3& org, const Vec3& step, int nx, int ny, int nz) {
    add("grid", "{\"origin_bohr\":" + json_vec3(org) + ",\"spacing_bohr\":" + json_vec3(step) + ",\"n\":[" +
                    std::to_string(nx) + "," + std::to_string(ny) + "," + std::to_string(nz) + "]}");
  }
  std::string files_json() const {
    std::string s = "[";
    for (size_t i = 0; i < files.size(); ++i) s += (i ? "," : "") + json_str(files[i]);
    return s + "]";
  }
  int finish() {
    if (json)
      std::fputs(("{\"command\":" + json_str(command) + ",\"report\":" + json_str(text) + ",\"files\":" + files_json() +
                  fields + "}\n").c_str(), stdout);
    return 0;
  }
  int fail(const std::string& msg) {
    std::fprintf(stderr, "%s\n", msg.c_str());
    if (json)
      std::fputs(("{\"command\":" + json_str(command) + ",\"error\":" + json_str(msg) + ",\"report\":" + json_str(text) +
                  ",\"files\":" + files_json() + "}\n").c_str(), stdout);
    return 1;
  }
};
CliOutput g_out;

int cmd_info(const Wavefunction& w, bool json, bool with_coef, bool envelope) {
  const auto result = run_info(w, with_coef);
  if (envelope)
    std::fputs(render_json(result, JsonMode::envelope).c_str(), stdout);
  else if (json)
    std::fputs(render_json(result, JsonMode::legacy).c_str(), stdout);
  else
    std::fputs(render_text(result).c_str(), stdout);
  return 0;
}

// T4: orthonormality of the orbitals in the file's basis. Pass criterion per orbital pair (same spin):
//   |M_ij - delta_ij| <= B_ij,  M = C S C^T, with the first-order worst-case effect of the print rounding of every
//   number the file gives:
//   B = dC |S C^T| + |C S| dC^T                                   (MO coefficients)
//     + sum_p eps_a(p) |C (dS/da_p) C^T| + eps_d(p) |C (dS/dd_p) C^T|   (exponents a_p, contraction coefs d_p)
//     + 1e-12                                                      (floor for integral accuracy)
//   dS/dx by central differences of the libcint overlap. Print precisions:
//   fch/fchk/mwfn: 1PE16.8 (9 significant digits) -> relative 5e-9 for MO coefs, exponents, contraction coefs;
//   molden (ORCA orca_2mkl): MO coefs 12 decimals -> abs 5e-13; exponents and contraction coefs 10 decimals -> abs 5e-11.
int cmd_orthonorm(const Wavefunction& w, bool json, bool envelope) {
  const auto result = run_orthonorm(w);
  if (envelope)
    std::fputs(render_json(result, JsonMode::envelope).c_str(), stdout);
  else if (json)
    std::fputs(render_json(result, JsonMode::legacy).c_str(), stdout);
  else
    std::fputs(render_text(result).c_str(), stdout);
  return 0;
}

std::vector<Vec3> read_points(const std::string& f) {
  std::ifstream in(f);
  if (!in) throw std::runtime_error("cannot open points file " + f);
  std::vector<Vec3> pts;
  std::string line;
  while (std::getline(in, line)) {
    for (char& c : line)
      if (c == ',') c = ' ';
    std::istringstream ss(line);
    Vec3 p;
    if (ss >> p[0] >> p[1] >> p[2]) pts.push_back(p);
  }
  return pts;
}

int cmd_point(const Wavefunction& w, std::vector<Vec3> pts, double unit, int deriv, const std::vector<int>& orbs1,
              int nthreads, bool json, bool envelope) {
  const auto result = run_point(w, std::move(pts), unit, deriv, orbs1, nthreads);
  if (envelope)
    std::fputs(render_json(result, JsonMode::envelope).c_str(), stdout);
  else if (json)
    std::fputs(render_json(result, JsonMode::legacy).c_str(), stdout);
  else
    std::fputs(render_text(result).c_str(), stdout);
  return 0;
}

// Fortran Ew.d output (0.ddddE+xx; 3-digit exponents drop the 'E' as Fortran does), right-justified to width w
std::string fortran_E(double x, int w, int d) { return detail::fmt_E(x, w, d); }  // Fortran Ew.d

int cmd_integrate(const Wavefunction& w, int func, const FuncParams& par, int radpot, int sphpot, double radcut,
                  int nthreads, bool json, bool envelope) {
  const auto result = run_integrate(w, func, par, radpot, sphpot, radcut, nthreads);
  if (envelope)
    std::fputs(render_json(result, JsonMode::envelope).c_str(), stdout);
  else if (json)
    std::fputs(render_json(result, JsonMode::legacy).c_str(), stdout);
  else
    std::fputs(render_text(result).c_str(), stdout);
  return 0;
}

int cmd_intgrid(const Wavefunction& w, int radpot, int sphpot, double radcut, int nthreads, const std::string& out) {
  const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, nthreads);
  std::FILE* f = out.empty() ? stdout : std::fopen(out.c_str(), "w");
  if (!f) throw std::runtime_error("cannot open " + out);
  for (size_t o = 0; o < g.pts.size(); ++o)  // outBeckeintpt: (i6,5E16.8)
    std::fprintf(f, "%6d%s%s%s%s%s\n", g.atom[o] + 1, fortran_E(g.pts[o][0], 16, 8).c_str(),
                 fortran_E(g.pts[o][1], 16, 8).c_str(), fortran_E(g.pts[o][2], 16, 8).c_str(),
                 fortran_E(g.w_grid[o], 16, 8).c_str(), fortran_E(g.w_becke[o], 16, 8).c_str());
  if (f != stdout) std::fclose(f);
  return 0;
}

std::string detail_F(double x) {  // f10.5
  char b[32];
  std::snprintf(b, sizeof b, "%10.5f", x);
  return b;
}

std::vector<double> parse_list(std::string s) {  // "1,2,3" or "1 2 3"
  for (char& c : s)
    if (c == ',' || c == 'A' || c == 'a') c = ' ';
  std::istringstream ss(s);
  std::vector<double> v;
  double x;
  while (ss >> x) v.push_back(x);
  return v;
}

Vec3 vec3_arg(const std::string& s, double unit) {  // "x,y,z" in Bohr, or with an A/a suffix in Angstrom
  auto v = parse_list(s);
  if (v.size() != 3) throw std::invalid_argument("expected x,y,z: " + s);
  const bool suffix_angstrom = s.find_first_of("Aa") != std::string::npos;
  const double f = suffix_angstrom ? 1.0 / kBohrToAngstrom : unit;
  Vec3 r{v[0] * f, v[1] * f, v[2] * f};
  return r;
}

FuncParams func_params(const Wavefunction& w, int func, int orbital1, FuncParams fpar) {
  if (!is_real_space_func(func)) throw std::invalid_argument("--func must be 1..25, 44 or 100");
  if (func == 4 || func == 44) {
    if (orbital1 < 1 || orbital1 > w.nmo()) throw std::invalid_argument("--orbital out of range");
    fpar.orbital = orbital1 - 1;
  }
  return fpar;
}

std::string num_json(double x) {  // JSON number; non-finite as NaN/Infinity (accepted by Python's json)
  if (std::isnan(x)) return "NaN";
  if (std::isinf(x)) return x > 0 ? "Infinity" : "-Infinity";
  return g17(x);
}

int cmd_func(const Wavefunction& w, std::vector<Vec3> pts, double unit, int func, const FuncParams& par, int nthreads,
             bool json, bool envelope) {
  const auto result = run_func(w, std::move(pts), unit, func, par, nthreads);
  if (envelope)
    std::fputs(render_json(result, JsonMode::envelope).c_str(), stdout);
  else if (json)
    std::fputs(render_json(result, JsonMode::legacy).c_str(), stdout);
  else
    std::fputs(render_text(result).c_str(), stdout);
  return 0;
}

int cmd_point_report(const Wavefunction& w, Vec3 p, PointReportOptions opt, bool json) {
  const PointReport r = point_report(w, p, opt);
  if (!json) {
    std::fputs(format_point_report(r, opt).c_str(), stdout);
    return 0;
  }
  auto arr3 = [](const auto& v) {
    return "[" + g17(v[0]) + "," + g17(v[1]) + "," + g17(v[2]) + "]";
  };
  auto mat3 = [](const Eigen::Matrix3d& m) {
    std::string s = "[";
    for (int i = 0; i < 3; ++i) {
      if (i) s += ",";
      s += "[" + g17(m(i, 0)) + "," + g17(m(i, 1)) + "," + g17(m(i, 2)) + "]";
    }
    return s + "]";
  };
  std::printf("{\"rho\":%s,\"rho_alpha\":%s,\"rho_beta\":%s,\"spin\":%s,"
              "\"kinetic_g\":%s,\"kinetic_g_xyz\":%s,\"kinetic_k\":%s,\"potential_energy\":%s,"
              "\"energy_density\":%s,\"laplacian\":%s,\"elf\":%s,\"lol\":%s,\"info_entropy\":%s,"
              "\"iri\":%s,\"rdg\":%s,\"rdg_promol\":%s,\"sign_l2_rho\":%s,\"sign_l2_rho_promol\":%s,"
              "\"pair\":%s,\"source\":%s,\"orbital_value\":%s,\"alie\":%s,\"vdw\":%s,"
              "\"delta_g_promol\":%s,\"delta_g_hirshfeld\":%s,\"user_function\":1,"
              "\"esp_nuclear\":%s,\"esp_electrons\":%s,\"esp_total\":%s,\"esp_total_skip\":%s,"
              "\"grad\":%s,\"hess\":%s,\"hessian_eigenvalues\":%s,\"hessian_eigenvectors\":%s,"
              "\"hessian_determinant\":%s,\"ellipticity\":%s,\"eta\":%s,\"stiffness\":%s,"
              "\"stress\":%s,\"stress_eigenvalues\":%s,\"stress_eigenvectors\":%s,"
              "\"stress_stiffness\":%s,\"stress_polarizability\":%s}\n",
              num_json(r.rho).c_str(), num_json(r.rho_alpha).c_str(), num_json(r.rho_beta).c_str(),
              num_json(r.spin).c_str(), num_json(r.kinetic_g).c_str(),
              ("[" + g17(r.kinetic_g_xyz[0]) + "," + g17(r.kinetic_g_xyz[1]) + "," + g17(r.kinetic_g_xyz[2]) + "]").c_str(),
              num_json(r.kinetic_k).c_str(), num_json(r.potential_energy).c_str(),
              num_json(r.energy_density).c_str(), num_json(r.laplacian).c_str(), num_json(r.elf).c_str(),
              num_json(r.lol).c_str(), num_json(r.info_entropy).c_str(), num_json(r.iri).c_str(),
              num_json(r.rdg).c_str(), num_json(r.rdg_promol).c_str(), num_json(r.sign_l2_rho).c_str(),
              num_json(r.sign_l2_rho_promol).c_str(), num_json(r.pair).c_str(), num_json(r.source).c_str(),
              num_json(r.orbital_value).c_str(), num_json(r.alie).c_str(), num_json(r.vdw).c_str(),
              num_json(r.delta_g_promol).c_str(), num_json(r.delta_g_hirshfeld).c_str(),
              num_json(r.esp_nuclear).c_str(), num_json(r.esp_electrons).c_str(), num_json(r.esp_total).c_str(),
              num_json(r.esp_total_skip).c_str(), arr3(r.selected.grad).c_str(), mat3(r.selected.hess).c_str(),
              arr3(r.hessian_eigenvalues).c_str(), mat3(r.hessian_eigenvectors).c_str(),
              num_json(r.hessian_determinant).c_str(), num_json(r.ellipticity).c_str(), num_json(r.eta).c_str(),
              num_json(r.stiffness).c_str(), mat3(r.stress).c_str(), arr3(r.stress_eigenvalues).c_str(),
              mat3(r.stress_eigenvectors).c_str(), num_json(r.stress_stiffness).c_str(),
              num_json(r.stress_polarizability).c_str());
  return 0;
}

std::string vec_json(const Eigen::VectorXd& v) {
  std::string s = "[";
  for (Eigen::Index i = 0; i < v.size(); ++i) s += (i ? "," : "") + num_json(v(i));
  return s + "]";
}
std::string mat_json(const Eigen::MatrixXd& m) {
  std::string s = "[";
  for (Eigen::Index i = 0; i < m.rows(); ++i) {
    if (i) s += ",";
    s += "[";
    for (Eigen::Index j = 0; j < m.cols(); ++j) s += (j ? "," : "") + num_json(m(i, j));
    s += "]";
  }
  return s + "]";
}
Fragment fragment_arg(const std::string& s) {
  // Multiwfn str2arr syntax: comma-separated indices and ranges, e.g. 1,3-6,8
  Fragment f;
  std::stringstream ss(s);
  std::string tok;
  while (std::getline(ss, tok, ',')) {
    if (tok.empty()) continue;
    const size_t dash = tok.find('-', 1);
    try {
      size_t used = 0;
      const int a = std::stoi(tok, &used);
      if (dash == std::string::npos) {
        if (used != tok.size() || a < 1) throw std::invalid_argument("");
        f.push_back(a);
      } else {
        const int b = std::stoi(tok.substr(dash + 1), &used);
        if (used != tok.size() - dash - 1 || a < 1 || b < a) throw std::invalid_argument("");
        for (int k = a; k <= b; ++k) f.push_back(k);
      }
    } catch (const std::exception&) {
      throw std::invalid_argument("fragment indices must be positive integers or ranges such as 3-6: " + tok);
    }
  }
  return f;
}

int cmd_nbo(const std::string& file, bool json) {
const NaoInfo info = read_nbo_output(file);
    if (!json) {
      std::printf("NBO output: %d atoms, %d NAOs, %d MOs, %s\n", info.natoms, info.nnao, info.nmo,
                  info.open_shell ? "open shell" : "closed shell");
      for (int i = 0; i < info.nnao; ++i)
        std::printf("%5d %-2s %5d %-4s %-3s %-4s occ=%12.6f\n", i + 1,
                    info.symbol[static_cast<size_t>(i)].c_str(), info.center[static_cast<size_t>(i)] + 1,
                    info.type[static_cast<size_t>(i)].c_str(), info.set[static_cast<size_t>(i)].c_str(),
                    info.shell[static_cast<size_t>(i)].c_str(), info.occupancy[static_cast<size_t>(i)][0]);
    } else {
      std::string o = "{\"natoms\":" + std::to_string(info.natoms) + ",\"nnao\":" + std::to_string(info.nnao) +
                      ",\"nmo\":" + std::to_string(info.nmo) + ",\"open_shell\":" +
                      (info.open_shell ? "true" : "false") + ",\"naos\":[";
      for (int i = 0; i < info.nnao; ++i) {
        if (i) o += ",";
        o += "{\"index\":" + std::to_string(i + 1) + ",\"symbol\":" + json_str(info.symbol[static_cast<size_t>(i)]) +
             ",\"atom\":" + std::to_string(info.center[static_cast<size_t>(i)] + 1) +
             ",\"type\":" + json_str(info.type[static_cast<size_t>(i)]) +
             ",\"set\":" + json_str(info.set[static_cast<size_t>(i)]) +
             ",\"shell\":" + json_str(info.shell[static_cast<size_t>(i)]) +
             ",\"occupancy\":" + g17(info.occupancy[static_cast<size_t>(i)][0]) + "}";
      }
      o += "],\"dmnao\":" + mat_json(info.dmnao) + ",\"naomo\":" + mat_json(info.naomo);
      if (info.open_shell) o += ",\"dmnao_alpha\":" + mat_json(info.dmnao_alpha) +
                                ",\"dmnao_beta\":" + mat_json(info.dmnao_beta) +
                                ",\"naomo_beta\":" + mat_json(info.naomo_beta);
      if (info.aonao.size()) o += ",\"aonao\":" + mat_json(info.aonao);
      std::printf("%s}\n", o.c_str());
    }
    return 0;
  }

}  // namespace

// Main menu 20 options 12 / -12 (aIGM, amIGM) on a multi-frame .xyz trajectory. Fragments: repeated --frag LIST ("c" =
// atoms not in the previous fragments). Outputs: --scatter (2), --cubes (3: avgdg_inter.cub, avgsl2r.cub), --avgrdg (4),
// --tfi (5: thermflu.cub), --std (8: stddg_inter.cub, TFI_amIGM.cub).
int cmd_aigm(int argc, char** argv) {
  const std::string file = argv[2];
  int quality = 1;
  bool scatter = false, cubes = false, avgrdg = false, tfi = false, stdd = false;
  AigmOptions o;
  std::vector<std::string> frags;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--type") o.type = std::stoi(next());
    else if (a == "--frag") frags.push_back(next());
    else if (a == "--frames") {
      const auto v = parse_list(next());
      if (v.size() != 2) throw std::invalid_argument("--frames needs first,last");
      o.first = static_cast<int>(v[0]);
      o.last = static_cast<int>(v[1]);
    } else if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--vdwscl") o.vdw_scale = std::stod(next());
    else if (a == "--nthreads") o.nthreads = resolve_nthreads(std::stoi(next()));
    else if (a == "--scatter") scatter = true;
    else if (a == "--cubes") cubes = true;
    else if (a == "--avgrdg") avgrdg = true;
    else if (a == "--tfi") tfi = true;
    else if (a == "--std") stdd = true;
    else throw std::invalid_argument("unknown option " + a);
  }
  auto write_file = [](const std::string& path, const std::string& text) { g_out.file(path, text); };
  const auto frames = read_xyz_frames(file);
  const int nat = static_cast<int>(frames.front().size());
  for (const std::string& f : frags) {
    std::vector<int> atoms;
    if (f.find('c') != std::string::npos) {
      for (int i = 1; i <= nat; ++i) {
        bool used = false;
        for (const auto& prev : o.fragments) used = used || std::find(prev.begin(), prev.end(), i) != prev.end();
        if (!used) atoms.push_back(i);
      }
      g_out.print(strf("%5d atoms have been selected as fragment%3d\n", static_cast<int>(atoms.size()), static_cast<int>(o.fragments.size() + 1)));
    } else {
      for (int x : fragment_arg(f)) atoms.push_back(x);
    }
    o.fragments.push_back(atoms);
  }
  const AigmResult r = aigm(frames, anci_grid(frames.front(), quality), o);
  g_out.print(r.report);
  const GridSpec& g = r.grid;
  if (g.vectors)  // periodic: setgrid_for_PBC (grid vectors along the cell)
    g_out.print(grid_setup_text(g));
  else
    g_out.print(strf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
                detail::fmt_F(g.dz, 12, 6).c_str()));
  if (scatter) write_file("output.txt", aigm_scatter_text(r));
  if (cubes) {
    write_file("avgdg_inter.cub", aigm_cube_text(r, "avgdg_inter"));
    write_file("avgsl2r.cub", aigm_cube_text(r, "avgsl2r"));
  }
  if (avgrdg) write_file("avgRDG.cub", aigm_cube_text(r, "avgRDG"));
  if (tfi) write_file("thermflu.cub", aigm_tfi_cube_text(frames, r, o.nthreads));
  if (stdd) {
    const auto two = aigm_std_cube_texts(frames, r, o.nthreads);
    write_file("stddg_inter.cub", two.first);
    write_file("TFI_amIGM.cub", two.second);
  }
  g_out.add_grid(g.org, {g.dx, g.dy, g.dz}, g.nx, g.ny, g.nz);
  return g_out.finish();
}

// Main menu 20 option 3 (aNCI) on a multi-frame .xyz trajectory: --scatter (5, output.txt), --cubes (6, avgRDG.cub and
// avgsl2r.cub), --tfi (7, thermflu.cub), --avgdens (9, avgdens.cub).
int cmd_anci(int argc, char** argv) {
  const std::string file = argv[2];
  int quality = 1, nthreads = 1, first = 1, last = 0;
  bool scatter = false, cubes = false, tfi = false, avgdens = false;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--frames") {
      const auto v = parse_list(next());
      if (v.size() != 2) throw std::invalid_argument("--frames needs first,last");
      first = static_cast<int>(v[0]);
      last = static_cast<int>(v[1]);
    } else if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--nthreads") nthreads = resolve_nthreads(std::stoi(next()));
    else if (a == "--scatter") scatter = true;
    else if (a == "--cubes") cubes = true;
    else if (a == "--tfi") tfi = true;
    else if (a == "--avgdens") avgdens = true;
    else throw std::invalid_argument("unknown option " + a);
  }
  auto write_file = [](const std::string& path, const std::string& text) { g_out.file(path, text); };
  const auto frames = read_xyz_frames(file);
  if (last == 0) last = static_cast<int>(frames.size());
  const AnciResult r = anci(frames, anci_grid(frames.front(), quality), first, last, nthreads);
  const GridSpec& g = r.grid;
  g_out.print(strf(" Selected%8d frames, frames from%8d to%8d will be processed\n", last - first + 1, first, last));
  if (g.vectors)  // periodic: setgrid_for_PBC (grid vectors along the cell)
    g_out.print(grid_setup_text(g));
  else
    g_out.print(strf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
                detail::fmt_F(g.dz, 12, 6).c_str()));
  if (scatter) write_file("output.txt", anci_scatter_text(r));
  if (cubes) {
    write_file("avgRDG.cub", anci_cube_text(r, "avgRDG"));
    write_file("avgsl2r.cub", anci_cube_text(r, "avgsl2r"));
  }
  if (tfi) write_file("thermflu.cub", anci_tfi_cube_text(frames, r, nthreads));
  if (avgdens) write_file("avgdens.cub", anci_cube_text(r, "avgdens"));
  g_out.add_grid(g.org, {g.dx, g.dy, g.dz}, g.nx, g.ny, g.nz);
  return g_out.finish();
}

// Main menu 20 option 6: van der Waals potential of a probe atom on a setgrid grid (aug3D = 8); --cubes writes
// repul.cub, disp.cub and vdW.cub.
int cmd_vdwpot(int argc, char** argv) {
  const std::string file = argv[2];
  int quality = 1, probe = 6, nthreads = 1;
  bool cubes = false;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--probe") probe = std::stoi(next());
    else if (a == "--nthreads") nthreads = resolve_nthreads(std::stoi(next()));
    else if (a == "--cubes") cubes = true;
    else throw std::invalid_argument("unknown option " + a);
  }
  const Wavefunction w = read_wavefunction(file);
  const VdwPotentialGrids v = vdw_potential(w, vdw_grid(w, quality), probe, nthreads);
  g_out.print(v.report);
  const GridSpec& g = v.grid;
  if (g.vectors)  // periodic: setgrid_for_PBC (grid vectors along the cell)
    g_out.print(grid_setup_text(g));
  else
    g_out.print(strf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
                detail::fmt_F(g.dz, 12, 6).c_str()));
  if (cubes)
    for (const char* n : {"repul", "disp", "vdW"}) g_out.file(std::string(n) + ".cub", vdw_cube_text(w, v, n));
  g_out.add_grid(g.org, {g.dx, g.dy, g.dz}, g.nx, g.ny, g.nz);
  return g_out.finish();
}

// Main menu 15 (fuzzy atomic space analysis): one task per call; the report goes to stdout, files (AOM.txt, LIDI.txt,
// FOM.txt, intovlp.txt, CLRK.txt, multipole.txt, atom_moment.txt) to the working directory.
int cmd_fuzzy(int argc, char** argv) {
  const std::string file = argv[2];
  FuzzyOptions o;
  FuncParams par;
  int task = 0, func = 1, info = 1;
  bool to_file = false, json = false, write_files = true;
  Fragment frag1, frag2, orbs;
  std::vector<std::vector<int>> rings;
  std::map<int, std::string> free_files;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--task") task = std::stoi(next());
    else if (a == "--partition") o.partition = static_cast<Partition>(std::stoi(next()));
    else if (a == "--pbc-spacing") o.pbc_spacing = std::stod(next());
    else if (a == "--fom-mayer") o.fom_mayer_threshold = std::stod(next());
    else if (a == "--pbc-partition-spacing") o.pbc_partition_spacing = std::stod(next());
    else if (a == "--radius") o.radius_definition = std::stoi(next());
    else if (a == "--radius-set") {  // Z,radius(Angstrom)
      const auto v = parse_list(next());
      if (v.size() != 2) throw std::invalid_argument("--radius-set needs Z,radius");
      o.radius_overrides.push_back({static_cast<int>(v[0]), v[1]});
    } else if (a == "--becke-iter") o.becke_iterations = std::stoi(next());
    else if (a == "--aom-grid") o.aom_grid = std::stoi(next());
    else if (a == "--atoms") o.atoms = fragment_arg(next());
    else if (a == "--flu-ref") {
      const auto v = parse_list(next());
      if (v.size() != 3) throw std::invalid_argument("--flu-ref needs Z1,Z2,value");
      o.flu_references.push_back({static_cast<int>(v[0]), static_cast<int>(v[1]), v[2]});
    } else if (a == "--func") func = std::stoi(next());
    else if (a == "--orbital") par.orbital = std::stoi(next()) - 1;
    else if (a == "--frag1") frag1 = fragment_arg(next());
    else if (a == "--frag2") frag2 = fragment_arg(next());
    else if (a == "--ring" || a == "--set") rings.push_back(fragment_arg(next()));
    else if (a == "--orbitals") orbs = fragment_arg(next());
    else if (a == "--info") info = std::stoi(next());
    else if (a == "--free") {  // Z=path or symbol=path
      const std::string v = next();
      const size_t eq = v.find('=');
      if (eq == std::string::npos) throw std::invalid_argument("--free needs Z=path");
      const std::string k = v.substr(0, eq);
      const int z = std::isdigit(static_cast<unsigned char>(k[0])) ? std::stoi(k) : element_index(k);
      free_files[z] = v.substr(eq + 1);
    } else if (a == "--to-file") to_file = true;
    else if (a == "--atomwfn") o.atomwfn_dir = next();
    else if (a == "--atmrad") o.atmrad_dir = next();
    else if (a == "--all-orbitals") o.all_orbitals = true;
    else if (a == "--ispecial2") o.ispecial2 = true;
    else if (a == "--radpot") o.radpot = std::stoi(next());
    else if (a == "--sphpot") o.sphpot = std::stoi(next());
    else if (a == "--radcut") o.radcut = std::stod(next());
    else if (a == "--no-auto-grid") o.auto_grid = false;
    else if (a == "--nthreads") o.nthreads = resolve_nthreads(std::stoi(next()));
    else if (a == "--no-files") write_files = false;
    else if (a == "--json") json = true;
    else throw std::invalid_argument("unknown option " + a);
  }
  const Wavefunction w = read_wavefunction(file);
  FuzzyResult r;
  switch (task) {
    case 1: r = fuzzy_integrate(w, func, par, o); break;
    case 2: r = fuzzy_multipoles(w, to_file, o); break;
    case 3: r = fuzzy_aom(w, o); break;
    case 33: r = fuzzy_fom(w, frag1, frag2, o); break;
    case 4: r = fuzzy_lidi(w, o); break;
    case 44: r = fuzzy_fragment_lidi(w, frag1, frag2, o); break;
    case 5: r = fuzzy_pdi(w, rings, o); break;
    case 6: r = fuzzy_flu(w, rings, o); break;
    case 7: r = fuzzy_flu_pi(w, orbs, rings, o); break;
    case 8: r = fuzzy_overlap_integrate(w, func, par, o); break;
    case 9: r = fuzzy_clrk(w, o); break;
    case 10: r = fuzzy_plr(w, rings, o); break;
    case 11: r = fuzzy_multicenter_di(w, rings, o); break;
    case 12: r = fuzzy_info_aromaticity(w, info, rings.empty() ? Fragment{} : rings.front(), o); break;
    case 13: r = fuzzy_atomic_volume(w, free_files, o); break;
    case 101: r = fuzzy_hirshfeld_molgrid(w, func, par, o); break;
    case 99: case 102: case 103: case 104: r = fuzzy_information_entropy(w, task, o); break;
    default: throw std::invalid_argument("--task must be 1,2,3,33,4,44,5,6,7,8,9,10,11,12,13,101 or (with --ispecial2) 99,102,103,104");
  }
  if (write_files)
    for (const auto& [name, text] : r.files) {
      std::ofstream f(name);
      if (!f) throw std::runtime_error("cannot write " + name);
      f << text;
    }
  if (!json) {
    std::fputs(r.report.c_str(), stdout);
    return 0;
  }
  auto vec = [](const Eigen::VectorXd& v) {
    std::string s = "[";
    for (Eigen::Index i = 0; i < v.size(); ++i) s += (i ? "," : "") + g17(v(i));
    return s + "]";
  };
  std::string s = "{\"task\":" + std::to_string(task) + ",\"scalars\":[";
  for (size_t i = 0; i < r.scalars.size(); ++i) s += (i ? "," : "") + g17(r.scalars[i]);
  s += "],\"values\":" + vec(r.values) + ",\"files\":[";
  bool first = true;
  for (const auto& kv : r.files) { s += (first ? "" : ",") + json_str(kv.first); first = false; }
  s += "],\"report\":" + json_str(r.report) + "}\n";
  std::fputs(s.c_str(), stdout);
  return 0;
}

// 100 -> 2 file writers: --format pdb|pqr|pdb-boundary|xyz|chg|cml|cif|gro|poscar|wfx|wfn|molden|fch|mwfn|mkl|47
// --out PATH. Options: --orca (mkl: "used for ORCA? y"), --fock gen|FILE (.47 $FOCK: 1 generate from the orbitals,
// 2 a loaded matrix; omitted = 0), --mwfn-matrices 0|1|2, --bohr (cml in Bohr), --date TEXT (molden title date).
int cmd_export(int argc, char** argv) {
  const std::string file = argv[2];
  const Wavefunction w = read_wavefunction(file);
  std::string format, out, fock, date, tmpl, custom, bq, mopac, molout, bndmat, orca_in, psi4_in, cp2k_in;
  bool orca = false, bohr = false, guess = false;
  int mwfn_mat = 0, zmat = 0, dalton_guess = 0;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument(a + " needs a value");
      return argv[++i];
    };
    if (a == "--format") format = next();
    else if (a == "--out") out = next();
    else if (a == "--orca") orca = true;
    else if (a == "--bohr") bohr = true;
    else if (a == "--fock") fock = next();
    else if (a == "--date") date = next();
    else if (a == "--mwfn-matrices") mwfn_mat = std::stoi(next());
    else if (a == "--zmat") zmat = std::stoi(next());
    else if (a == "--guess") guess = true;
    else if (a == "--custom") custom = next();
    else if (a == "--bq") bq = next();
    else if (a == "--template") tmpl = next();
    else if (a == "--mopac") mopac = next();
    else if (a == "--dalton-guess") dalton_guess = std::stoi(next());
    else if (a == "--mol-out") molout = next();
    else if (a == "--bndmat") bndmat = next();
    else if (a == "--orca-input") orca_in = next();
    else if (a == "--psi4") psi4_in = next();
    else if (a == "--cp2k") cp2k_in = next();
    else if (a == "--nthreads") next();
    else throw std::invalid_argument("unknown option " + a);
  }
  if (format.empty() || out.empty()) throw std::invalid_argument("export needs --format and --out");
  const std::string stem = path_stem(file);
  auto semis = [](const std::string& v) {  // "a;b;c"
    std::vector<std::string> r;
    std::stringstream ss(v);
    for (std::string x; std::getline(ss, x, ';');) r.push_back(x);
    return r;
  };
  std::string t;
  if (format == "pdb") t = pdb_text(w);
  else if (format == "pqr") t = pqr_text(w);
  else if (format == "pdb-boundary") t = pdb_boundary_text(w);
  else if (format == "xyz") t = xyz_text(w);
  else if (format == "chg") t = chg_text(w);
  else if (format == "cml") t = cml_text(w, bohr);
  else if (format == "cif") t = cif_text(w);
  else if (format == "gro") t = gro_text(w);
  else if (format == "poscar") t = poscar_text(w, stem);
  else if (format == "wfx") t = wfx_text(w);
  else if (format == "wfn") t = wfn_text(w, true);  // 100 -> 2 -> 5: outwfn(...,isortatmind=1,...)
  else if (format == "cp2k-overlap") t = cp2k_overlap_text(w);
  else if (format == "molden") t = molden_text(w, date);
  else if (format == "fch") t = fch_text(w);
  else if (format == "mwfn") t = mwfn_text(w, mwfn_mat);
  else if (format == "mkl") t = mkl_text(w, orca);
  else if (format == "47") {
    std::optional<FockMatrices> f;
    std::string note;
    if (fock == "gen") f = fock_from_orbitals(w, &note);
    else if (!fock.empty()) f = load_fock_file(w, fock, &note);
    if (!note.empty()) std::fprintf(stderr, "%s", note.c_str());
    t = nbo47_text(w, f);
  } else if (format == "gjf") {
    GjfOptions g;
    g.coord = zmat == 1 ? 2 : zmat == 2 ? -2 : 1;
    g.guess = guess;
    g.out_path = out;
    for (int which = 0; which < 2; ++which) {  // "custom" / "Bq"
      const std::string& v = which == 0 ? custom : bq;
      if (v.empty()) continue;
      const auto f = semis(v);
      if (f.size() != 3) throw std::invalid_argument("--custom/--bq need \"charge;multiplicity;atoms\"");
      g.charge = std::stoi(f[0]);
      g.multiplicity = std::stoi(f[1]);
      (which == 0 ? g.atoms : g.real_atoms) = std::vector<int>(fragment_arg(f[2]));
    }
    g.bq = !bq.empty();
    if (!tmpl.empty()) {
      std::ifstream in(tmpl);
      if (!in) throw std::invalid_argument("cannot open " + tmpl);
      std::stringstream ss;
      ss << in.rdbuf();
      g.template_text = ss.str();
    }
    t = gjf_text(w, g);
  } else if (format == "gamess") t = gamess_text(w, guess);
  else if (format == "nwchem") t = nwchem_text(w);
  else if (format == "mopac") {
    MopacOptions m;
    for (const auto& kv : semis(mopac)) {
      const auto e = kv.find('=');
      const std::string k = kv.substr(0, e), v = e == std::string::npos ? "" : kv.substr(e + 1);
      if (k == "method") m.method = std::stoi(v);
      else if (k == "task") m.task = std::stoi(v);
      else if (k == "eps") m.eps = std::stod(v);
      else if (k == "mozyme") m.mozyme = true;
      else if (k == "frozen") m.frozen = fragment_arg(v);
      else if (!k.empty()) throw std::invalid_argument("--mopac: unknown key " + k);
    }
    t = mopac_text(w, m);
  } else if (format == "mrcc") t = mrcc_text(w);
  else if (format == "cfour") t = cfour_text(w);
  else if (format == "molpro") t = molpro_text(w);
  else if (format == "molcas") t = molcas_text(w);
  else if (format == "qchem") t = qchem_text(w);
  else if (format == "dalton") {
    if (!molout.empty()) std::ofstream(molout) << dalton_mol_text(w);
    t = dalton_dal_text(w, dalton_guess);
  } else if (format == "dalton-mol") t = dalton_mol_text(w);
  else if (format == "qe") t = qe_text(w, stem);
  else if (format == "orca" || format == "psi4") {
    std::string tt;
    if (!tmpl.empty()) {
      std::ifstream in(tmpl);
      if (!in) throw std::invalid_argument("cannot open " + tmpl);
      std::stringstream ss;
      ss << in.rdbuf();
      tt = ss.str();
    }
    auto list3 = [](const std::string& v) {
      const auto x = parse_list(v);
      if (x.size() != 3) throw std::invalid_argument("expected x,y,z: " + v);
      return Vec3{x[0], x[1], x[2]};
    };
    if (format == "orca") {
      OrcaOptions oo;
      oo.template_text = tt;
      oo.nprocs = 1;
      for (const auto& kv : semis(orca_in)) {
        const auto e = kv.find('=');
        const std::string k = kv.substr(0, e), v = e == std::string::npos ? "" : kv.substr(e + 1);
        if (k == "level") oo.level = v;
        else if (k == "task") {
          if (v == "6a") oo.task = 6, oo.fix_h_bonds = true;
          else oo.task = std::stoi(v);
        } else if (k == "frag1") oo.frag1 = fragment_arg(v);
        else if (k == "frag2") oo.frag2 = fragment_arg(v);
        else if (k == "version") oo.version = std::stoi(v);
        else if (k == "nprocs") oo.nprocs = std::stoi(v);
        else if (k == "maxcore") oo.maxcore = std::stoi(v);
        else if (k == "diffuse") oo.diffuse = true;
        else if (k == "smd") oo.solvation = 1, oo.solvent = v.empty() ? "water" : v;
        else if (k == "cpcm") oo.solvation = 2, oo.solvent = v;
        else if (k == "cpcm-custom") {
          const auto x = parse_list(v);
          if (x.size() != 2) throw std::invalid_argument("cpcm-custom=eps,refrac");
          oo.solvation = 2, oo.solvent = "custom", oo.eps = x[0], oo.refrac = x[1];
        } else if (k == "frozen") {
          if (v.find('H') != std::string::npos) oo.opt_h_only = true;
          else oo.frozen = fragment_arg(v);
        } else if (k == "efield") oo.efield = list3(v);
        else if (k == "basis") {  // "ATOMS:NAME" (atoms as 2-8,13 or an element symbol), repeatable with '|'
          oo.atom_basis.assign(static_cast<size_t>(w.natoms()), "");
          std::stringstream ss(v);
          for (std::string item; std::getline(ss, item, '|');) {
            const auto c = item.find(':');
            const std::string sel = item.substr(0, c), nm = item.substr(c + 1);
            std::vector<int> idx;
            if (!sel.empty() && std::isdigit(static_cast<unsigned char>(sel[0]))) idx = fragment_arg(sel);
            else
              for (int i = 0; i < w.natoms(); ++i)
                if (w.atoms[static_cast<size_t>(i)].Z == element_index(sel)) idx.push_back(i + 1);
            for (int i : idx) oo.atom_basis.at(static_cast<size_t>(i - 1)) = nm;
          }
        } else if (!k.empty()) throw std::invalid_argument("--orca-input: unknown key " + k);
      }
      t = orca_text(w, oo);
    } else {
      Psi4Options po;
      po.template_text = tt;
      po.out_path = out;
      if (!tt.empty()) po.kind = -1;
      for (const auto& kv : semis(psi4_in)) {
        const auto e = kv.find('=');
        const std::string k = kv.substr(0, e), v = e == std::string::npos ? "" : kv.substr(e + 1);
        if (k == "kind") po.kind = std::stoi(v);
        else if (k == "level") po.level = std::stoi(v);
        else if (k == "fch") po.fch = true;
        else if (k == "frag1") po.frag1 = fragment_arg(v);
        else if (k == "frag2") po.frag2 = fragment_arg(v);
        else if (!k.empty()) throw std::invalid_argument("--psi4: unknown key " + k);
      }
      t = psi4_text(w, po);
    }
  }
  else if (format == "cp2k") {  // 100 -> 2 -> 25 / "cp2k": menu actions in order (keys: cp2k_input.hpp)
    Cp2kOptions co;
    std::string note;
    cp2k_apply_all(co, w, cp2k_in, &note);
    t = cp2k_text(w, co, out, &note);
    if (!note.empty()) std::fprintf(stderr, "%s", note.c_str());
  }
  else if (format == "bndmat-gjf") t = bndmat_gjf_text(w, read_bndmat(bndmat.empty() ? "bndmat.txt" : bndmat, w.natoms()));
  else throw std::invalid_argument("unknown --format " + format);
  std::ofstream(out) << t;
  std::printf(" Exported %s to %s\n", format.c_str(), out.c_str());
  return 0;
}

// 100 -> 6: SCF convergence table of a Gaussian output file (--last N: only the last N steps)
int cmd_scfmon(int argc, char** argv) {
  int last = 0;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--last" && i + 1 < argc) last = std::stoi(argv[++i]);
    else if (a == "--nthreads" && i + 1 < argc) ++i;
    else throw std::invalid_argument("unknown option " + a);
  }
  std::fputs(scf_monitor_text(argv[2], last).c_str(), stdout);
  return 0;
}
// P8-M4 batch 2 (charge, orbcomp, bondorder, chgint): arguments through the registry (ArgValues), computation in
// population_commands.cpp, output through the renderers. Files are the result's artifacts, written before the
// report as before; the CLI-only --out files keep their old behaviour (text mode only, write errors ignored).
void write_cli_artifacts(const std::vector<Artifact>& artifacts) {
  for (const auto& a : artifacts) {
    const std::filesystem::path parent = std::filesystem::path(a.name).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream out(a.name);
    if (!out) throw std::runtime_error("cannot write " + a.name);
    out << a.content;
    out.close();
    if (a.name.size() > 4 && a.name.compare(a.name.size() - 4, 4, "_mpl") == 0)
      std::fprintf(stderr, " Atomic multipoles have been saved to %s in current folder\n", a.name.c_str());
  }
}

enum class CliJson { text, legacy, envelope };

CliJson json_mode(const ArgValues& v) {
  if (v.flag("--json-legacy")) return CliJson::legacy;
  if (v.flag("--json") || v.flag("--json-envelope")) return CliJson::envelope;
  return CliJson::text;
}

CliJson raw_json_mode(int argc, char** argv) {
  bool legacy = false, envelope = false;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--json-legacy") legacy = true;
    else if (a == "--json" || a == "--json-envelope") envelope = true;
  }
  if (envelope) return CliJson::envelope;
  return legacy ? CliJson::legacy : CliJson::text;
}

bool json_enabled(CliJson mode) { return mode != CliJson::text; }
JsonMode render_mode(CliJson mode) { return mode == CliJson::legacy ? JsonMode::legacy : JsonMode::envelope; }

template <class T>
void print_result(const Result<T>& r, CliJson mode) {
  const std::string out = json_enabled(mode) ? render_json(r, render_mode(mode)) : render_text(r);
  std::fputs(out.c_str(), stdout);
}

int cmd_population(const std::string& cmd, const std::string& file, int argc, char** argv) {
  const ArgValues v = collect_arguments(*find_command_spec(cmd), argc, argv, 3);
  const CliJson mode = json_mode(v);
  const bool json = json_enabled(mode);
  if (cmd == "chgint") {
    print_result(run_chgint(file, chgint_args(v)), mode);
    return 0;
  }
  const Wavefunction w = read_wavefunction(file);
  if (cmd == "charge") {
    const auto r = run_charge(w, charge_args(v));
    write_cli_artifacts(r.artifacts);
    print_result(r, mode);
    if (!json && v.has("--out") && std::holds_alternative<ChargeResult>(r.value.value)) {
      std::ofstream os(v.text("--out"));
      os << r.report;
    }
    return 0;
  }
  if (cmd == "orbcomp") {
    print_result(run_orbcomp(w, orbcomp_args(v)), mode);
    return 0;
  }
  const auto r = run_bondorder(w, bondorder_args(v));
  write_cli_artifacts(r.artifacts);
  print_result(r, mode);
  if (const auto* f = std::get_if<FuzzyBondResult>(&r.value.value); f && !json && v.has("--out")) {
    std::ofstream out(v.text("--out"));
    out << f->matrix_file;
  }
  return 0;
}

// P8-M4 batch 3 (gridproc, weak, igm, topo, basin, surface): arguments through the registry, computation in
// p4_commands.cpp. As before, the files are written, the text (or the legacy JSON object) goes to stdout; a failure
// after output was produced still writes the files and prints the text produced until then, then the error
// (stderr; with --json also the {"command", "error", "report", "files"} object), exit 1.
template <class T>
int finish_p4(const Result<T>& r, CliJson mode) {
  write_cli_artifacts(r.artifacts);
  print_result(r, mode);
  return 0;
}

int cmd_p4(const std::string& cmd, const std::string& file, int argc, char** argv) {
  ArgValues v = collect_arguments(*find_command_spec(cmd), argc, argv, 3);
  const CliJson mode = json_mode(v);
  const bool json = json_enabled(mode);
  try {
    if (cmd == "weak") return finish_p4(run_weak(file, weak_args(v)), mode);
    if (cmd == "igm") return finish_p4(run_igm(file, igm_args(v)), mode);
    if (cmd == "gridproc") return finish_p4(run_gridproc(file, gridproc_args(v)), mode);
    if (cmd == "topo") return finish_p4(run_topo(file, session_args(v)), mode);
    if (cmd == "basin") return finish_p4(run_basin(file, session_args(v)), mode);
    return finish_p4(run_surface(file, session_args(v)), mode);
  } catch (const CommandFailure& f) {
    write_cli_artifacts(f.artifacts);
    if (!json) std::fputs(f.report.c_str(), stdout);
    std::fprintf(stderr, "%s\n", f.what());
    if (json) {
      ResultMeta meta;
      meta.command = cmd;
      meta.input_path = file;
      try {
        meta.input_sha256 = file_sha256(file);
      } catch (const std::exception&) {
      }
      std::fputs(render_failure(meta, f, render_mode(mode)).c_str(), stdout);
    }
    return 1;
  }
}

// P8-M4 batch 4. geom and modwfn: as before, the files are written when produced and the text (or the legacy JSON
// object) goes to stdout; an error prints the text produced until then, the message (stderr; with --json also the
// {"command", "error", "report", "files"} object), exit 1. adndp, cda, cdft, etsnocv, other: the text, then the files
// (write errors ignored, as before); --json is accepted and changes nothing, as before.
int cmd_b4(const std::string& cmd, const std::string& file, int argc, char** argv) {
  const bool legacy_json_object = cmd == "geom" || cmd == "modwfn";
  ArgValues v = collect_arguments(*find_command_spec(cmd), argc, argv, 3);
  const CliJson mode = json_mode(v);
  const bool json = json_enabled(mode);
  if (!legacy_json_object) {
    const auto r = run_action_session(cmd, file, action_session_args(v));
    if (mode == CliJson::envelope) print_result(r, mode);
    else std::fputs(r.report.c_str(), stdout);
    for (const auto& a : r.artifacts) {
      std::ofstream f(a.name);
      f << a.content;
    }
    return 0;
  }
  try {
    if (cmd == "geom") print_result(run_geom(file, session_args(v), true), mode);
    else print_result(run_modwfn(file, session_args(v), true), mode);
    return 0;
  } catch (const CommandFailure& f) {  // the files are already written
    if (!json) std::fputs(f.report.c_str(), stdout);
    std::fprintf(stderr, "%s\n", f.what());
    if (json) {
      ResultMeta meta;
      meta.command = cmd;
      meta.input_path = file;
      try {
        meta.input_sha256 = file_sha256(file);
      } catch (const std::exception&) {
      }
      std::fputs(render_failure(meta, f, render_mode(mode)).c_str(), stdout);
    }
    return 1;
  }
}

int cmd_b5(const std::string& cmd, const std::string& file, int argc, char** argv) {
  const CommandSpec& spec = *find_command_spec(cmd);
  ArgValues v = collect_arguments(spec, argc, argv, 3);
  const CliJson mode = json_mode(v);
  const bool json = json_enabled(mode);
  try {
    Result<Batch5CommandResult> r;
    if (cmd == "point-report") r = run_point_report(file, v);
    else if (cmd == "intgrid") r = run_intgrid(file, v);
    else if (cmd == "line") r = run_line(file, v);
    else if (cmd == "plane") r = run_plane(file, v);
    else if (cmd == "grid") r = run_grid(file, v);
    else if (cmd == "aom") r = run_aom(file, v);
    else if (cmd == "nbo") r = run_nbo(file, v);
    else if (cmd == "excitation") r = run_excitation(file, v);
    else if (cmd == "spectrum") r = run_spectrum(file, v);
    else if (cmd == "dos") r = run_dos(file, v);
    else if (cmd == "polar") r = run_polar(file, v);
    else if (cmd == "aigm") r = run_aigm(file, v);
    else if (cmd == "anci") r = run_anci(file, v);
    else if (cmd == "vdwpot") r = run_vdwpot(file, v);
    else if (cmd == "fuzzy") r = run_fuzzy(file, v);
    else if (cmd == "export") r = run_export(file, v);
    else r = run_scfmon(file, v);
    write_cli_artifacts(r.artifacts);
    for (const auto& d : r.diagnostics) std::fputs(d.message.c_str(), stderr);
    print_result(r, mode);
    return 0;
  } catch (const CommandFailure& f) {
    write_cli_artifacts(f.artifacts);
    if (!json) std::fputs(f.report.c_str(), stdout);
    const bool generic_error = cmd == "point-report" || cmd == "intgrid" || cmd == "line" || cmd == "plane" ||
                               cmd == "grid" || cmd == "aom" || cmd == "nbo";
    if (generic_error) std::fprintf(stderr, "openmtf: error: %s\n", f.what());
    else std::fprintf(stderr, "%s\n", f.what());
    if (json && (mode == CliJson::envelope || cmd == "aigm" || cmd == "anci" || cmd == "vdwpot")) {
      ResultMeta meta;
      meta.command = cmd;
      meta.input_path = file;
      try {
        meta.input_sha256 = file_sha256(file);
      } catch (const std::exception&) {
      }
      std::fputs(render_failure(meta, f, render_mode(mode)).c_str(), stdout);
    }
    return 1;
  }
}

int main(int argc, char** argv) {
  if (argc >= 2 && std::string(argv[1]) == "commands") {  // P8-M2: the command registry
    if (argc == 3 && std::string(argv[2]) == "--json") {
      std::fputs(command_specs_json().c_str(), stdout);
      return 0;
    }
    if (argc != 2) {
      std::fprintf(stderr, "openmtf: error: usage: openmtf commands [--json]\n");
      return 2;
    }
    for (const auto& spec : command_specs())
      std::printf("%-13s %-7s %s\n", spec.name.c_str(), to_string(spec.status), spec.summary.c_str());
    return 0;
  }
  if (argc >= 2 && std::string(argv[1]) == "help") {
    const CommandSpec* spec = argc == 3 ? find_command_spec(argv[2]) : nullptr;
    if (!spec) {
      std::fprintf(stderr, "openmtf: error: usage: openmtf help <command>; 'openmtf commands' lists the commands\n");
      return 2;
    }
    std::fputs(command_help(*spec).c_str(), stdout);
    return 0;
  }
  if (argc < 3) {
    usage();
    return 2;
  }
  std::string cmd = argv[1], file = argv[2];
  bool json = false, envelope = false, with_coef = false, alie_decomp = false;
  double unit = 1.0;
  int deriv = 2, nthreads = 1;
  std::vector<Vec3> pts;
  std::vector<int> orbs;
  int func = 0, orbital1 = 0, radpot = 75, sphpot = 434, npts = 0, atom1 = 0;
  std::string atoms_arg, points_arg, axis_arg, quality, counts_arg, spacing_arg, origin_arg, n2d = "100,100", cubepath, vtipath, vasppath;
  std::string lengths_arg;
  int pbc_grid = 1;
  double pbc_spacing = 0.2;
  bool pbc_spacing_set = false;
  std::string parallel_atoms_arg;
  double aug = std::numeric_limits<double>::quiet_NaN(), plane_distance = 0, plane_length = 0;  // aug may be negative
  std::string at_arg = "0";
  double radcut = 10.0;
  std::string cda_frags;
  std::string adndp_actions, outpath, frag1_arg, frag2_arg, atmrad_arg, cmbis_plot_arg, chg_arg, net_charge_arg;
  int eem_set = 2, qeq_variant = 1;
  int esp_type = 1, fit_radii = 1;
  int resp_grid = 1, resp_eqv = 2;
  bool mloba = false;
  int bod_mode = 1;
  std::string bod_file;
  double loba_threshold = 0;
  bool resp_one_stage = false;
  std::string resp_eqv_file, resp_chgcons_file;
  double mk_density = 0, chelpg_spacing = 0, chelpg_extension = 0;
  std::string mk_layers_arg;
  bool eqeq = false;
  int cmbis_grid = 0, cmbis_constraint = 0, ibsi_grid = 2, ibsi_igm = 0;
  bool cmbis_dblint = false, cmbis_mpl = false;
  int method = 0, mcbo_type = 0;
  FuncParams fpar;
  try {
    if (cmd == "charge" || cmd == "orbcomp" || cmd == "bondorder" || cmd == "chgint")
      return cmd_population(cmd, file, argc, argv);  // P8-M4 batch 2: registry arguments, structured result
    if (cmd == "weak" || cmd == "igm" || cmd == "gridproc" || cmd == "topo" || cmd == "basin" || cmd == "surface")
      return cmd_p4(cmd, file, argc, argv);  // P8-M4 batch 3
    if (cmd == "geom" || cmd == "modwfn" || cmd == "adndp" || cmd == "cda" || cmd == "cdft" || cmd == "etsnocv" ||
        cmd == "other")
      return cmd_b4(cmd, file, argc, argv);  // P8-M4 batch 4
    if (cmd == "point-report" || cmd == "intgrid" || cmd == "line" || cmd == "plane" || cmd == "grid" ||
        cmd == "aom" || cmd == "nbo" || cmd == "excitation" || cmd == "spectrum" || cmd == "dos" || cmd == "polar" || cmd == "aigm" || cmd == "anci" || cmd == "vdwpot" || cmd == "fuzzy" ||
        cmd == "export" || cmd == "scfmon")
      return cmd_b5(cmd, file, argc, argv);  // P8-M4 batch 5
    if (const CommandSpec* spec = find_command_spec(cmd); spec && spec->status == CommandStatus::stable)
      validate_arguments(*spec, argc, argv, 3);  // P8-M2: stable commands are checked against the registry
    for (int i = 3; i < argc; ++i) {
      std::string a = argv[i];
      auto need = [&](int n) {
        if (i + n >= argc) throw std::invalid_argument("missing value after " + a);
      };
      if (a == "--json" || a == "--json-envelope") {
        json = true;
        envelope = true;
      } else if (a == "--json-legacy") {
        json = true;
        envelope = false;
      }
      else if (a == "--with-coef") with_coef = true;
      else if (a == "--alie-decomp") alie_decomp = true;
      else if (a == "--stats" || a == "--per-atom") {  // retained output is always enabled
      }
      else if (a == "--xyz") {
        need(3);
        pts.push_back({std::stod(argv[i + 1]), std::stod(argv[i + 2]), std::stod(argv[i + 3])});
        i += 3;
      } else if (a == "--points-file") {
        need(1);
        auto more = read_points(argv[++i]);
        pts.insert(pts.end(), more.begin(), more.end());
      } else if (a == "--unit") {
        need(1);
        std::string u = argv[++i];
        if (u == "bohr") unit = 1.0;
        else if (u == "angstrom") unit = 1.0 / kBohrToAngstrom;
        else throw std::invalid_argument("--unit must be bohr or angstrom");
      } else if (a == "--deriv") {
        need(1);
        deriv = std::stoi(argv[++i]);
      } else if (a == "--nthreads") {
        need(1);
        nthreads = resolve_nthreads(std::stoi(argv[++i]));
      } else if (a == "--orbitals") {
        need(1);
        std::string s = argv[++i];
        for (char& c : s)
          if (c == ',') c = ' ';
        std::istringstream ss(s);
        int k;
        while (ss >> k) orbs.push_back(k);
      } else if (a == "--func") {
        need(1);
        func = std::stoi(argv[++i]);
      } else if (a == "--method") {
        need(1);
        method = std::stoi(argv[++i]);
      } else if (a == "--cmbis-grid") {
        need(1);
        cmbis_grid = std::stoi(argv[++i]);
      } else if (a == "--cmbis-constraint") {
        need(1);
        cmbis_constraint = std::stoi(argv[++i]);
      } else if (a == "--cmbis-dblint") {
        cmbis_dblint = true;
      } else if (a == "--chg") {
        need(1);
        chg_arg = argv[++i];
      } else if (a == "--bod-mode") {
        need(1);
        bod_mode = std::stoi(argv[++i]);
      } else if (a == "--bod-file") {
        need(1);
        bod_file = argv[++i];
      } else if (a == "--mloba") {
        mloba = true;
      } else if (a == "--loba-threshold") {
        need(1);
        loba_threshold = std::stod(argv[++i]);
      } else if (a == "--resp-one-stage") {
        resp_one_stage = true;
      } else if (a == "--resp-grid") {
        need(1);
        resp_grid = std::stoi(argv[++i]);
      } else if (a == "--resp-eqv") {
        need(1);
        resp_eqv = std::stoi(argv[++i]);
      } else if (a == "--resp-eqv-file") {
        need(1);
        resp_eqv_file = argv[++i];
      } else if (a == "--resp-chgcons-file") {
        need(1);
        resp_chgcons_file = argv[++i];
      } else if (a == "--esp-type") {
        need(1);
        esp_type = std::stoi(argv[++i]);
      } else if (a == "--fit-radii") {
        need(1);
        fit_radii = std::stoi(argv[++i]);
      } else if (a == "--mk-density") {
        need(1);
        mk_density = std::stod(argv[++i]);
      } else if (a == "--mk-layers") {
        need(1);
        mk_layers_arg = argv[++i];
      } else if (a == "--chelpg-spacing") {
        need(1);
        chelpg_spacing = std::stod(argv[++i]);
      } else if (a == "--chelpg-extension") {
        need(1);
        chelpg_extension = std::stod(argv[++i]);
      } else if (a == "--net-charge") {
        need(1);
        net_charge_arg = argv[++i];
      } else if (a == "--eem-set") {
        need(1);
        eem_set = std::stoi(argv[++i]);
      } else if (a == "--qeq-variant") {
        need(1);
        qeq_variant = std::stoi(argv[++i]);
      } else if (a == "--eqeq") {
        eqeq = true;
      } else if (a == "--ibsi-grid") {
        need(1);
        ibsi_grid = std::stoi(argv[++i]);
      } else if (a == "--ibsi-igm") {
        need(1);
        ibsi_igm = std::stoi(argv[++i]);
      } else if (a == "--cmbis-mpl") {
        cmbis_mpl = true;
      } else if (a == "--cmbis-plot") {
        need(1);
        cmbis_plot_arg = argv[++i];
      } else if (a == "--atmrad") {
        need(1);
        atmrad_arg = argv[++i];
      } else if (a == "--frag1") {
        need(1);
        frag1_arg = argv[++i];
      } else if (a == "--frag2") {
        need(1);
        frag2_arg = argv[++i];
      } else if (a == "--mcbo-type") {
        need(1);
        mcbo_type = std::stoi(argv[++i]);
      } else if (a == "--orbital") {
        need(1);
        orbital1 = std::stoi(argv[++i]);
      } else if (a == "--atom") {
        need(1);
        atom1 = std::stoi(argv[++i]);
      } else if (a == "--parallel-atoms") {
        need(1);
        parallel_atoms_arg = argv[++i];
      } else if (a == "--distance") {
        need(1);
        plane_distance = std::stod(argv[++i]);
      } else if (a == "--length") {
        need(1);
        plane_length = std::stod(argv[++i]);
      } else if (a == "--atoms") {
        need(1);
        atoms_arg = argv[++i];
      } else if (a == "--points") {
        need(1);
        points_arg = argv[++i];
      } else if (a == "--axis") {
        need(1);
        axis_arg = argv[++i];
      } else if (a == "--at") {
        need(1);
        at_arg = argv[++i];
      } else if (a == "--npts") {
        need(1);
        npts = std::stoi(argv[++i]);
      } else if (a == "--n") {
        need(1);
        n2d = argv[++i];
      } else if (a == "--quality") {
        need(1);
        quality = argv[++i];
      } else if (a == "--counts") {
        need(1);
        counts_arg = argv[++i];
      } else if (a == "--origin") {
        need(1);
        origin_arg = argv[++i];
      } else if (a == "--spacing") {
        need(1);
        spacing_arg = argv[++i];
      } else if (a == "--pbc-grid") {
        need(1);
        pbc_grid = std::stoi(argv[++i]);
      } else if (a == "--pbc-spacing") {
        need(1);
        pbc_spacing = std::stod(argv[++i]);
        pbc_spacing_set = true;
      } else if (a == "--lengths") {
        need(1);
        lengths_arg = argv[++i];
      } else if (a == "--aug") {
        need(1);
        aug = std::stod(argv[++i]);
      } else if (a == "--cube") {
        need(1);
        cubepath = argv[++i];
      } else if (a == "--vti") {  // 100 -> 2 -> 36 of the grid data
        need(1);
        vtipath = argv[++i];
      } else if (a == "--vasp") {  // 100 -> 2 -> 37 (VASP grid data, CHGCAR-like)
        need(1);
        vasppath = argv[++i];
      } else if (a == "--radpot") {
        need(1);
        radpot = std::stoi(argv[++i]);
      } else if (a == "--sphpot") {
        need(1);
        sphpot = std::stoi(argv[++i]);
      } else if (a == "--radcut") {
        need(1);
        radcut = std::stod(argv[++i]);
      } else if (a == "--out") {
        need(1);
        outpath = argv[++i];
      } else if (a == "--esp-code") {
        need(1);
        const std::string c = argv[++i];
        if (c == "libreta") fpar.esp_code = EspCode::Libreta;
        else if (c == "old") fpar.esp_code = EspCode::Old;
        else throw std::invalid_argument("--esp-code must be libreta or old");
      } else if (a == "--actions") {
        need(1);
        adndp_actions = argv[++i];
      } else if (a == "--frags") {
        need(1);
        cda_frags = argv[++i];
      } else if (a == "--edr-d") {
        need(1);
        fpar.edr_d = std::stod(argv[++i]);
      } else if (a == "--user") {
        need(1);
        fpar.user.id = std::stoi(argv[++i]);
      } else if (a == "--user-par") {
        need(1);
        set_user_parameter(fpar, argv[++i]);
      } else if (a == "--ref") {  // 1000 -> 1 reference point of functions 17/19: "x,y,z" Bohr, "x,y,z A" Angstrom
        need(1);
        fpar.ref = parse_reference_point(argv[++i]);
      } else throw std::invalid_argument("unknown option " + a);
    }
    if (cmd == "nbo") return cmd_nbo(file, json);
    Wavefunction w = read_wavefunction(file);
    if (cmd == "info") return cmd_info(w, json, with_coef, envelope);
    if (cmd == "orthonorm") return cmd_orthonorm(w, json, envelope);
    if (cmd == "point-report") {
      Vec3 p{};
      if (atom1 > 0) {
        if (atom1 > w.natoms()) throw std::invalid_argument("--atom out of range");
        p = w.atoms[static_cast<size_t>(atom1 - 1)].xyz_bohr;
      } else {
        if (pts.empty()) throw std::invalid_argument("point-report: give --xyz or --atom");
        p = pts.front();
        for (double& x : p) x *= unit;
      }
      PointReportOptions opt;
      opt.iprintfunc = func > 0 ? func : 1;
      opt.par = fpar;
      opt.skip_nucleus = atom1;
      opt.alie_decompose = alie_decomp;
      if (orbital1 > 0) {
        opt.orbital = orbital1;
        opt.par.orbital = orbital1 - 1;
      }
      if (opt.iprintfunc == 4 || opt.iprintfunc == 44) {
        if (opt.orbital < 1) opt.orbital = 1;
        if (opt.orbital > w.nmo()) throw std::invalid_argument("--orbital out of range");
      }
      return cmd_point_report(w, p, opt, json);
    }
    if (cmd == "point") {
      if (pts.empty()) throw std::invalid_argument("point: give --xyz or --points-file");
      check_orbital_list(w, orbs);
      return cmd_point(w, pts, unit, deriv, orbs, nthreads, json, envelope);
    }
    if (cmd == "integrate") {
      fpar = checked_func_params(w, func, orbital1, fpar);
      return cmd_integrate(w, func, fpar, radpot, sphpot, radcut, nthreads, json, envelope);
    }
    if (cmd == "intgrid") return cmd_intgrid(w, radpot, sphpot, radcut, nthreads, outpath);
    if (cmd == "line" || cmd == "plane" || cmd == "grid") {
      const FuncParams par = func_params(w, func, orbital1, fpar);
      EvalOptions opt;
      opt.nthreads = nthreads;
      if (cmd == "line") {
        const int n = npts > 0 ? npts : (func == 12 ? 3000 / 6 : 3000);  // num1Dpoints, /6 for ESP
        LineSpec ls;
        if (!atoms_arg.empty()) {
          auto v = parse_list(atoms_arg);
          if (v.size() != 2) throw std::invalid_argument("--atoms a,b");
          ls = line_from_atoms(w, static_cast<int>(v[0]) - 1, static_cast<int>(v[1]) - 1, n, std::isnan(aug) ? 1.5 : aug);
        } else {
          auto v = parse_list(points_arg);
          if (v.size() != 6) throw std::invalid_argument("--points x1,y1,z1,x2,y2,z2[A]");
          const bool suffix_angstrom = points_arg.find_first_of("Aa") != std::string::npos;
          const double f = suffix_angstrom ? 1.0 / kBohrToAngstrom : unit;
          for (double& x : v) x *= f;
          ls = line_from_points({v[0], v[1], v[2]}, {v[3], v[4], v[5]}, n);
        }
        const Eigen::VectorXd val = evaluate(w, static_cast<Func>(func), line_points(ls), par, opt);
        const LineStats st = line_stats(ls, val);
        std::printf("\n Minimal/Maximum value:%s%s\n", fortran_E(st.min, 16, 8).c_str(), fortran_E(st.max, 16, 8).c_str());
        std::printf(" Summing up all values:%s  Integration value:%s\n", fortran_E(st.sum, 18, 8).c_str(),
                    fortran_E(st.integral, 18, 8).c_str());
        if (!outpath.empty()) write_line_txt(outpath, ls, val);
        return 0;
      }
      if (cmd == "plane") {
        auto nn = parse_list(n2d);
        if (nn.size() != 2) throw std::invalid_argument("--n n1,n2");
        const int n1 = static_cast<int>(nn[0]), n2 = static_cast<int>(nn[1]);
        const double a2 = std::isnan(aug) ? 4.5 : aug;
        PlaneSpec ps;
        if (!parallel_atoms_arg.empty()) {
          auto v = parse_list(parallel_atoms_arg);
          if (v.size() < 2) throw std::invalid_argument("--parallel-atoms needs at least two indices");
          std::vector<int> idx;
          for (double x : v) idx.push_back(static_cast<int>(x) - 1);
          ps = plane_parallel(w, idx, plane_distance, plane_length, n1, n2);
        } else if (!axis_arg.empty()) {
          const int t = axis_arg == "xy" ? 1 : axis_arg == "xz" ? 2 : axis_arg == "yz" ? 3 : 0;
          if (!t) throw std::invalid_argument("--axis xy|xz|yz");
          // plane types 1-3: a lowercase 'a' suffix means Angstrom (study2dim: index(c200tmp,'a')/=0 -> /b2a)
          const size_t suffix = at_arg.find_first_of("Aa");
          double at_value = std::stod(at_arg.substr(0, suffix));
          at_value *= suffix != std::string::npos ? 1.0 / kBohrToAngstrom : unit;
          ps = plane_axis(w, t, at_value, n1, n2, a2);
        } else if (!atoms_arg.empty()) {
          auto v = parse_list(atoms_arg);
          if (v.size() != 3) throw std::invalid_argument("--atoms a,b,c");
          const int i1 = static_cast<int>(v[0]), i2 = static_cast<int>(v[1]), i3 = static_cast<int>(v[2]);
          if (i1 == i2 || i1 == i3 || i2 == i3 || std::min({i1, i2, i3}) < 1 || std::max({i1, i2, i3}) > w.natoms())
            throw std::invalid_argument("--atoms: three different atoms in 1.." + std::to_string(w.natoms()));
          auto A = [&](int k) { return w.atoms.at(static_cast<size_t>(k) - 1).xyz_bohr; };
          ps = plane_three_points(A(i1), A(i2), A(i3), n1, n2, a2, 0, 0, 0, 4);
        } else {
          std::istringstream ss(points_arg);  // "P1;P2;P3"
          std::string t;
          std::vector<Vec3> P;
          while (std::getline(ss, t, ';')) P.push_back(vec3_arg(t, unit));
          if (P.size() != 3) throw std::invalid_argument("--points \"x1,y1,z1;x2,y2,z2;x3,y3,z3\"");
          ps = plane_three_points(P[0], P[1], P[2], n1, n2, a2, 0, 0, 0, 5);
        }
        const Eigen::VectorXd val = func == 12 ? evaluate_plane_esp(w, ps, par.esp_code, opt)
                                               : evaluate(w, static_cast<Func>(func), plane_points(ps), par, opt);
        std::printf(" The minimum of data: %.17g\n The maximum of data: %.17g\n", val.minCoeff(), val.maxCoeff());
        if (!outpath.empty()) write_plane_txt(outpath, ps, val);
        return 0;
      }
      const double a3 = std::isnan(aug) ? 6.0 : aug;
      GridSpec gs;
      const bool pbc = w.cell.dims > 0;
      if (!quality.empty()) {
        const int q = quality == "low" ? 1 : quality == "medium" ? 2 : quality == "high" ? 3 : 0;
        if (!q) throw std::invalid_argument("--quality must be low, medium or high");
        gs = pbc ? grid_pbc(w, q) : grid_quality(w, q, a3);  // periodic: covering the whole cell
      } else if (pbc && !lengths_arg.empty()) {  // periodic option 9: origin, box lengths (0 = cell), spacing
        auto org = parse_list(origin_arg.empty() ? "0,0,0" : origin_arg);
        auto len = parse_list(lengths_arg);
        if (org.size() != 3 || len.size() != 3) throw std::invalid_argument("--origin/--lengths require three values");
        for (double& x : org) x *= unit;
        for (double& x : len) x *= unit;
        gs = grid_pbc(w, 9, spacing_arg.empty() ? 0.0 : std::stod(spacing_arg) * unit, Vec3{org[0], org[1], org[2]},
                      Vec3{len[0], len[1], len[2]});
      } else if (pbc && origin_arg.empty() && counts_arg.empty() && !spacing_arg.empty()) {  // periodic option 4
        gs = grid_pbc(w, 4, std::stod(spacing_arg) * unit);
      } else if (!origin_arg.empty()) {
        auto org = parse_list(origin_arg);
        auto n = parse_list(counts_arg.empty() ? n2d : counts_arg);
        auto d = parse_list(spacing_arg);
        if (org.size() != 3 || n.size() != 3) throw std::invalid_argument("--origin/--n require three values");
        if (d.size() == 1) d = {d[0], d[0], d[0]};
        if (d.size() != 3) throw std::invalid_argument("--spacing requires one or three values");
        for (double& x : org) x *= unit;
        for (double& x : d) x *= unit;
        gs = grid_box({org[0], org[1], org[2]}, d[0], d[1], d[2], static_cast<int>(n[0]), static_cast<int>(n[1]),
                      static_cast<int>(n[2]));
      } else if (!counts_arg.empty()) {
        auto v = parse_list(counts_arg);
        gs = grid_counts(w, static_cast<int>(v.at(0)), static_cast<int>(v.at(1)), static_cast<int>(v.at(2)), a3);
      } else {
        auto v = parse_list(spacing_arg);
        if (v.size() == 1) v = {v[0], v[0], v[0]};
        gs = grid_spacing(w, v.at(0), v.at(1), v.at(2), a3);
      }
      std::printf("%s", grid_setup_text(gs).c_str());
      const Eigen::VectorXd val = evaluate_grid(w, static_cast<Func>(func), gs, par, opt);
      const GridStats st = grid_stats(gs, val);
      std::printf("\n The minimum is%s at%s%s%s Bohr\n", fortran_E(st.min, 16, 8).c_str(), detail_F(st.min_at[0]).c_str(),
                  detail_F(st.min_at[1]).c_str(), detail_F(st.min_at[2]).c_str());
      std::printf(" The maximum is%s at%s%s%s Bohr\n", fortran_E(st.max, 16, 8).c_str(), detail_F(st.max_at[0]).c_str(),
                  detail_F(st.max_at[1]).c_str(), detail_F(st.max_at[2]).c_str());
      std::printf(" Summing up all value and multiply differential element:\n %.17g\n", st.sum);
      std::printf(" Summing up positive value and multiply differential element:\n %.17g\n", st.sum_pos);
      std::printf(" Summing up negative value and multiply differential element:\n %.17g\n", st.sum_neg);
      if (!cubepath.empty()) write_cube(cubepath, w, gs, val);
      if (!vtipath.empty()) std::ofstream(vtipath) << vti_text(gs, val);
      if (!vasppath.empty()) {
        std::string stem = file.substr(file.find_last_of('/') == std::string::npos ? 0 : file.find_last_of('/') + 1);
        if (stem.find('.') != std::string::npos) stem = stem.substr(0, stem.find_last_of('.'));
        std::ofstream(vasppath) << vasp_grid_text(w, gs, val, stem);
      }
      return 0;
    }
    if (cmd == "aom") {  // fuzzy atomic space analysis 15 -> 3 (Becke, atomic grids)
      FuzzyBondOptions ao;
      ao.nthreads = nthreads;
      if (pbc_spacing_set) ao.pbc_spacing = pbc_spacing;
      const AomResult r = atomic_overlap_matrices(w, ao);
      std::fputs(r.report.c_str(), stdout);
      const std::string fn = outpath.empty() ? "AOM.txt" : outpath;
      std::ofstream out(fn);
      if (!out) throw std::runtime_error("cannot write " + fn);
      out << r.file_text;
      return 0;
    }
    if (cmd == "func") {
      if (pts.empty()) throw std::invalid_argument("func: give --xyz or --points-file");
      fpar = checked_func_params(w, func, orbital1, fpar);
      return cmd_func(w, pts, unit, func, fpar, nthreads, json, envelope);
    }
    usage();
    return 2;
  } catch (const UsageError& e) {
    std::fprintf(stderr, "openmtf: error: %s\n", e.what());
    const CliJson mode = raw_json_mode(argc, argv);
    const bool legacy_object = cmd == "weak" || cmd == "igm" || cmd == "gridproc" || cmd == "topo" ||
                               cmd == "basin" || cmd == "surface" || cmd == "geom" || cmd == "modwfn";
    if (mode == CliJson::envelope || (mode == CliJson::legacy && legacy_object)) {
      ResultMeta meta;
      meta.command = cmd;
      meta.input_path = file;
      std::fputs(render_failure(meta, CommandFailure(e.what(), true, "", {}), render_mode(mode)).c_str(), stdout);
    }
    return 2;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "openmtf: error: %s\n", e.what());
    if (raw_json_mode(argc, argv) == CliJson::envelope) {
      ResultMeta meta;
      meta.command = cmd;
      meta.input_path = file;
      try {
        meta.input_sha256 = file_sha256(file);
      } catch (const std::exception&) {
      }
      std::fputs(render_failure(meta, CommandFailure(e.what(), true, "", {}), JsonMode::envelope).c_str(), stdout);
    }
    return 1;
  }
}
