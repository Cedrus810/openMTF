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
#include <iostream>
#include <sstream>
#include <string>
#include <map>
#include <vector>

#include "fortran_fmt.hpp"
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

using namespace openmtf;

namespace {

void usage() {
  std::fprintf(stderr,
               "usage:\n"
               "  openmtf info  <file> [--json] [--with-coef]\n"
               "  openmtf orthonorm <file> [--json]     (T4: max |C S C^T - I| over orbitals present in the file)\n"
               "  openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]\n"
               "                [--orbitals i,j,...] [--nthreads N] [--json]\n"
               "  openmtf func  <file> --func N (--xyz X Y Z | --points-file F) [--unit bohr|angstrom]\n"
               "                [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--esp-code libreta|old] [--nthreads N] [--json]\n"
               "                (Multiwfn real-space function N = 1..25 or 44; k is 1-based as in Multiwfn)\n"
               "  openmtf point-report <file> (--xyz X Y Z [--unit bohr|angstrom] | --atom N) [--func N]\n"
               "                [--orbital k] [--alie-decomp] [--json]\n"
               "  openmtf integrate <file> --func N [--radpot 75] [--sphpot 434] [--radcut 10] [--per-atom] [--nthreads N] [--json]\n"
               "  openmtf intgrid   <file> [--radpot 75] [--sphpot 434] [--radcut 10] [--out intpt.txt]\n"
               "  openmtf line  <file> --func N (--atoms a,b [--aug 1.5] | --points x1,y1,z1,x2,y2,z2[A]) [--unit bohr|angstrom]\n"
               "                [--npts N] [--out line.txt]\n"
               "  openmtf plane <file> --func N (--points \"P1;P2;P3\" | --atoms a,b,c | --axis xy|xz|yz --at V)\n"
               "                [--unit bohr|angstrom] [--n 100,100] [--aug 4.5] [--parallel-atoms a,b,c --distance D --length L] [--out plane.txt]\n"
               "  openmtf grid  <file> --func N (--quality low|medium|high | --counts nx,ny,nz | --origin x,y,z --spacing d[,dy,dz] --n nx,ny,nz)\n"
               "                [--unit bohr|angstrom] [--aug 6] [--cube out.cub] [--stats]\n"
               "                (periodic systems: --quality and --spacing D alone cover the cell along its vectors;\n"
               "                 --origin x,y,z --lengths a,b,c [--spacing D] is setgrid option 9)\n"
               "                (common: --orbital k --ref x,y,z[A] --esp-code --nthreads N)\n"
                "  openmtf charge <file> --method 1|2|5|6|7|8|9|10|11|12|13|15|16|-16|17|18|19|20|21|22|23|24 [--frag1 1,3-5] [--atmrad DIR] [--chg FILE] [--net-charge Q] [--eem-set 1-4] [--qeq-variant 1-3] [--eqeq] [--atoms LIST] [--esp-type 1|2] [--fit-radii 1|2] [--mk-density D] [--mk-layers a,b,..] [--chelpg-spacing B] [--chelpg-extension B] [--resp-one-stage] [--resp-grid 1|2] [--resp-eqv 0|2] [--resp-eqv-file F] [--resp-chgcons-file F] [--cmbis-grid Q] [--cmbis-constraint N] [--cmbis-dblint] [--cmbis-plot FILE] [--cmbis-mpl] [--nthreads N] [--json]\n"
                "  openmtf orbcomp <file> --method 1|2|3|4|5|6|8|9|10|100 [--orbitals 1,2] [--loba-threshold P] [--mloba] [--frag1 ...] [--frag2 ...] [--atmrad DIR] [--nthreads N] [--json]\n"
                "  openmtf chgint <file.chg> --frag1 LIST --frag2 LIST [--json]\n"
                "  openmtf aom <file> [--out AOM.txt] [--nthreads N]\n"
                "  openmtf bondorder <file> --method 1|2|3|4|5|6|7|8|10|11|20 [--atoms ...] [--bod-mode 1-4] [--bod-file F] [--ibsi-grid 1-5] [--ibsi-igm 1|2|-1] [--out bndmat.txt] [--mcbo-type 0|1|2] [--frag1 ...] [--frag2 ...] [--nthreads N] [--json]\n"
                "  openmtf nbo <NBO-output> [--json]\n"
                "  openmtf weak <file> --option 1|2|4|5 [--grid-quality 1-3] [--scatter] [--cubes] [--set-within lo,hi,v]\n"
                "                [--set-outside lo,hi,v] [--restore] [--screen-covalent] [--f2-range lo,hi] [--nthreads N]\n"
                "  openmtf igm <file> --type 1|-1|2 --frag LIST [--frag LIST ...] [--sl2r 1|2] [--grid-quality 1-3] [--vdwscl S]\n"
                "                [--screen-intra lo,hi] [--set-dg lo,hi,v] [--set-dginter lo,hi,v] [--scatter] [--cubes]\n"
                "                [--pairs i,j] [--pair-grid 1-5] [--pdb] [--nthreads N]   (main menu 20 -> 10/-10/11)\n"
                "  openmtf aigm <traj.xyz> --type 1|-1 --frag LIST --frag LIST [...] [--frames first,last] [--grid-quality 1-3]\n"
                "                [--vdwscl S] [--scatter] [--cubes] [--avgrdg] [--tfi] [--std] [--nthreads N]   (main menu 20 -> 12/-12)\n"
                "  openmtf anci <traj.xyz> [--frames first,last] [--grid-quality 1-3] [--scatter] [--cubes] [--tfi] [--avgdens]\n"
                "                [--nthreads N]   (main menu 20 -> 3)\n"
                "  openmtf vdwpot <file> [--probe Z] [--grid-quality 1-3] [--cubes] [--nthreads N]   (main menu 20 -> 6)\n"
                "  openmtf fuzzy <file> --task 1|2|3|33|4|44|5|6|7|8|9|10|11|12|13|101|99|102|103|104 [--partition 1-5] [--radius -1|1|2|3|4]\n"
                "                [--radius-set Z,R] [--becke-iter N] [--aom-grid 1|2] [--atoms LIST] [--flu-ref Z1,Z2,V] [--func N]\n"
                "                [--orbital k] [--frag1 LIST] [--frag2 LIST] [--ring LIST]... [--set LIST]... [--orbitals LIST]\n"
                "                [--info 1|2|3] [--free Z=path]... [--to-file] [--atomwfn DIR] [--atmrad DIR] [--all-orbitals] [--ispecial2]\n"
                "                [--radpot N --sphpot N --radcut R] [--no-auto-grid] [--no-files] [--nthreads N] [--json]   (main menu 15)\n"
                "  openmtf topo <file> [actions in menu order]   (main menu 2): --func N [--orbital k --iri-type 1|2 first]\n"
                "                --set name=value --restore-defaults --search-atoms LIST --search-frags L1 L2 --search 2|3|4|5\n"
                "                --start x,y,z[,A] --start-atoms i[,j] --start-file F --sphere center|all|LIST --paths 8|9\n"
                "                --summary --cp-summary b|a --cps-txt --load-cps F --add-cp x,y,z,t --delete-cps MODE[:ARGS]\n"
                "                --cpprop N --paths-summary --path-detail N --delete-paths LIST --paths-txt --load-paths F\n"
                "                --retain L1 L2 y|n --bpcp --surfaces N --surpath N --shannon LIST --curvature P DIR --measure SPEC\n"
                "  openmtf basin <file> [actions in menu order]  (main menu 17): --method 1|2|3 --minima --clus-value PCT\n"
                "                --clus-dist N --lowval 1|2|3 [grid: --grid-mode 1-8 --grid-ext 1:D|2:S|3:ISO --spacing D\n"
                "                --counts nx,ny,nz --origin x,y,z --step dx,dy,dz --center x,y,z[,A]|aI[,aJ] --lengths a,b,c]\n"
                "                --gen FUNC [--orbital k first] --regen --load --cluster LIST --info --info-nosort --measure SPEC\n"
                "                --attfile 1-4 --cubes a|LIST:IGRID|b:MONO:DI|c:LIST:VAL --export --integrate FUNC|0|-1:F.cub\n"
                "                --multipoles N|-1|-2 --lidi 1|2[:y] --bom 1|2 --aom 1|2 --mixed 1|2|3:FUNC --mixed-multipoles [y]\n"
                "                --extbasin A:B[,A:B] --help-helv LIST[:ELF:RHO] --orbcomp Q[;Q...] --elf-labels\n"
                "                --centers-from basinana.txt (option 3 expansion centers of another session)\n"
                "                --aim-charges QUALITY [--chg] --aim-di QUALITY\n"
                "  openmtf surface <file> [actions in menu order]  (main menu 12): --surface 1:ISO|2:FUNC:ISO|5:ATOMS|6:ATOMS|10:CUBE:ISO\n"
                "                [--orbital k] --mapped N[:ARG] (3:file.chg, 5:d, 6:n,start,inc) --spacing D --vdw-scale S\n"
                "                --toggle-elim [CRIT] --nbisec N --analyze | --analyze-nomap; post-processing: --surf-cube\n"
                "                --extrema-txt --extrema-pdb --discard-min R --discard-max R --vtx-pdb [S] --vtx-pdb-conect [S]\n"
                "                --vtx-txt --vtx-pqr --area-range FRAG;lo,hi;n[;unit] --dist SPEC --atom-props [y] --frag-props LIST[:y]\n"
                "                --mapfunc-cube --extreme-area type,idx,crit --surf-basins --tri-pdb --discard-ext T:LIST\n"
                "                --merge-ext T:LIST --contact-in LIST[:EL] --contact-out LIST[:EL] --contacts [files] --element-contacts\n"
                "  openmtf gridproc <file.cub> --option 0-20 [--value V] [--value2 V] [--range a,b] [--range2 a,b] [--file2 F]\n"
                "                [--calc 1-22] [--var X|Y|Z] [--atoms LIST] [--frag1 LIST] [--frag2 LIST] [--points 9 numbers]\n"
                "                [--tol T] [--no-project] [--region 0-3] [--vrange a,b] [--cyl 7 numbers] [--sphere 4 numbers]\n"
                "                [--dir X|Y|Z] [--interp curve,pos] [--fractions a,b,c] [--wrap] [--dup n1,n2,n3] [--dup-atoms]\n"
                "                [--export out.cub]   (main menu 13; lengths in Angstrom as in the original prompts)\n"
                "  openmtf geom <file> [actions in menu order]  (structure files and main menu 26/25): --export-xyz|pdb|cif F\n"
                "                --size --size-pdb --mpp --ring --fragdist --avgbond --bla --props --point-report --distmap --mcvol --free-region --cavity\n"
                "                --homa ACTS; operations: --translate --center --rotate --apply-matrix --align --mirror --invert\n"
                "                --plane --scale --reorder --add-atom --remove --crop --connect --restore; cells: --set-cell\n"
                "                --supercell --whole --scale-cell --wrap --translate-axes --center-cell --extract --boundary\n"
                "                --swap-axes --orthocell --transform-cell --primcell --slab --hetero (argument syntax: geometry.hpp)\n"
                "  openmtf modwfn <file> [actions in order]  (main menu 6, 100/200/300/1000 items, 19): --write-wfn|fch|mwfn F\n"
                "                --list-gtf --list-basis --list-orb --orb --cmat --pmat --intmat --fock --fock-export; edits:\n"
                "                --keep-atoms --drop-atoms --swap-gtf --gtf-center|type|exp|coef --set-coef --occ --orbtype --energy\n"
                "                --swap-orb --ene-occ --translate --translate-dup --rotate-xyz --zero-inner --irrep --invert\n"
                "                --split-spin --aufbau; orbital tools: --ab-overlap --orb-centroid --biortho --orb-energy\n"
                "                --lowdin-occ --fch-no --orb-int --combine --intermol-ovlp --orb-corres --coul-exc --atm-bond-dip\n"
                "                --multipole --orb-as-basis --frag-nucatt --swap-occ-ene --edf-info --sanity --hf-energy --gtf-eri\n"
                "                --orb-eri --promol-wfn --orbloc KEYS (argument syntax: modwfn.hpp, orbtools.hpp, orbloc.hpp)\n"
                "  openmtf export <file> --format pdb|pqr|pdb-boundary|xyz|chg|cml|cif|gro|poscar|wfx|wfn|molden|fch|mwfn|mkl|47|cp2k-overlap|gjf|gamess|nwchem|mopac|mrcc|cfour|molpro|molcas|qchem|dalton|qe|orca|psi4|cp2k|bndmat-gjf\n"
                "                --out F [--orca] [--fock gen|FILE] [--mwfn-matrices 0|1|2] [--bohr] [--cp2k KEYS] (100 -> 2 file writers)\n"
                "  openmtf scfmon <Gaussian output> [--last N]   (100 -> 6 SCF convergence table)\n"
                "  openmtf adndp <NBO-output> --actions \"A;B;...\"   (main menu 14; actions: adndp.hpp)\n"
                "  openmtf cdft <file> --actions \"A;B;...\"   (main menu 22; actions: cdft.hpp)\n"
                "  openmtf other <file> --actions \"A;B;...\"  (100/200/300 analyses of P6 M7; actions: otherfunc.hpp)\n"
                "                actions: hfforce corridx ei=I,J fermi=.. sphrad moment=.. sdi=.. cvb=D,H,A rdf=.. intdiff2=.. intdiffabs=..\n"
                "                fukui-shannon=FILE2 fukui-shannon-grid ked intpt=y|n atmrad multicube=.. lolipop=.. orbfit=.. scatter=..\n"
                "                stm=.. fitfunc=.. domain=.. mcbo-search=N|THRES ringring=.. ringrot=.. fitatm=..  (syntax: otherfunc.hpp)\n"
                "  openmtf etsnocv <complex> --frags \"F1;F2;...\" --actions \"A;B;...\"   (main menu 23; actions: ets_nocv.hpp)\n"
                "  openmtf cda <complex> --frags \"F1;F2;...\" --actions \"A;B;...\"   (main menu 16; actions: cda.hpp)\n"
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

int cmd_info(const Wavefunction& w, bool json, bool with_coef) {
  if (!json) {
    std::printf("format: %s\ntitle: %s\n%s\n", w.format.c_str(), w.title.c_str(), to_string(w.kind));
    std::printf("atoms: %d  basis functions: %d  GTFs: %d  orbitals: %d\n", w.natoms(),
                w.basis ? w.basis->nbasis() : 0, w.nprims(), w.nmo());
    for (const auto& msg : w.warnings) std::printf("warning: %s\n", msg.c_str());
    std::printf("electrons total/alpha/beta: %.4f %.4f %.4f\n", w.n_electrons(), w.n_alpha(), w.n_beta());
    std::printf("total energy: %.12f  virial ratio: %.8f\n", w.total_energy, w.virial_ratio);
    if (w.has_edf())
      std::printf("EDF: %zu primitives from %s\n", w.edf.size(), w.edf_source.c_str());
    else if (w.needs_edf())
      std::printf("note: ECP atoms present but no EDF was supplied\n");
    for (int i = 0; i < w.natoms(); ++i) {
      const auto& a = w.atoms[static_cast<size_t>(i)];
      std::printf("%5d %-2s Z=%3d q=%6.2f %16.8f %16.8f %16.8f\n", i + 1, a.symbol.c_str(), a.Z, a.nuclear_charge,
                  a.xyz_bohr[0], a.xyz_bohr[1], a.xyz_bohr[2]);
    }
    return 0;
  }
  std::string o = "{";
  o += "\"format\":" + json_str(w.format) + ",\"title\":" + json_str(w.title);
  o += ",\"kind\":" + std::to_string(static_cast<int>(w.kind)) + ",\"kind_name\":" + json_str(to_string(w.kind));
  o += ",\"natoms\":" + std::to_string(w.natoms()) + ",\"nprims\":" + std::to_string(w.nprims()) +
       ",\"nmo\":" + std::to_string(w.nmo());
  o += ",\"nbasis\":" + std::to_string(w.basis ? w.basis->nbasis() : 0);
  o += ",\"nelec\":" + g17(w.n_electrons()) + ",\"nalpha\":" + g17(w.n_alpha()) + ",\"nbeta\":" + g17(w.n_beta());
  o += ",\"total_energy\":" + g17(w.total_energy) + ",\"virial_ratio\":" + g17(w.virial_ratio);
  o += std::string(",\"needs_edf\":") + (w.needs_edf() ? "true" : "false");
  o += ",\"edf_prims\":" + std::to_string(w.edf.size()) + ",\"edf_source\":" + json_str(w.edf_source);
  o += ",\"atoms\":[";
  for (int i = 0; i < w.natoms(); ++i) {
    const auto& a = w.atoms[static_cast<size_t>(i)];
    o += (i ? "," : "") + std::string("{\"Z\":") + std::to_string(a.Z) + ",\"symbol\":" + json_str(a.symbol) +
         ",\"charge\":" + g17(a.nuclear_charge) + ",\"xyz\":[" + g17(a.xyz_bohr[0]) + "," + g17(a.xyz_bohr[1]) +
         "," + g17(a.xyz_bohr[2]) + "]}";
  }
  o += "],\"gtf\":[";
  for (int j = 0; j < w.nprims(); ++j) {
    const auto& g = w.gtf.prims[static_cast<size_t>(j)];
    o += (j ? "," : "") + std::string("[") + std::to_string(g.center + 1) + "," + json_str(std::string(gtf_name(g.type))) +
         "," + g17(g.exp) + "]";
  }
  o += "],\"orbitals\":[";
  for (int i = 0; i < w.nmo(); ++i) {
    o += (i ? "," : "") + std::string("[") + g17(w.energy[static_cast<size_t>(i)]) + "," +
         g17(w.occ[static_cast<size_t>(i)]) + "," + std::to_string(static_cast<int>(w.spin[static_cast<size_t>(i)])) +
         "]";
  }
  o += "]";
  if (with_coef) {  // GTF-level orbital coefficients, row per orbital (diagnostics)
    o += ",\"gtf_coef\":[";
    for (int i = 0; i < w.nmo(); ++i) {
      o += i ? ",[" : "[";
      for (int j = 0; j < w.nprims(); ++j) o += (j ? "," : "") + g17(w.gtf.coef(i, j));
      o += "]";
    }
    o += "]";
  }
  o += "}\n";
  std::fputs(o.c_str(), stdout);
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
int cmd_orthonorm(const Wavefunction& w, bool json) {
  if (!w.basis) throw std::invalid_argument("orthonorm: this format has no basis-function layer");
  const BasisSet& B0 = *w.basis;
  const Eigen::MatrixXd S = overlap(B0, w.atoms);
  const Eigen::MatrixXd& C = w.basis_coef;
  const Eigen::MatrixXd M = C * S * C.transpose();
  const bool molden = (w.format == "molden");
  const Eigen::MatrixXd dC = molden ? Eigen::MatrixXd::Constant(C.rows(), C.cols(), 5e-13)
                                    : Eigen::MatrixXd(5e-9 * C.cwiseAbs());
  Eigen::MatrixXd Bnd = dC * (S * C.transpose()).cwiseAbs() + (C * S).cwiseAbs() * dC.transpose();
  for (size_t ish = 0; ish < B0.shells.size(); ++ish) {
    for (size_t p = 0; p < B0.shells[ish].exps.size(); ++p) {
      for (int which = 0; which < 2; ++which) {  // 0: exponent, 1: contraction coefficient
        const double x = which == 0 ? B0.shells[ish].exps[p] : B0.shells[ish].coefs[p];
        if (x == 0) continue;
        const double eps = molden ? 5e-11 : 5e-9 * std::abs(x);
        const double h = 1e-5 * std::abs(x);
        BasisSet Bp = B0, Bm = B0;
        (which == 0 ? Bp.shells[ish].exps[p] : Bp.shells[ish].coefs[p]) = x + h;
        (which == 0 ? Bm.shells[ish].exps[p] : Bm.shells[ish].coefs[p]) = x - h;
        const Eigen::MatrixXd dS = (overlap(Bp, w.atoms) - overlap(Bm, w.atoms)) / (2 * h);
        Bnd += eps * (C * dS * C.transpose()).cwiseAbs();
      }
    }
  }
  Bnd.array() += 1e-12;
  std::vector<int> present, occd;
  for (int i = 0; i < w.nmo(); ++i)
    if (C.row(i).squaredNorm() > 0) {
      present.push_back(i);
      if (w.occ[static_cast<size_t>(i)] != 0) occd.push_back(i);
    }
  struct Res {
    double dev = 0, ratio = 0, dev_at = 0, bnd_at = 0;
    int a = -1, b = -1;
  };
  auto scan = [&](const std::vector<int>& idx) {
    Res r;
    for (int a : idx)
      for (int b : idx) {
        const Spin sa = w.spin[static_cast<size_t>(a)], sb = w.spin[static_cast<size_t>(b)];
        if (sa != sb && sa != Spin::AlphaBeta && sb != Spin::AlphaBeta) continue;
        const double d = std::abs(M(a, b) - (a == b ? 1.0 : 0.0));
        r.dev = std::max(r.dev, d);
        const double q = d / Bnd(a, b);
        if (q > r.ratio) {
          r.ratio = q;
          r.a = a;
          r.b = b;
          r.dev_at = d;
          r.bnd_at = Bnd(a, b);
        }
      }
    return r;
  };
  const Res all = scan(present), occ = scan(occd);
  const double smin = S.diagonal().minCoeff(), smax = S.diagonal().maxCoeff();
  if (json)
    std::printf("{\"nbasis\":%d,\"n_present\":%zu,\"n_occupied\":%zu,\"max_dev_present\":%.17g,"
                "\"max_dev_occupied\":%.17g,\"max_ratio_present\":%.17g,\"worst_pair\":[%d,%d],"
                "\"dev_at_worst\":%.17g,\"bound_at_worst\":%.17g,"
                "\"max_ratio_occupied\":%.17g,\"diagS_min\":%.17g,\"diagS_max\":%.17g,\"pass\":%s}\n",
                static_cast<int>(S.rows()), present.size(), occd.size(), all.dev, occ.dev, all.ratio, all.a + 1,
                all.b + 1, all.dev_at, all.bnd_at, occ.ratio, smin, smax, all.ratio <= 1.0 ? "true" : "false");
  else
    std::printf("nbasis %d  orbitals present %zu (occupied %zu)\nmax |CSC^T - I|: present %.3e  occupied %.3e\n"
                "worst |CSC^T - I| / bound: %.3f at orbitals %d,%d (|dev| %.3e, bound %.3e); occupied %.3f -> %s\n"
                "diag(S) range: %.15f .. %.15f\n",
                static_cast<int>(S.rows()), present.size(), occd.size(), all.dev, occ.dev, all.ratio, all.a + 1,
                all.b + 1, all.dev_at, all.bnd_at, occ.ratio, all.ratio <= 1.0 ? "PASS" : "FAIL", smin, smax);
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
              int nthreads, bool json) {
  for (auto& p : pts)
    for (double& x : p) x *= unit;
  EvalOptions opt;
  opt.nthreads = nthreads;
  auto D = density(w, pts, deriv, opt);
  std::vector<int> orbs0;
  for (int k : orbs1) orbs0.push_back(k - 1);
  Eigen::MatrixXd Oscale;
  Eigen::MatrixXd O = orbital_values(w, pts, orbs0, opt, &Oscale);
  if (!json) {
    for (size_t p = 0; p < pts.size(); ++p) {
      const auto i = static_cast<Eigen::Index>(p);
      std::printf("point %zu (Bohr): %.10f %.10f %.10f\n", p + 1, pts[p][0], pts[p][1], pts[p][2]);
      std::printf("  rho %.10E  alpha %.10E  beta %.10E  spin %.10E\n", D.rho(i), D.rho_alpha(i), D.rho_beta(i),
                  D.rho_alpha(i) - D.rho_beta(i));
      if (deriv >= 1) std::printf("  grad %.10E %.10E %.10E\n", D.grad(i, 0), D.grad(i, 1), D.grad(i, 2));
      if (deriv >= 2) {
        const auto& H = D.hess[p];
        std::printf("  laplacian %.10E\n", H.trace());
        for (int r = 0; r < 3; ++r) std::printf("  hess %.10E %.10E %.10E\n", H(r, 0), H(r, 1), H(r, 2));
      }
      for (size_t k = 0; k < orbs1.size(); ++k)
        std::printf("  orbital %d: %.10E\n", orbs1[k], O(i, static_cast<Eigen::Index>(k)));
    }
    return 0;
  }
  std::string o = "{\"npoints\":" + std::to_string(pts.size()) + ",\"points\":[";
  auto arr = [&](auto get) {
    std::string s = "[";
    for (size_t p = 0; p < pts.size(); ++p) s += (p ? "," : "") + get(static_cast<Eigen::Index>(p));
    return s + "]";
  };
  for (size_t p = 0; p < pts.size(); ++p)
    o += (p ? "," : "") + std::string("[") + g17(pts[p][0]) + "," + g17(pts[p][1]) + "," + g17(pts[p][2]) + "]";
  o += "],\"rho\":" + arr([&](auto i) { return g17(D.rho(i)); });
  o += ",\"rho_alpha\":" + arr([&](auto i) { return g17(D.rho_alpha(i)); });
  o += ",\"rho_beta\":" + arr([&](auto i) { return g17(D.rho_beta(i)); });
  if (deriv >= 1)
    o += ",\"grad\":" + arr([&](auto i) {
      return "[" + g17(D.grad(i, 0)) + "," + g17(D.grad(i, 1)) + "," + g17(D.grad(i, 2)) + "]";
    });
  if (deriv >= 2)
    o += ",\"hess\":" + arr([&](auto i) {
      const auto& H = D.hess[static_cast<size_t>(i)];
      std::string s = "[";
      for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) s += (r || c ? "," : "") + g17(H(r, c));
      return s + "]";
    });
  o += ",\"orbitals\":{";
  for (size_t k = 0; k < orbs1.size(); ++k)
    o += (k ? "," : "") + std::string("\"") + std::to_string(orbs1[k]) +
         "\":" + arr([&](auto i) { return g17(O(i, static_cast<Eigen::Index>(k))); });
  o += "},\"orbital_abs_scale\":{";
  for (size_t k = 0; k < orbs1.size(); ++k)
    o += (k ? "," : "") + std::string("\"") + std::to_string(orbs1[k]) +
         "\":" + arr([&](auto i) { return g17(Oscale(i, static_cast<Eigen::Index>(k))); });
  o += "}}\n";
  std::fputs(o.c_str(), stdout);
  return 0;
}

// Fortran Ew.d output (0.ddddE+xx; 3-digit exponents drop the 'E' as Fortran does), right-justified to width w
std::string fortran_E(double x, int w, int d) { return detail::fmt_E(x, w, d); }  // Fortran Ew.d

int cmd_integrate(const Wavefunction& w, int func, const FuncParams& par, int radpot, int sphpot, double radcut,
                  int nthreads, bool json) {
  if (!is_standard_func(func)) throw std::invalid_argument("--func must be 1..25 or 44");
  const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, nthreads);
  EvalOptions opt;
  opt.nthreads = nthreads;
  const IntegralResult R = integrate(w, static_cast<Func>(func), g, par, opt);
  if (json) {
    std::string o = "{\"func\":" + std::to_string(func) + ",\"radpot\":" + std::to_string(radpot) +
                    ",\"sphpot\":" + std::to_string(sphpot) + ",\"iradcut\":" + std::to_string(g.iradcut) +
                    ",\"npoints\":" + std::to_string(g.pts.size()) + ",\"total\":" + g17(R.total) + ",\"per_atom\":[";
    for (size_t i = 0; i < R.per_atom.size(); ++i) o += (i ? "," : "") + g17(R.per_atom[i]);
    o += "],\"accumulated\":[";
    for (size_t i = 0; i < R.accumulated.size(); ++i) o += (i ? "," : "") + g17(R.accumulated[i]);
    o += "]";
    if (func == 9 || func == 10) o += ",\"elf_sqr\":" + g17(R.elf_sqr) + ",\"elf_sqr_r2\":" + g17(R.elf_sqr_r2);
    o += "}\n";
    std::fputs(o.c_str(), stdout);
    return 0;
  }
  std::printf(" Radial points:%5d    Angular points:%5d   Total:%10d per center\n", radpot, sphpot, radpot * sphpot);
  for (size_t i = 0; i < R.per_atom.size(); ++i)
    std::printf(" Accumulated value:%20.10f  Current center:%20.10f\n", R.accumulated[i], R.per_atom[i]);
  std::printf("\n Final result:%20.10f\n", R.total);
  if (func == 9 || func == 10) {  // intfunc extra lines for ELF / LOL
    const char* nm = func == 9 ? "ELF" : "LOL";
    std::printf("\n int(%s*r2*%s):%s Bohr\n", nm, nm, detail::fmt_E(R.elf_sqr_r2, 14, 6).c_str());
    std::printf(" int(%s*%s):   %s\n", nm, nm, detail::fmt_E(R.elf_sqr, 14, 6).c_str());
    std::printf(" Spherically symmetric average %s:%s Bohr\n", nm,
                detail::fmt_F(std::sqrt(R.elf_sqr_r2 / R.elf_sqr), 12, 6).c_str());
  }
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
  if (!is_standard_func(func)) throw std::invalid_argument("--func must be 1..25 or 44");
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
             bool json) {
  if (!is_standard_func(func)) throw std::invalid_argument("--func must be 1..25 or 44");
  for (auto& p : pts)
    for (double& c : p) c *= unit;
  EvalOptions opt;
  opt.nthreads = nthreads;
  const Eigen::VectorXd v = evaluate(w, static_cast<Func>(func), pts, par, opt);
  if (!json) {
    for (Eigen::Index i = 0; i < v.size(); ++i) std::printf("%.17g\n", v(i));
    return 0;
  }
  std::string o = "{\"func\":" + std::to_string(func) + ",\"values\":[";
  for (Eigen::Index i = 0; i < v.size(); ++i) o += (i ? "," : "") + num_json(v(i));
  o += "]}\n";
  std::fputs(o.c_str(), stdout);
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

// Main menu 20 options 10 / -10 / 11 (IGM, mIGM, IGMH). Fragments: repeated --frag LIST ("a" = whole system for a single
// fragment, "c" = atoms not in the previous fragments, last fragment only). Post-processing in this order:
// --screen-intra (5), --set-dg (7), --set-dginter (8), then --scatter (2: output.txt), --cubes (3), --pairs i,j (6).
int cmd_igm(int argc, char** argv) {
  const std::string file = argv[2];
  int type = 1, quality = 1, sl2r = 0, nthreads = 1, pair_grid = 2;
  double vdwscl = 0;
  bool scatter = false, cubes = false, pdb = false;
  std::vector<std::string> frags;
  std::string screen, setdg, setinter, pairs;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--type") type = std::stoi(next());
    else if (a == "--frag") frags.push_back(next());
    else if (a == "--sl2r") sl2r = std::stoi(next());
    else if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--vdwscl") vdwscl = std::stod(next());
    else if (a == "--nthreads") nthreads = resolve_nthreads(std::stoi(next()));
    else if (a == "--scatter") scatter = true;
    else if (a == "--cubes") cubes = true;
    else if (a == "--screen-intra") screen = next();
    else if (a == "--set-dg") setdg = next();
    else if (a == "--set-dginter") setinter = next();
    else if (a == "--pairs") pairs = next();
    else if (a == "--pair-grid") pair_grid = std::stoi(next());
    else if (a == "--pdb") pdb = true;
    else throw std::invalid_argument("unknown option " + a);
  }
  auto write_file = [](const std::string& path, const std::string& text) { g_out.file(path, text); };
  const Wavefunction w = read_wavefunction(file);
  IgmOptions o;
  o.type = type;
  o.sl2r = sl2r;
  o.vdw_scale = vdwscl;
  o.nthreads = nthreads;
  if (frags.empty()) throw std::invalid_argument("define fragments with --frag");
  for (size_t f = 0; f < frags.size(); ++f) {
    std::vector<int> atoms;
    if (frags[f].find('a') != std::string::npos) {
      for (int i = 1; i <= w.natoms(); ++i) atoms.push_back(i);
    } else if (frags[f].find('c') != std::string::npos && frags.size() > 1 && f + 1 == frags.size()) {
      for (int i = 1; i <= w.natoms(); ++i) {
        bool used = false;
        for (const auto& prev : o.fragments) used = used || std::find(prev.begin(), prev.end(), i) != prev.end();
        if (!used) atoms.push_back(i);
      }
      g_out.print(strf("%5d atoms have been selected as fragment%3d\n", static_cast<int>(atoms.size()), static_cast<int>(f + 1)));
    } else {
      for (int x : fragment_arg(frags[f])) atoms.push_back(x);
    }
    o.fragments.push_back(atoms);
  }
  IgmResult r = igm_analysis(w, igm_grid(w, quality), o);
  const GridSpec& g = r.grid;
  if (g.vectors)  // periodic: setgrid_for_PBC (grid vectors along the cell)
    g_out.print(grid_setup_text(g));
  else
    g_out.print(strf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
                detail::fmt_F(g.dz, 12, 6).c_str()));
  g_out.print(r.report);
  auto three = [](const std::string& spec, const char* what) {
    const auto v = parse_list(spec);
    if (v.size() != 3) throw std::invalid_argument(std::string(what) + " needs low,high,value");
    return v;
  };
  if (!screen.empty()) {
    const auto v = parse_list(screen);
    if (v.size() != 2) throw std::invalid_argument("--screen-intra needs low,high");
    igm_screen_intra(r, v[0], v[1]);
  }
  if (!setdg.empty()) {
    const auto v = three(setdg, "--set-dg");
    igm_set_outside(r, false, v[0], v[1], v[2]);
  }
  if (!setinter.empty()) {
    const auto v = three(setinter, "--set-dginter");
    igm_set_outside(r, true, v[0], v[1], v[2]);
  }
  if (scatter) write_file("output.txt", igm_scatter_text(r));
  if (cubes) {
    write_file("sl2r.cub", igm_cube_text(w, r, "sl2r"));
    write_file("dg_inter.cub", igm_cube_text(w, r, "dg_inter"));
    if (vdwscl == 0) {
      write_file("dg_intra.cub", igm_cube_text(w, r, "dg_intra"));
      write_file("dg.cub", igm_cube_text(w, r, "dg"));
    }
  }
  if (!pairs.empty()) {
    const auto v = parse_list(pairs);
    if (v.size() != 2) throw std::invalid_argument("--pairs needs i,j");
    const int fi = static_cast<int>(v[0]), fj = static_cast<int>(v[1]);
    const IgmAtomPairs ap = igm_atom_pairs(w, r, fi, fj, pair_grid);
    g_out.print(ap.warning);
    write_file("atmdg.txt", ap.atmdg_txt);
    write_file("IBSIW.txt", ap.ibsiw_txt);
    if (pdb) write_file("atmdg.pdb", ap.atmdg_pdb);
  }
  g_out.add_grid(g.org, {g.dx, g.dy, g.dz}, g.nx, g.ny, g.nz);
  return g_out.finish();
}

// Main menu 20 options 1/2/4/5 (funcvsfunc): grid of sign(lambda2)rho and RDG / IRI / DORI, then the post-processing
// steps in this order: --set-within (-2), --set-outside (-3), --restore (-4), --screen-covalent (9), outputs
// (--scatter: output.txt (2), --cubes: func1.cub/func2.cub (3), --f2-range: output.txt (8)).
int cmd_weak(int argc, char** argv) {
  const std::string file = argv[2];
  int option = 0, quality = 1, nthreads = 1;
  bool scatter = false, cubes = false, restore = false, screen = false;
  std::string within, outside, f2range;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--option") option = std::stoi(next());
    else if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--nthreads") nthreads = resolve_nthreads(std::stoi(next()));
    else if (a == "--scatter") scatter = true;
    else if (a == "--cubes") cubes = true;
    else if (a == "--set-within") within = next();
    else if (a == "--set-outside") outside = next();
    else if (a == "--restore") restore = true;
    else if (a == "--screen-covalent") screen = true;
    else if (a == "--f2-range") f2range = next();
    else throw std::invalid_argument("unknown option " + a);
  }
  auto write_file = [](const std::string& path, const std::string& text) { g_out.file(path, text); };
  const Wavefunction w = read_wavefunction(file);
  EvalOptions eo;
  eo.nthreads = nthreads;
  WeakScatter sc = weak_scatter(w, option, weak_grid(w, quality), {}, eo);
  const GridSpec& g = sc.grid;
  if (g.vectors)  // periodic: setgrid_for_PBC (grid vectors along the cell)
    g_out.print(grid_setup_text(g));
  else
    g_out.print(strf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
                detail::fmt_F(g.dz, 12, 6).c_str()));
  auto setf = [&](const std::string& spec, bool in) {
    const auto v = parse_list(spec);
    if (v.size() != 3) throw std::invalid_argument("--set-within/--set-outside need low,high,value");
    weak_set_f2(sc, in, v[0], v[1], v[2]);
  };
  if (!within.empty()) setf(within, true);
  if (!outside.empty()) setf(outside, false);
  if (restore) weak_restore_f2(sc);
  if (screen) weak_screen_covalent(sc);
  if (scatter) write_file("output.txt", weak_scatter_text(sc));
  if (cubes) {
    write_file("func1.cub", weak_cube_text(w, sc, 1));
    write_file("func2.cub", weak_cube_text(w, sc, 2));
  }
  if (!f2range.empty()) {
    const auto v = parse_list(f2range);
    if (v.size() != 2) throw std::invalid_argument("--f2-range needs low,high");
    const GridProcText r = weak_points_in_f2_range(sc, v[0], v[1]);
    write_file("output.txt", r.file);
    g_out.print(r.report);
  }
  g_out.add_grid(g.org, {g.dx, g.dy, g.dz}, g.nx, g.ny, g.nz);
  return g_out.finish();
}

// Main menu 13 (procgriddata) on a cube file: one option per run; the files the original writes (output.txt, grid.xyz,
// intcurve.txt, locintcurve.txt, pleavgcurve.txt) go to the current folder, --export writes the grid afterwards.
int cmd_gridproc(int argc, char** argv) {
  const std::string file = argv[2];
  int option = -100, calc = -1, region = 0, nthreads_unused = 1;
  VaspGridOptions vasp;
  (void)nthreads_unused;
  double value = 0, value2 = 0, tol = 0;
  bool project = true, wrap = false, dup_atoms = false, have_value = false, have_value2 = false;
  std::string file2, var = "X", atoms, frag1, frag2, points, range, range2, vrange, cyl, sphere, dir = "Z", fractions,
      dup, exportpath;
  std::vector<std::string> interps;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--option") option = std::stoi(next());
    else if (a == "--calc") calc = std::stoi(next());
    else if (a == "--value") value = std::stod(next()), have_value = true;
    else if (a == "--value2") value2 = std::stod(next()), have_value2 = true;
    else if (a == "--file2") file2 = next();
    else if (a == "--var") var = next();
    else if (a == "--atoms") atoms = next();
    else if (a == "--frag1") frag1 = next();
    else if (a == "--frag2") frag2 = next();
    else if (a == "--points") points = next();
    else if (a == "--tol") tol = std::stod(next());
    else if (a == "--no-project") project = false;
    else if (a == "--range") range = next();
    else if (a == "--range2") range2 = next();
    else if (a == "--vrange") vrange = next();
    else if (a == "--region") region = std::stoi(next());
    else if (a == "--cyl") cyl = next();
    else if (a == "--sphere") sphere = next();
    else if (a == "--dir") dir = next();
    else if (a == "--interp") interps.push_back(next());
    else if (a == "--fractions") fractions = next();
    else if (a == "--wrap") wrap = true;
    else if (a == "--dup") dup = next();
    else if (a == "--dup-atoms") dup_atoms = true;
    else if (a == "--export") exportpath = next();
    else if (a == "--vasp-second") vasp.second = true;  // VASP grid files: the original's y/n questions
    else if (a == "--chg-density") vasp.chg_density = true;
    else if (a == "--locpot-esp") vasp.locpot_esp = true;
    else if (a == "--locpot-au") vasp.locpot_au = true;
    else if (a == "--nthreads") nthreads_unused = std::stoi(next());
    else throw std::invalid_argument("unknown option " + a);
  }
  auto pair_arg = [](const std::string& s, const char* what) {
    const auto v = parse_list(s);
    if (v.size() != 2) throw std::invalid_argument(std::string(what) + " needs two numbers");
    return std::pair<double, double>{v[0], v[1]};
  };
  auto ints = [](const std::string& s) {
    std::vector<int> r;
    for (int x : fragment_arg(s)) r.push_back(x);
    return r;
  };
  auto write_file = [](const std::string& path, const std::string& text) { g_out.file(path, text); };
  Cube c = read_grid_file(file, vasp);
  GridProcText r;
  if (option == 0) {
    if (exportpath.empty()) throw std::invalid_argument("option 0 needs --export PATH");
  } else if (option == 1) {
    r = gridproc_all_points(c);
  } else if (option >= 2 && option <= 4) {
    if (!have_value) throw std::invalid_argument("options 2-4 need --value (Angstrom)");
    r = gridproc_plane(c, option, value);
  } else if (option >= 5 && option <= 7) {
    const auto p = pair_arg(range, "--range");
    r = gridproc_plane_average(c, option, p.first, p.second);
  } else if (option == 8) {
    const auto v = ints(atoms);
    if (v.size() != 3) throw std::invalid_argument("option 8 needs --atoms i,j,k");
    r = gridproc_plane_atoms(c, {v[0], v[1], v[2]}, tol, project);
  } else if (option == 9) {
    const auto v = parse_list(points);
    if (v.size() != 9) throw std::invalid_argument("option 9 needs --points x1,y1,z1,x2,y2,z2,x3,y3,z3 (Angstrom)");
    r = gridproc_plane_points(c, {Vec3{v[0], v[1], v[2]}, Vec3{v[3], v[4], v[5]}, Vec3{v[6], v[7], v[8]}}, tol, project);
  } else if (option == 10) {
    const auto p = pair_arg(range, "--range");
    r = gridproc_value_range(c, p.first, p.second);
  } else if (option == 11) {
    std::optional<Cube> other;
    if (!file2.empty()) other = read_cube(file2);
    r = gridproc_calculate(c, calc, value, other ? &*other : nullptr, var.empty() ? 'X' : var[0]);
  } else if (option == 12) {
    if (file2.empty() || !have_value || !have_value2)
      throw std::invalid_argument("option 12 needs --value V --value2 DEVIATION% --file2 F");
    r = gridproc_map_isosurface(c, value, value2, read_cube(file2));
  } else if (option == 13) {
    r = gridproc_set_by_atom_distance(c, value, value2, ints(atoms));
  } else if (option == 14) {
    r = gridproc_set_outside_overlap(c, value, value2, ints(frag1), ints(frag2));
  } else if (option == 15) {
    const auto p = pair_arg(range, "--range");
    r = gridproc_set_range(c, p.first, p.second, value2);
  } else if (option == 16) {
    const auto p = pair_arg(range, "--range"), q = pair_arg(range2, "--range2");
    r = gridproc_scale_range(c, p.first, p.second, q.first, q.second);
  } else if (option == 17) {
    GridStatOptions o;
    o.region = region;
    if (!vrange.empty()) o.value_range = pair_arg(vrange, "--vrange");
    if (region == 2) {
      const auto v = parse_list(cyl);
      if (v.size() != 7) throw std::invalid_argument("--cyl x1,y1,z1,x2,y2,z2,radius (Angstrom)");
      o.cylinder_end1_angstrom = {v[0], v[1], v[2]};
      o.cylinder_end2_angstrom = {v[3], v[4], v[5]};
      o.cylinder_radius_angstrom = v[6];
    } else if (region == 3) {
      const auto v = parse_list(sphere);
      if (v.size() != 4) throw std::invalid_argument("--sphere x,y,z,radius (Angstrom)");
      o.sphere_center_angstrom = {v[0], v[1], v[2]};
      o.sphere_radius_angstrom = v[3];
    }
    r = gridproc_statistics(c, o);
    if (region != 0) write_file("grid.xyz", r.file);
    r.file.clear();
  } else if (option == 18) {
    std::optional<std::pair<double, double>> rg;
    if (!range.empty()) rg = pair_arg(range, "--range");
    const IntegralCurves ic = gridproc_integral_curves(c, dir.empty() ? 'Z' : dir[0], rg);
    r.report = ic.report;
    write_file("intcurve.txt", ic.intcurve_txt);
    write_file("locintcurve.txt", ic.locintcurve_txt);
    write_file("pleavgcurve.txt", ic.pleavgcurve_txt);
    for (const std::string& s : interps) {  // "curve,position_bohr"
      const auto p = pair_arg(s, "--interp");
      r.report += " The value is " + detail::fmt_1PE(ic.interpolate(static_cast<int>(p.first), p.second), 18, 8, 2) + "\n";
    }
  } else if (option == 19) {
    const auto v = parse_list(fractions);
    if (v.size() != 3) throw std::invalid_argument("option 19 needs --fractions a,b,c (0 = no translation)");
    r = gridproc_translate(c, v[0], v[1], v[2], wrap);
  } else if (option == 20) {
    const auto v = parse_list(dup);
    if (v.size() != 3) throw std::invalid_argument("option 20 needs --dup n1,n2,n3");
    r = gridproc_duplicate(c, static_cast<int>(v[0]), static_cast<int>(v[1]), static_cast<int>(v[2]), dup_atoms);
  } else {
    throw std::invalid_argument("--option must be 0-20");
  }
  if (!r.file.empty()) write_file("output.txt", r.file);
  g_out.print(r.report);
  if (!exportpath.empty()) {
    const GridProcText e = gridproc_export_cube(c);
    g_out.print(e.report);
    write_file(exportpath, e.file);
  }
  g_out.add("grid", "{\"origin_bohr\":" + json_vec3(c.org) + ",\"axes_bohr\":[" + json_vec3(c.axes[0]) + "," +
                        json_vec3(c.axes[1]) + "," + json_vec3(c.axes[2]) + "],\"n\":[" + std::to_string(c.nx) + "," +
                        std::to_string(c.ny) + "," + std::to_string(c.nz) + "]}");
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

// Main menu 2 (topology analysis): the options are menu actions executed in the order given, on one session.
// Files (CPs.txt, paths.txt, CPprop.txt, bpcp.txt, surpath.txt) are written to the working directory.
int cmd_topo(int argc, char** argv) {
  const std::string file = argv[2];
  int nthreads = 1;
  for (int i = 3; i < argc; ++i)
    if (std::string(argv[i]) == "--nthreads" && i + 1 < argc) nthreads = resolve_nthreads(std::stoi(argv[i + 1]));
  Topology t(read_wavefunction(file), nthreads);
  std::string out = t.entry_report();
  FuncParams par;
  int iri_type = 1;
  auto write_file = [](const std::string& path, const std::string& text) { g_out.file(path, text); };
  auto read_text = [](const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  };
  auto point_arg = [](const std::string& v) {  // x,y,z[,A]
    std::string s = v;
    bool ang = false;
    for (char& c : s)
      if (c == 'A' || c == 'a') {
        ang = true;
        c = ' ';
      }
    const auto x = parse_list(s);
    if (x.size() != 3) throw std::invalid_argument("point needs x,y,z");
    Vec3 p{x[0], x[1], x[2]};
    if (ang)
      for (auto& c : p) c /= 0.529177210903;
    return p;
  };
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    TopoParams& p = t.params();
    if (a == "--nthreads") next();
    else if (a == "--orbital") par.orbital = std::stoi(next()) - 1;
    else if (a == "--iri-type") iri_type = std::stoi(next());
    else if (a == "--func") out += t.select_function(std::stoi(next()), par, iri_type);
    else if (a == "--set") {
      const std::string kv = next();
      const size_t eq = kv.find('=');
      if (eq == std::string::npos) throw std::invalid_argument("--set needs name=value");
      const std::string k = kv.substr(0, eq), v = kv.substr(eq + 1);
      const auto x = parse_list(v);
      if (k == "maxcyc") p.maxcyc = std::stoi(v);
      else if (k == "stepscale") p.stepscale = std::stod(v);
      else if (k == "gradconv") p.gradconv = std::stod(v);
      else if (k == "dispconv") p.dispconv = std::stod(v);
      else if (k == "minicpdis") p.minicpdis = std::stod(v);
      else if (k == "vdwsumcrit") p.vdwsumcrit = std::stod(v);
      else if (k == "singularcrit") p.singularcrit = std::stod(v);
      else if (k == "trustrad") p.trustrad = std::stod(v);
      else if (k == "method") p.method = std::stoi(v);
      else if (k == "range" && x.size() == 2) { p.value_low = x[0]; p.value_high = x[1]; }
      else if (k == "maxpathpt") p.maxpathpttry = std::stoi(v);
      else if (k == "pathstep") p.pathstepsize = std::stod(v);
      else if (k == "pathfin") p.discritpathfin = std::stod(v);
      else if (k == "nsurfpt") p.nsurfpt = std::stoi(v);
      else if (k == "nsurfpath") p.nsurfpathpercp = std::stoi(v);
      else if (k == "surfstep") p.surfpathstpsiz = std::stod(v);
      else if (k == "sphrad") p.sphrad = std::stod(v);
      else if (k == "numsearchpt") p.numsearchpt = std::stoi(v);
      else if (k == "sphcen" && x.size() == 3) p.sphcen = {x[0], x[1], x[2]};
      else throw std::invalid_argument("unknown parameter " + k);
    } else if (a == "--restore-defaults") t.restore_search_defaults();
    else if (a == "--search-atoms") out += t.set_search_atoms(fragment_arg(next()));
    else if (a == "--search-frags") {
      const Fragment f1 = fragment_arg(next());
      out += t.set_search_fragments(f1, fragment_arg(next()));
    } else if (a == "--search") {
      const int m = std::stoi(next());
      if (m == 2) out += t.search_nuclei();
      else if (m == 3) out += t.search_pairs();
      else if (m == 4) out += t.search_triangles();
      else if (m == 5) out += t.search_pyramids();
      else throw std::invalid_argument("--search takes 2, 3, 4 or 5");
    } else if (a == "--start") out += t.search_from_points({point_arg(next())});
    else if (a == "--start-atoms") {
      const Fragment f = fragment_arg(next());
      const auto& at = t.wavefunction().atoms;
      Vec3 s = at.at(static_cast<size_t>(f.at(0) - 1)).xyz_bohr;
      if (f.size() == 2) {
        const Vec3& b = at.at(static_cast<size_t>(f[1] - 1)).xyz_bohr;
        s = {(s[0] + b[0]) / 2, (s[1] + b[1]) / 2, (s[2] + b[2]) / 2};
      }
      out += t.search_from_points({s});
    } else if (a == "--start-file") {  // one x y z (Bohr) per line
      std::istringstream in(read_text(next()));
      std::string line;
      std::vector<Vec3> pts;
      std::vector<std::string> lines;
      while (std::getline(in, line)) {
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        const auto x = parse_list(line);
        if (x.size() < 3) throw std::invalid_argument("bad starting point line: " + line);
        pts.push_back({x[0], x[1], x[2]});
        lines.push_back(" Doing starting point:" + detail::fmt_F(static_cast<double>(pts.size()), 0, 0).substr(0, 0) +
                        std::string(6 - std::min<size_t>(6, std::to_string(pts.size()).size()), ' ') + std::to_string(pts.size()) +
                        "   X,Y,Z:" + detail::fmt_F(x[0], 12, 6) + detail::fmt_F(x[1], 12, 6) + detail::fmt_F(x[2], 12, 6) + " Bohr\n");
      }
      out += t.search_from_points(pts, lines);
    } else if (a == "--sphere") {
      const std::string v = next();
      std::vector<int> cen;
      if (v == "all") for (int k = 1; k <= t.wavefunction().natoms(); ++k) cen.push_back(k);
      else if (v != "center") for (int k : fragment_arg(v)) cen.push_back(k);
      out += t.search_sphere(cen);
    } else if (a == "--paths") {
      const int k = std::stoi(next());
      out += t.generate_paths(k == 9 ? 2 : 1);
    } else if (a == "--summary") out += t.summary();
    else if (a == "--cp-summary") out += t.cp_summary(next() == "a");
    else if (a == "--cps-full") {  // full-precision CP list (index x y z type), Bohr
      for (size_t k = 0; k < t.cps().size(); ++k)
        out += std::to_string(k + 1) + " " + g17(t.cps()[k].r[0]) + " " + g17(t.cps()[k].r[1]) + " " + g17(t.cps()[k].r[2]) +
               " " + std::to_string(t.cps()[k].type) + "\n";
    }
    else if (a == "--cps-txt") {
      write_file("CPs.txt", t.cps_txt());
      out += " Done, CP information has been saved to CPs.txt in current folder\n Note: The last column is CP type, 1=(3,-3) 2=(3,-1) 3=(3,+1) 4=(3,+3)\n";
    } else if (a == "--load-cps") out += t.load_cps_txt(read_text(next()));
    else if (a == "--add-cp") {
      const auto x = parse_list(next());
      if (x.size() != 4) throw std::invalid_argument("--add-cp needs x,y,z,type");
      out += t.add_cp({x[0], x[1], x[2]}, static_cast<int>(x[3]));
    } else if (a == "--delete-cps") {  // mode[:args]: -1 | 1:LIST | 2:lo,hi | 3..6 | 7:factor:LIST
      const std::string v = next();
      const size_t c1 = v.find(':');
      const int mode = std::stoi(v.substr(0, c1));
      if (mode == 1) out += t.delete_cps(1, fragment_arg(v.substr(c1 + 1)));
      else if (mode == 2) { const auto x = parse_list(v.substr(c1 + 1)); out += t.delete_cps(2, {}, x.at(0), x.at(1)); }
      else if (mode == 7) {
        const size_t c2 = v.find(':', c1 + 1);
        out += t.delete_cps(7, fragment_arg(v.substr(c2 + 1)), 0, 0, std::stod(v.substr(c1 + 1, c2 - c1 - 1)));
      } else out += t.delete_cps(mode);
    } else if (a == "--cpprop") {
      const int k = std::stoi(next());
      std::string ft;
      out += t.cp_properties(k, &ft);
      if (k == 0 || k == -1) write_file("CPprop.txt", ft);
    } else if (a == "--paths-summary") out += t.path_summary();
    else if (a == "--path-detail") out += t.path_detail(std::stoi(next()));
    else if (a == "--delete-paths") {
      const std::string v = next();
      out += t.delete_paths(v == "0" ? std::vector<int>{0} : fragment_arg(v));
    } else if (a == "--paths-txt") {
      write_file("paths.txt", t.paths_txt());
      out += " Done, path information has been saved to paths.txt in current folder\n Units are in Bohr. The first line corresponds to the number of paths\n";
    } else if (a == "--load-paths") out += t.load_paths_txt(read_text(next()));
    else if (a == "--retain") {
      const Fragment f1 = fragment_arg(next());
      const Fragment f2 = fragment_arg(next());
      out += t.retain_paths(f1, f2, next() == "y");
    } else if (a == "--bpcp") {
      std::string ft;
      out += t.bpcp_txt(&ft);
      write_file("bpcp.txt", ft);
    } else if (a == "--surfaces") out += t.surfaces(std::stoi(next()));
    else if (a == "--surpath") {
      std::string ft;
      out += t.surpath_txt(std::stoi(next()), &ft);
      if (!ft.empty()) write_file("surpath.txt", ft);
    } else if (a == "--shannon") out += t.shannon_aromaticity(fragment_arg(next()));
    else if (a == "--curvature") {  // (N | x,y,z[,A]) (dir:x,y,z | plane:LIST)
      const std::string at = next(), d = next();
      int icp = 0;
      Vec3 pt{0, 0, 0};
      if (at.find(',') == std::string::npos) icp = std::stoi(at);
      else pt = point_arg(at);
      if (d.rfind("plane:", 0) == 0) out += t.curvature(icp, pt, {0, 0, 0}, fragment_arg(d.substr(6)));
      else if (d.rfind("dir:", 0) == 0) { const auto x = parse_list(d.substr(4)); out += t.curvature(icp, pt, {x.at(0), x.at(1), x.at(2)}); }
      else throw std::invalid_argument("--curvature direction must be dir:x,y,z or plane:LIST");
    } else if (a == "--measure") out += t.measure(next());
    else throw std::invalid_argument("unknown option " + a);
  }
  g_out.print(out);
  {
    static const char* kType[] = {"?", "(3,-3)", "(3,-1)", "(3,+1)", "(3,+3)"};
    std::string c = "[";
    for (size_t k = 0; k < t.cps().size(); ++k) {
      const auto& cp = t.cps()[k];
      c += std::string(k ? "," : "") + "{\"index\":" + std::to_string(k + 1) + ",\"type\":" +
           json_str(cp.type >= 1 && cp.type <= 4 ? kType[cp.type] : kType[0]) + ",\"xyz_bohr\":" + json_vec3(cp.r) + "}";
    }
    g_out.add("cps", c + "]");
    g_out.add("num_paths", std::to_string(t.paths().size()));
  }
  return g_out.finish();
}

// Main menu 17 (basin analysis): actions run in the given order on one Basins session; the screen text goes to stdout
// and the files the original writes (basinana.txt/.cub, LIDI.txt, BOM.txt, AOM.txt, multipole.txt, atom_moment.txt,
// attractors.*, basin*.cub, orbcomp.txt, <name>.chg) are written to the current directory.
int cmd_basin(int argc, char** argv) {
  const std::string file = argv[2];
  int nthreads = 1;
  for (int i = 3; i < argc; ++i)
    if (std::string(argv[i]) == "--nthreads" && i + 1 < argc) nthreads = resolve_nthreads(std::stoi(argv[i + 1]));
  const bool cube_input = file.size() > 4 && (file.substr(file.size() - 4) == ".cub" || file.substr(file.size() - 5) == ".cube");
  Wavefunction wfn;
  Cube cube_in;
  if (cube_input) {  // grid data as the main input: atoms only (Multiwfn readcube)
    cube_in = read_cube(file);
    wfn.atoms = cube_in.atoms;
    for (auto& at : wfn.atoms) at.symbol = std::string(element_symbol(at.Z));
  } else {
    wfn = read_wavefunction(file);
  }
  Basins b(wfn, nthreads);
  if (cube_input) b.set_grid(cube_in);
  std::string out;
  BasinGridSetup g;
  FuncParams par;
  auto write_file = [](const std::string& path, const std::string& text) { g_out.file(path, text); };
  auto read_text = [](const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  };
  auto vec3 = [](const std::string& v) {
    const auto x = parse_list(v);
    if (x.size() != 3) throw std::invalid_argument("need x,y,z");
    return Vec3{x[0], x[1], x[2]};
  };
  std::string stem = file;  // path2filename: name without folder and extension
  if (const size_t sl = stem.find_last_of("/\\"); sl != std::string::npos) stem = stem.substr(sl + 1);
  if (const size_t dot = stem.find('.'); dot != std::string::npos) stem = stem.substr(0, dot);
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--nthreads") next();
    else if (a == "--method") b.method = std::stoi(next());
    else if (a == "--minima") b.locate_minima = !b.locate_minima;
    else if (a == "--clus-value") b.valcritclus = std::stod(next()) / 100.0;
    else if (a == "--clus-dist") b.mergeattdist = std::stoi(next());
    else if (a == "--lowval") b.low_value_action = std::stoi(next());
    else if (a == "--orbital") par.orbital = std::stoi(next()) - 1;
    else if (a == "--grid-mode") g.mode = std::stoi(next());
    else if (a == "--grid-ext") {
      const std::string v = next();
      g.extension = std::stoi(v.substr(0, 1));
      const std::string x = v.size() > 2 ? v.substr(2) : "";
      if (g.extension == 1) g.ext_distance = std::stod(x);
      else if (g.extension == 2) g.ext_scale = std::stod(x);
      else if (!x.empty()) {
        static const double iso[10] = {1e-4, 1e-5, 5e-6, 3e-6, 1e-6, 5e-7, 1e-7, 5e-8, 1e-8, 0};
        const int k = std::stoi(x);  // menu choice 1-9
        g.rho_iso = (k >= 1 && k <= 9) ? iso[k - 1] : std::stod(x);
      }
    } else if (a == "--spacing") g.spacing = std::stod(next());
    else if (a == "--counts") {
      const auto x = parse_list(next());
      g.n = {static_cast<int>(x.at(0)), static_cast<int>(x.at(1)), static_cast<int>(x.at(2))};
    } else if (a == "--origin") g.origin = vec3(next());
    else if (a == "--step") g.step = vec3(next());
    else if (a == "--lengths") g.lengths = vec3(next());
    else if (a == "--center") {  // x,y,z in Angstrom, or aI, or aI,aJ (midpoint)
      const std::string v = next();
      if (v[0] == 'a') {
        const size_t c = v.find(',');
        const Vec3 p = wfn.atoms.at(static_cast<size_t>(std::stoi(v.substr(1, c == std::string::npos ? std::string::npos : c - 1)) - 1)).xyz_bohr;
        if (c == std::string::npos) g.center = p;
        else {
          const Vec3 q = wfn.atoms.at(static_cast<size_t>(std::stoi(v.substr(c + 2)) - 1)).xyz_bohr;
          g.center = {(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0, (p[2] + q[2]) / 2.0};
        }
      } else {
        const Vec3 p = vec3(v);
        g.center = {p[0] / 0.529177210903, p[1] / 0.529177210903, p[2] / 0.529177210903};
      }
    } else if (a == "--gen") out += b.generate(std::stoi(next()), g, par);
    else if (a == "--regen") out += b.regenerate();
    else if (a == "--load") out += b.load_basinana(read_text("basinana.txt"), read_cube("basinana.cub"));
    else if (a == "--cluster") out += b.cluster(fragment_arg(next()));
    else if (a == "--info") out += b.attractor_info(true);
    else if (a == "--info-nosort") out += b.attractor_info(false);
    else if (a == "--measure") out += b.measure(next());
    else if (a == "--attfile") {
      const int k = std::stoi(next());
      static const char* names[5] = {"", "attractors.pdb", "attractors.pqr", "attractors.txt", "attractors.gjf"};
      write_file(names[k], b.attractors_file(k));
    } else if (a == "--cubes") {
      const std::string v = next();
      std::vector<std::pair<std::string, std::string>> files;
      if (v == "a") out += b.basin_cubes("a", files);
      else if (v.rfind("b:", 0) == 0) {
        const size_t c2 = v.find(':', 2);
        out += b.basin_cubes("b:" + v.substr(2, c2 - 2), files, 1, fragment_arg(v.substr(c2 + 1)));
      } else if (v.rfind("c:", 0) == 0) {
        const size_t c2 = v.find(':', 2);
        out += b.basin_cubes("c", files, 1, fragment_arg(v.substr(2, c2 - 2)), std::stod(v.substr(c2 + 1)));
      } else {
        const size_t c = v.find(':');
        out += b.basin_cubes(v.substr(0, c), files, c == std::string::npos ? 1 : std::stoi(v.substr(c + 1)));
      }
      for (const auto& [n, t] : files) write_file(n, t);
    } else if (a == "--export") {
      std::string txt, cub;
      out += b.export_basinana(&txt, &cub);
      write_file("basinana.cub", cub);
      write_file("basinana.txt", txt);
    } else if (a == "--integrate") {
      const std::string v = next();
      if (v.rfind("-1:", 0) == 0) {
        const Cube c = read_cube(v.substr(3));
        out += b.integrate(-1, par, &c.values);
      } else {
        out += b.integrate(std::stoi(v), par);
      }
    } else if (a == "--multipoles") {  // one menu entry: N[,N...] (-1 all on screen, -2 all into multipole.txt)
      bool first = true;
      for (double kd : parse_list(next())) {
        const int k = static_cast<int>(kd);
        std::string f;
        out += b.multipoles(k, &f, first);
        first = false;
        if (k == -2) write_file("multipole.txt", f);
      }
    } else if (a == "--lidi") {
      const std::string v = next();
      std::string f;
      const bool y = v.find(":y") != std::string::npos;
      out += b.lidi(std::stoi(v.substr(0, 1)), y ? &f : nullptr);
      if (y) write_file("LIDI.txt", f);
    } else if (a == "--bom" || a == "--aom") {
      std::string f;
      out += a == "--bom" ? b.bom_txt(std::stoi(next()), &f) : b.aom_txt(std::stoi(next()), &f);
      write_file(a == "--bom" ? "BOM.txt" : "AOM.txt", f);
    } else if (a == "--mixed") {
      const std::string v = next();
      const size_t c = v.find(':');
      out += b.integrate_mixed(std::stoi(v.substr(0, c)), std::stoi(v.substr(c + 1)), par);
    } else if (a == "--mixed-multipoles") {
      const bool y = i + 1 < argc && std::string(argv[i + 1]) == "y";
      if (y) ++i;
      std::string m, am;
      out += b.multipoles_mixed(y ? &m : nullptr, y ? &am : nullptr);
      if (y) {
        write_file("multipole.txt", m);
        write_file("atom_moment.txt", am);
      }
    } else if (a == "--extbasin") {
      std::vector<std::pair<int, int>> q;
      const std::string v = next();
      std::stringstream ss(v == "none" ? "" : v);
      std::string t;
      while (std::getline(ss, t, ',')) {
        const size_t c = t.find(':');
        q.emplace_back(std::stoi(t.substr(0, c)), std::stoi(t.substr(c + 1)));
      }
      out += b.external_basin(read_cube("basin.cub"), q);
    } else if (a == "--help-helv") {
      const std::string v = next();
      const size_t c1 = v.find(':');
      double elf = 0.5, rho = 0.001;
      if (c1 != std::string::npos) {
        const size_t c2 = v.find(':', c1 + 1);
        elf = std::stod(v.substr(c1 + 1, c2 - c1 - 1));
        rho = std::stod(v.substr(c2 + 1));
      }
      out += b.help_helv(fragment_arg(v.substr(0, c1)), elf, rho);
    } else if (a == "--orbcomp") {
      std::vector<std::string> q;
      std::stringstream ss(next());
      std::string t;
      while (std::getline(ss, t, ';')) q.push_back(t);
      std::string f;
      out += b.orbital_composition(q, &f);
      if (!f.empty()) write_file("orbcomp.txt", f);
    } else if (a == "--elf-labels") out += b.elf_labels();
    else if (a == "--centers-from") b.set_multipole_centers_from(read_text(next()));  // option 3 centers of another session
    else if (a == "--aim-charges") {
      std::string chg;
      out += aim_charges(wfn, std::stoi(next()), nullptr, &chg, nthreads);
      if (i + 1 < argc && std::string(argv[i + 1]) == "--chg") {
        ++i;
        write_file(stem + ".chg", chg);
        out += " Result have been saved to " + stem + ".chg in current folder\n"
               " Columns 1 to 5 are name,X,Y,Z,charge respectively, coordinates are in Angstrom\n";
      }
    } else if (a == "--aim-di") out += aim_di(wfn, std::stoi(next()), 0.05, nullptr, nthreads);
    else throw std::invalid_argument("unknown option " + a);
  }
  g_out.print(out);
  {
    std::string at = "[";
    for (int k = 0; k < b.num_attractors(); ++k)
      at += std::string(k ? "," : "") + "{\"index\":" + std::to_string(k + 1) + ",\"xyz_bohr\":" +
            json_vec3(b.attractor_positions()[static_cast<size_t>(k)]) + ",\"value\":" +
            json_num(b.attractor_values()[static_cast<size_t>(k)]) + "}";
    g_out.add("function", std::to_string(b.function()));
    g_out.add("attractors", at + "]");
    const auto& v = b.grid_vectors();
    const auto& n = b.grid_size();
    g_out.add("grid", "{\"origin_bohr\":" + json_vec3(b.grid_origin()) + ",\"axes_bohr\":[" + json_vec3(v[0]) + "," +
                          json_vec3(v[1]) + "," + json_vec3(v[2]) + "],\"n\":[" + std::to_string(n[0]) + "," +
                          std::to_string(n[1]) + "," + std::to_string(n[2]) + "]}");
  }
  return g_out.finish();
}

std::string trim_copy(const std::string& s) {
  const size_t a = s.find_first_not_of(" \t");
  if (a == std::string::npos) return "";
  return s.substr(a, s.find_last_not_of(" \t") - a + 1);
}

// Main menu 12 (quantitative molecular surface analysis): actions run in the given order on one Surface session.
int cmd_surface(int argc, char** argv) {
  const std::string file = argv[2];
  int nthreads = 1;
  for (int i = 3; i < argc; ++i)
    if (std::string(argv[i]) == "--nthreads" && i + 1 < argc) nthreads = resolve_nthreads(std::stoi(argv[i + 1]));
  const Wavefunction wfn = read_wavefunction(file);
  Surface sf(wfn, nthreads);
  std::string out;
  FuncParams par;
  auto write_file = [](const std::string& path, const std::string& text) { g_out.file(path, text); };
  auto split = [](const std::string& v, char c) {
    std::vector<std::string> r;
    std::string t;
    std::stringstream ss(v);
    while (std::getline(ss, t, c)) r.push_back(t);
    if (!v.empty() && v.back() == c) r.push_back("");
    return r;
  };
  auto opt_value = [&](int& i) -> std::string {  // optional value that does not start with "--"
    if (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) return argv[++i];
    return "";
  };
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    std::string f;
    if (a == "--nthreads") next();
    else if (a == "--orbital") par.orbital = std::stoi(next()) - 1;
    else if (a == "--surface") {
      const auto t = split(next(), ':');
      const int type = std::stoi(t.at(0));
      if (type == 1) out += sf.set_surface(1, std::stod(t.at(1)));
      else if (type == 2) out += sf.set_surface(2, std::stod(t.at(2)), std::stoi(t.at(1)), par);
      else if (type == 5 || type == 6) out += sf.set_surface(type, 0.5, 1, {}, fragment_arg(t.at(1)));
      else if (type == 10) {
        const Cube c = read_cube(t.at(1));
        out += sf.set_surface(10, std::stod(t.at(2)), 1, {}, {}, &c);
      } else throw std::invalid_argument("--surface type must be 1, 2, 5, 6 or 10");
    } else if (a == "--mapped") {
      const std::string v = next();
      const size_t c = v.find(':');
      const int m = std::stoi(v.substr(0, c));
      const std::string arg = c == std::string::npos ? "" : v.substr(c + 1);
      if (m == 3) {
        std::vector<std::pair<std::string, double>> q;
        std::ifstream in(arg);
        if (!in) throw std::runtime_error("cannot read " + arg);
        std::string line;
        while (static_cast<int>(q.size()) < wfn.natoms() && std::getline(in, line)) {
          std::istringstream ls(line);
          std::string nm;
          double x, y, z, ch;
          if (ls >> nm >> x >> y >> z >> ch) q.emplace_back(nm, ch);
        }
        out += sf.set_mapped(3, q);
      } else if (m == 5) out += sf.set_mapped(5, {}, std::stod(arg));
      else if (m == 6) {
        const auto x = parse_list(arg);
        if (x.size() == 3) out += sf.set_mapped(6, {}, 0.85, static_cast<int>(x[0]), x[1], x[2]);
        else out += sf.set_mapped(6);
      } else out += sf.set_mapped(m);
    } else if (a == "--spacing") sf.set_spacing(std::stod(next()));
    else if (a == "--vdw-scale") sf.set_vdw_scale(std::stod(next()));
    else if (a == "--toggle-elim") {
      const std::string v = opt_value(i);
      sf.toggle_elimination(v.empty() ? 0 : std::stod(v));
    } else if (a == "--nbisec") sf.set_bisections(std::stoi(next()));
    else if (a == "--analyze") out += sf.analyze(true);
    else if (a == "--analyze-nomap") out += sf.analyze(false);
    else if (a == "--surf-cube") { out += sf.surf_cube(&f); write_file("surf.cub", f); }
    else if (a == "--extrema-txt") { out += sf.extrema_txt(&f); write_file("surfanalysis.txt", f); }
    else if (a == "--extrema-pdb") { out += sf.extrema_pdb(&f); write_file("surfanalysis.pdb", f); }
    else if (a == "--discard-min") out += sf.discard_minima(next());
    else if (a == "--discard-max") out += sf.discard_maxima(next());
    else if (a == "--vtx-pdb" || a == "--vtx-pdb-conect") {
      const std::string v = opt_value(i);
      out += sf.vtx_pdb(a == "--vtx-pdb-conect", v.empty() ? 1.0 : std::stod(v), &f);
      write_file("vtx.pdb", f);
    } else if (a == "--vtx-txt") { out += sf.vtx_txt(&f); write_file("vtx.txt", f); }
    else if (a == "--vtx-pqr") {
      std::string e;
      out += sf.vtx_pqr(&f, &e);
      write_file("extrema.pqr", e);
      write_file("vtx.pqr", f);
    } else if (a == "--area-range") {  // FRAG;lo,hi;n[;unit]  (FRAG empty or "all" = whole surface)
      const auto t = split(next(), ';');
      const std::string fr = trim_copy(t.at(0));
      const auto r = parse_list(t.at(1));
      out += sf.area_in_range(fr.empty() || fr == "all" ? std::vector<int>{} : fragment_arg(fr), r.at(0), r.at(1), std::stoi(t.at(2)),
                              t.size() > 3 ? std::stoi(t[3]) : 1);
    } else if (a == "--dist") out += sf.distances(next());
    else if (a == "--atom-props") {
      const bool y = opt_value(i) == "y";
      out += sf.local_properties({}, true, y ? &f : nullptr);
      if (y) write_file("locsurf.pqr", f);
    } else if (a == "--frag-props") {
      const std::string v = next();
      const size_t c = v.find(":y");
      out += sf.local_properties(fragment_arg(v.substr(0, c)), false, c != std::string::npos ? &f : nullptr);
      if (c != std::string::npos) write_file("locsurf.pqr", f);
    } else if (a == "--mapfunc-cube") { out += sf.mapfunc_cube(&f); write_file("mapfunc.cub", f); }
    else if (a == "--extreme-area") {
      const auto x = parse_list(next());
      out += sf.extreme_area(static_cast<int>(x.at(0)), static_cast<int>(x.at(1)), x.at(2), &f);
      write_file("selsurf.pqr", f);
    } else if (a == "--surf-basins") { out += sf.surface_basins(&f); write_file("surfbasin.pdb", f); }
    else if (a == "--tri-pdb") { out += sf.tri_pdb(&f); write_file("tri.pdb", f); }
    else if (a == "--discard-ext" || a == "--merge-ext") {
      const std::string v = next();
      const size_t c = v.find(':');
      const int t = std::stoi(v.substr(0, c));
      out += a == "--discard-ext" ? sf.discard_extrema(t, fragment_arg(v.substr(c + 1))) : sf.merge_extrema(t, fragment_arg(v.substr(c + 1)));
    } else if (a == "--contact-in" || a == "--contact-out") {
      const std::string v = next();
      const size_t c = v.find(':');
      const std::string l = v.substr(0, c);
      out += sf.set_contact_atoms(a == "--contact-in", l.empty() ? std::vector<int>{} : fragment_arg(l), c == std::string::npos ? "" : v.substr(c + 1));
    } else if (a == "--contacts") {
      const bool fl = opt_value(i) == "files";
      std::vector<std::pair<std::string, std::string>> files;
      out += sf.contact_analysis(fl ? &files : nullptr);
      for (const auto& [n, t] : files) write_file(n, t);
    } else if (a == "--element-contacts") out += sf.element_contacts();
    else throw std::invalid_argument("unknown option " + a);
  }
  g_out.print(out);
  {
    int ntri = 0;
    for (char e : sf.eliminated_triangles()) ntri += e ? 0 : 1;
    g_out.add("num_vertices", std::to_string(sf.num_vertices()));
    g_out.add("num_triangles", std::to_string(ntri));
    g_out.add("area_bohr2", json_num(sf.area()));
    g_out.add("volume_bohr3", json_num(sf.volume()));
  }
  return g_out.finish();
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

// Main menu 26 (geometry) on any loadable file, including structure-only files (xyz, pdb, pqr, chg, gro, gjf/com,
// mop, mol/sdf, mol2, cif, POSCAR). Actions run in the given order: --export-xyz/--export-pdb/--export-cif PATH
// (26 -> 2 -> -1/-2/-4). --json adds the atoms (Z, xyz_bohr), the cell and the electron counts.
int cmd_geom(int argc, char** argv) {
  const std::string file = argv[2];
  Wavefunction w = read_wavefunction(file);
  const Wavefunction w_org = w;
  bool wfn_transformed = false;
  auto print = [&](const std::string& t) {  // geometry operations: remember a wavefunction transformation
    if (t.find("Wavefunction has been correspondingly transformed") != std::string::npos) wfn_transformed = true;
    g_out.print(t);
  };
  for (const auto& m : w.warnings) g_out.print(" Warning: " + m + "\n");
  auto fields = [](const std::string& v) {  // ';'-separated, empty fields kept
    std::vector<std::string> r;
    size_t b = 0;
    while (true) {
      const size_t e = v.find(';', b);
      r.push_back(v.substr(b, e == std::string::npos ? std::string::npos : e - b));
      if (e == std::string::npos) break;
      b = e + 1;
    }
    return r;
  };
  auto atoms_of = [](const std::string& v) { return v.empty() ? std::vector<int>{} : std::vector<int>(fragment_arg(v)); };
  auto vec3_of = [](const std::string& v) {
    const auto x = parse_list(v);
    if (x.size() != 3) throw std::invalid_argument("expected x,y,z: " + v);
    return Vec3{x[0], x[1], x[2]};
  };
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--nthreads") next();
    else if (a == "--export-xyz") g_out.file(next(), xyz_text(w));
    else if (a == "--export-pdb") g_out.file(next(), pdb_text(w));
    else if (a == "--export-cif") g_out.file(next(), cif_text(w));
    else if (a == "--mpp") {  // 26 -> 3: LIST | a | h [:pqr PATH]
      std::string v = next(), path;
      if (const size_t c = v.find(":pqr "); c != std::string::npos) {
        path = v.substr(c + 5);
        v = v.substr(0, c);
      }
      std::string f;
      const bool all = v.find('a') != std::string::npos, heavy = !all && v.find('h') != std::string::npos;
      g_out.print(planarity(w, all || heavy ? std::vector<int>{} : fragment_arg(v), heavy, path.empty() ? nullptr : &f));
      if (!path.empty()) g_out.file(path, f);
    } else if (a == "--size") {  // 26 -> 8 [new.pdb with --size-pdb]
      g_out.print(molecular_size(w));
    } else if (a == "--size-pdb") {
      std::string f;
      molecular_size(w, &f);
      g_out.file("new.pdb", f);
    } else if (a == "--ring") g_out.print(ring_size(w, fragment_arg(next())));  // 26 -> 16, atoms in order
    else if (a == "--fragdist") {  // 26 -> 17: "LIST1;LIST2"
      const std::string v = next();
      const size_t c = v.find(';');
      if (c == std::string::npos) throw std::invalid_argument("--fragdist needs LIST1;LIST2");
      g_out.print(fragment_distance(w, fragment_arg(v.substr(0, c)), fragment_arg(v.substr(c + 1))));
    }
    // ---- 26 -> 2 geometry operations, applied in order to the system in memory
    else if (a == "--restore") {  // -9 (disabled once the wavefunction has been transformed)
      if (wfn_transformed) g_out.print(" Error: Restoring the original geometry is disabled because the wavefunction has already been transformed!\n");
      else { w = w_org; g_out.print(" Current geometry has been restored to the original one\n"); }
    } else if (a == "--point-report") {  // main menu 1 at x,y,z (Bohr) on the current system
      g_out.print(format_point_report(point_report(w, vec3_of(next()))));
    }
    else if (a == "--displace") {  // 18: "LIST;TYPE;SIGMA(A, empty 0.03);N(empty 1)[;SEED]" -> new.xyz
      const auto f = fields(next());
      std::string x;
      const double sg = f.size() > 2 && !f[2].empty() ? std::stod(f[2]) : 0.03;
      const int n = f.size() > 3 && !f[3].empty() ? std::stoi(f[3]) : 1;
      const unsigned long long seed = f.size() > 4 && !f[4].empty() ? std::stoull(f[4]) : 1ULL;
      print(geom_random_displace(w, atoms_of(f.at(0)), std::stoi(f.at(1)), sg, n, seed, &x));
      g_out.file("new.xyz", x);
    }
    else if (a == "--translate") {  // 1: "LIST;x,y,z" (Angstrom)
      const auto f = fields(next());
      print(geom_translate(w, atoms_of(f.at(0)), vec3_of(f.at(1))));
    } else if (a == "--center") {  // 2: "TYPE;LIST"
      const auto f = fields(next());
      print(geom_center_at_origin(w, std::stoi(f.at(0)), atoms_of(f.size() > 1 ? f[1] : "")));
    } else if (a == "--rotate") {  // 3: "LIST;HOW;DEG[;i,j | ;x,y,z]"
      const auto f = fields(next());
      const int how = std::stoi(f.at(1));
      std::array<int, 2> bond{0, 0};
      Vec3 ax{0, 0, 0};
      if (how == 4) {
        const auto x = parse_list(f.at(3));
        bond = {static_cast<int>(x.at(0)), static_cast<int>(x.at(1))};
      } else if (how == 5) ax = vec3_of(f.at(3));
      print(geom_rotate(w, atoms_of(f.at(0)), how, std::stod(f.at(2)), bond, ax));
    } else if (a == "--apply-matrix") {  // 4: "LIST;m11,...,m33;APPLY"
      const auto f = fields(next());
      const auto x = parse_list(f.at(1));
      if (x.size() != 9) throw std::invalid_argument("--apply-matrix needs 9 matrix elements");
      Mat33 m{};
      for (int k = 0; k < 9; ++k) m[static_cast<size_t>(k / 3)][static_cast<size_t>(k % 3)] = x[static_cast<size_t>(k)];
      print(geom_apply_matrix(w, atoms_of(f.at(0)), m, std::stoi(f.at(2))));
    } else if (a == "--align") {  // 5/6/8: "WHAT;ARG;AXIS[;x,y,z]" (ARG: 5 "i,j", 6 "x,y,z", 8 LIST)
      const auto f = fields(next());
      const int what = std::stoi(f.at(0));
      std::vector<int> at;
      Vec3 v{0, 0, 0};
      if (what == 5 || what == 8) at = atoms_of(f.at(1));
      else if (what == 6) v = vec3_of(f.at(1));
      const int axis = std::stoi(f.at(2));
      print(geom_align(w, what, at, v, axis, axis == 4 ? vec3_of(f.at(3)) : Vec3{0, 0, 0}));
    } else if (a == "--mirror") {  // 9: "LIST;PLANE"
      const auto f = fields(next());
      print(geom_mirror(w, atoms_of(f.at(0)), std::stoi(f.at(1))));
    } else if (a == "--invert") print(geom_invert(w, atoms_of(next())));  // 10: LIST ("" = all)
    else if (a == "--plane") {  // 11: "LIST;PLANE"
      const auto f = fields(next());
      print(geom_plane_parallel(w, atoms_of(f.at(0)), std::stoi(f.at(1))));
    } else if (a == "--scale") {  // 12: "LIST;COORD;FACTOR[;cell]"
      const auto f = fields(next());
      print(geom_scale(w, atoms_of(f.at(0)), std::stoi(f.at(1)), std::stod(f.at(2)), f.size() > 3 && f[3] == "cell"));
    } else if (a == "--reorder") {  // 13: "MODE[;LIST | ;i-j,k-l for mode 7]"
      const auto f = fields(next());
      const int mode = std::stoi(f.at(0));
      std::vector<std::array<int, 2>> pairs;
      std::vector<int> list;
      if (mode == 7) {
        std::stringstream ss(f.at(1));
        std::string t;
        while (std::getline(ss, t, ',')) {
          const size_t d = t.find('-');
          pairs.push_back({std::stoi(t.substr(0, d)), std::stoi(t.substr(d + 1))});
        }
      } else if (f.size() > 1) list = atoms_of(f[1]);
      print(geom_reorder(w, mode, list, pairs));
    } else if (a == "--add-atom") {  // 15: "El;x,y,z" (Angstrom)
      const auto f = fields(next());
      print(geom_add_atom(w, f.at(0), vec3_of(f.at(1))));
    } else if (a == "--supercell") {  // 19: "n1,n2,n3"
      const auto x = parse_list(next());
      print(geom_supercell(w, static_cast<int>(x.at(0)), x.size() > 1 ? static_cast<int>(x[1]) : 1, x.size() > 2 ? static_cast<int>(x[2]) : 1));
    } else if (a == "--whole") print(geom_make_molecules_whole(w));  // 20
    else if (a == "--scale-cell") {  // 21: "WHICH;FACTOR"
      const auto f = fields(next());
      print(geom_scale_cell(w, std::stoi(f.at(0)), std::stod(f.at(1))));
    } else if (a == "--wrap") print(geom_wrap(w));  // 22
    else if (a == "--translate-axes") {  // 23: "d1[,d2[,d3]]" (Angstrom)
      const auto x = parse_list(next());
      print(geom_translate_cell_axes(w, x.at(0), x.size() > 1 ? x[1] : 0, x.size() > 2 ? x[2] : 0));
    } else if (a == "--center-cell") print(geom_center_in_cell(w, atoms_of(next())));  // 24: LIST ("" = all)
    else if (a == "--extract") {  // 25: "ATOM[;CRIT]"
      const auto f = fields(next());
      print(geom_extract_cluster(w, std::stoi(f.at(0)), f.size() > 1 && !f[1].empty() ? std::stod(f[1]) : 1.2));
    } else if (a == "--set-cell") {  // 26: "OPT[;v1,v2,v3]"
      const auto f = fields(next());
      print(geom_set_cell(w, std::stoi(f.at(0)), f.size() > 1 ? parse_list(f[1]) : std::vector<double>{}, &w_org.cell));
    } else if (a == "--orthocell") {  // 29: "[N1,N2,...][;select=K][;force]" (N: max multiplier of each search round)
      std::vector<int> rounds;
      int sel = 0;
      bool force = false;
      for (const auto& fld : fields(next())) {
        if (fld.empty()) continue;
        if (fld == "force") force = true;
        else if (fld.rfind("select=", 0) == 0) sel = std::stoi(fld.substr(7));
        else
          for (double x : parse_list(fld)) rounds.push_back(static_cast<int>(x));
      }
      print(geom_orthogonal_cell(w, rounds.empty() ? std::vector<int>{24} : rounds, sel, force));
    } else if (a == "--slab") {  // 32: "H,K,L[;rep=N|sub=N|thick=X][;vac=X][;cut=K|shift=W][;size=NA[,NB]|len=LA[,LB]][;zbot=Z][;noprim][;ortho][;tol=X]"
      SlabOptions so;
      const auto f = fields(next());
      for (double x : parse_list(f.at(0))) {
        if (x != std::floor(x)) throw std::invalid_argument("--slab: Miller indices must be integers");
        so.miller.push_back(static_cast<int>(x));
      }
      for (size_t j = 1; j < f.size(); ++j) {
        const std::string& fld = f[j];
        const auto eq = fld.find('=');
        const std::string key = fld.substr(0, eq), val = eq == std::string::npos ? "" : fld.substr(eq + 1);
        if (key.empty()) continue;
        auto two = [&](double& x1, double& x2) {
          const auto v = parse_list(val);
          if (v.empty() || v.size() > 2) throw std::invalid_argument("--slab: " + key + " takes 1 or 2 values");
          x1 = v[0];
          x2 = v.size() > 1 ? v[1] : v[0];
        };
        if (key == "rep") { so.thickness_mode = 1; so.thickness_count = std::stoi(val); }
        else if (key == "sub") { so.thickness_mode = 2; so.thickness_count = std::stoi(val); }
        else if (key == "thick") { so.thickness_mode = 3; so.min_thickness = std::stod(val); }
        else if (key == "vac") so.vacuum = std::stod(val);
        else if (key == "cut") so.cut = std::stoi(val);
        else if (key == "shift") { so.cut = -1; so.shift = std::stod(val); }
        else if (key == "size") {
          double x1, x2;
          two(x1, x2);
          if (x1 < 0.5 || x2 < 0.5 || std::abs(x1 - std::round(x1)) >= 1e-6 || std::abs(x2 - std::round(x2)) >= 1e-6)
            throw std::invalid_argument("Please input 1 or 2 positive integers!");
          so.size_na = static_cast<int>(std::lround(x1));
          so.size_nb = static_cast<int>(std::lround(x2));
          so.target_a = so.target_b = 0;
        } else if (key == "len") {
          two(so.target_a, so.target_b);
          if (!(so.target_a > 0 && so.target_b > 0)) throw std::invalid_argument("Please input 1 or 2 positive real numbers!");
        } else if (key == "zbot") so.bottom_z = std::stod(val);
        else if (key == "noprim") so.use_primitive = false;
        else if (key == "ortho") so.orthogonal = true;
        else if (key == "tol") so.layer_tolerance = std::stod(val);
        else throw std::invalid_argument("--slab: unknown field '" + fld + "'");
      }
      print(geom_cleave_slab(w, so));
    } else if (a == "--hetero") {  // 33: "FILE_B[;strain=P][;maxatoms=N][;mode=1|2|3][;gamma=90|hex|LO,HI][;twist=T,TOL]
                                   //  [;inter=D][;vac=V][;frac=DU,DV|cart=DX,DY][;flip][;rot180][;swap][;axes=A,B][;zbot=Z]
                                   //  [;maxarea=X][;sort=K][;all][;inspect=K][;select=K]"
      const auto f = fields(next());
      const Wavefunction wb = read_wavefunction(f.at(0));
      HeteroOptions ho;
      for (size_t j = 1; j < f.size(); ++j) {
        const std::string& fld = f[j];
        const auto eq = fld.find('=');
        const std::string key = fld.substr(0, eq), val = eq == std::string::npos ? "" : fld.substr(eq + 1);
        auto two = [&](double& x1, double& x2) {
          const auto v = parse_list(val);
          if (v.size() != 2) throw std::invalid_argument("--hetero: " + key + " takes 2 values");
          x1 = v[0];
          x2 = v[1];
        };
        if (key.empty()) continue;
        if (key == "strain") ho.max_strain_pct = std::stod(val);
        else if (key == "maxatoms") ho.max_atoms = std::stoi(val);
        else if (key == "mode") ho.strain_mode = std::stoi(val);
        else if (key == "gamma") {
          if (val == "90") ho.gamma_mode = 2;
          else if (val == "hex") ho.gamma_mode = 3;
          else { ho.gamma_mode = 4; two(ho.gamma_min, ho.gamma_max); }
        } else if (key == "twist") { ho.twist = true; two(ho.twist_target, ho.twist_tolerance); }
        else if (key == "inter") ho.interlayer = std::stod(val);
        else if (key == "vac") ho.vacuum = std::stod(val);
        else if (key == "frac") { ho.shift_mode = 1; two(ho.shift1, ho.shift2); }
        else if (key == "cart") { ho.shift_mode = 2; two(ho.shift1, ho.shift2); }
        else if (key == "flip") ho.flip_b = true;
        else if (key == "rot180") ho.rot180_b = true;
        else if (key == "swap") ho.swap = true;
        else if (key == "axes") {
          double x1, x2;
          two(x1, x2);
          ho.axis_a = static_cast<int>(x1);
          ho.axis_b = static_cast<int>(x2);
        } else if (key == "zbot") ho.bottom_z = std::stod(val);
        else if (key == "maxarea") ho.max_area = std::stod(val);
        else if (key == "sort") ho.sort_mode = std::stoi(val);
        else if (key == "all") ho.show_all = true;
        else if (key == "inspect") ho.inspect = std::stoi(val);
        else if (key == "select") ho.select = std::stoi(val);
        else throw std::invalid_argument("--hetero: unknown field '" + fld + "'");
      }
      print(geom_build_heterostructure(w, wb, ho));
    } else if (a == "--distmap") {  // 26 -> 10: "[surf=1|2|3][;iso=X][;scale=S][;x=LO,HI][;y=LO,HI][;nx=N][;ny=N][;zstep=S]
                                    //  [;zstart=Z|aN][;zend=Z][;out=PATH]" (Angstrom; PATH default distmap.txt)
      DistMapOptions dm;
      std::string outp = "distmap.txt";
      for (const auto& fld : fields(next())) {
        if (fld.empty()) continue;
        const auto eq = fld.find('=');
        const std::string key = fld.substr(0, eq), val = eq == std::string::npos ? "" : fld.substr(eq + 1);
        auto two = [&]() {
          const auto v = parse_list(val);
          if (v.size() != 2) throw std::invalid_argument("--distmap: " + key + " takes 2 values");
          return std::array<double, 2>{v[0], v[1]};
        };
        if (key == "surf") dm.surface = std::stoi(val);
        else if (key == "iso") dm.isovalue = std::stod(val);
        else if (key == "scale") dm.vdw_scale = std::stod(val);
        else if (key == "x") dm.x_range = two();
        else if (key == "y") dm.y_range = two();
        else if (key == "nx") dm.nx = std::stoi(val);
        else if (key == "ny") dm.ny = std::stoi(val);
        else if (key == "zstep") dm.zstep = std::stod(val);
        else if (key == "zstart") {
          if (!val.empty() && (val[0] == 'a' || val[0] == 'A')) dm.zstart_atom = std::stoi(val.substr(1));
          else dm.zstart = std::stod(val);
        } else if (key == "zend") dm.zend = std::stod(val);
        else if (key == "out") outp = val;
        else throw std::invalid_argument("--distmap: unknown field '" + fld + "'");
      }
      std::string txt;
      print(surface_distance_map(w, dm, &txt));
      g_out.file(outp, txt);
    } else if (a == "--free-region") {  // 26 -> 11 / 300 -> 1: "[pbc=0|1][;smooth=0|1][;method=1|2|3][;fwhm=X][;becke=N]
                                        //  [;erf=X][;close=0|1][;scale=X][;org=x,y,z][;len=a,b,c][;spc=X]" (Angstrom)
      FreeRegionOptions fo;
      for (const auto& fld : fields(next())) {
        if (fld.empty()) continue;
        const auto eq = fld.find('=');
        const std::string key = fld.substr(0, eq), val = eq == std::string::npos ? "" : fld.substr(eq + 1);
        auto three = [&]() {
          const auto v = parse_list(val);
          if (v.size() != 3) throw std::invalid_argument("--free-region: " + key + " takes 3 values");
          return Vec3{v[0], v[1], v[2]};
        };
        if (key == "pbc") fo.pbc = std::stoi(val) != 0;
        else if (key == "smooth") fo.smooth = std::stoi(val) != 0;
        else if (key == "method") fo.smooth_method = std::stoi(val);
        else if (key == "fwhm") fo.fwhm = std::stod(val);
        else if (key == "becke") fo.becke_iter = std::stoi(val);
        else if (key == "erf") fo.erf_scale = std::stod(val);
        else if (key == "close") fo.close_boundary = std::stoi(val) != 0;
        else if (key == "scale") fo.scale = std::stod(val);
        else if (key == "org") fo.origin = three();
        else if (key == "len") fo.lengths = three();
        else if (key == "spc") fo.spacing = std::stod(val);
        else throw std::invalid_argument("--free-region: unknown field '" + fld + "'");
      }
      std::map<std::string, std::string> files;
      print(free_region(w, fo, &files));
      for (const auto& [fn, t] : files) g_out.file(fn, t);
    } else if (a == "--cavity") {  // 26 -> 15 / cav: "[atoms=LIST][;cen=1|2|3|4][;pt=x,y,z][;adjust=0-7]" (pt: Angstrom or fractional)
      std::vector<int> atoms;
      int cen = 1, adj = 1;
      Vec3 pt{0, 0, 0};
      for (const auto& fld : fields(next())) {
        if (fld.empty()) continue;
        const auto eq = fld.find('=');
        const std::string key = fld.substr(0, eq), val = eq == std::string::npos ? "" : fld.substr(eq + 1);
        if (key == "atoms") {
          for (int x : fragment_arg(val)) atoms.push_back(x);
        }
        else if (key == "cen") cen = std::stoi(val);
        else if (key == "adjust") adj = std::stoi(val);
        else if (key == "pt") {
          const auto v = parse_list(val);
          if (v.size() != 3) throw std::invalid_argument("--cavity: pt takes 3 values");
          pt = {v[0], v[1], v[2]};
        } else throw std::invalid_argument("--cavity: unknown field '" + fld + "'");
      }
      print(cavity_diameter(w, atoms, cen, pt, adj));
    } else if (a == "--homa") {  // 25 -> 6/6a/6b: "ACTION[;ACTION...]" (see homa_bird_session)
      g_out.print(homa_bird_session(w, fields(next())));
    } else if (a == "--eda-ff") {  // 21 -> 1: "ACTION[;ACTION...]" (see eda_ff_session)
      std::map<std::string, std::string> files;
      g_out.print(eda_ff_session(w, fields(next()), &files));
      for (const auto& [fn, t] : files) g_out.file(fn, t);
    } else if (a == "--mcvol") {  // 26 -> 13: "METHOD;I[;ISO;K][;seed=N]" (method 1 vdW spheres, 2 density isosurface)
      const auto f = fields(next());
      const int meth = std::stoi(f.at(0));
      const double pe = std::stod(f.at(1));
      double iso = 0.001, k = 1.7;
      unsigned long long seed = 0;
      size_t j = 2;
      if (meth == 2 && f.size() > 3 && f[2].find('=') == std::string::npos) {
        iso = std::stod(f[2]);
        k = std::stod(f[3]);
        j = 4;
      }
      for (; j < f.size(); ++j) {
        if (f[j].rfind("seed=", 0) == 0) seed = std::stoull(f[j].substr(5));
        else if (!f[j].empty()) throw std::invalid_argument("--mcvol: unknown field '" + f[j] + "'");
      }
      print(vdw_volume_mc(w, meth, pe, iso, k, seed));
    } else if (a == "--primcell") {  // 31: [SYMPREC] (Angstrom, default 0.01)
      const std::string v = (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) ? next() : "";
      print(geom_primitive_cell(w, v.empty() ? 0.01 : std::stod(v)));
    } else if (a == "--transform-cell") {  // 30: "ROW1;ROW2[;ROW3][;noalign][;neg][;force]", rows like "1,1/2,0" (empty = unchanged)
      const auto f = fields(next());
      Mat33 M{};
      bool align = true, neg = false, force = false;
      int irow = 0;
      for (const auto& fld : f) {
        if (fld == "noalign") { align = false; continue; }
        if (fld == "neg") { neg = true; continue; }
        if (fld == "force") { force = true; continue; }
        if (irow > 2) throw std::invalid_argument("--transform-cell: too many rows");
        std::string t = fld;
        for (char& c : t)
          if (c == ',' || c == '\t') c = ' ';
        std::stringstream ss(t);
        std::string tok;
        int k = 0;
        while (ss >> tok) {
          if (k > 2) throw std::invalid_argument("--transform-cell: too many values in a row");
          const size_t sl = tok.find('/');
          M[static_cast<size_t>(irow)][static_cast<size_t>(k++)] = sl == std::string::npos ? std::stod(tok) : std::stod(tok.substr(0, sl)) / std::stod(tok.substr(sl + 1));
        }
        if (k == 0) M[static_cast<size_t>(irow)][static_cast<size_t>(irow)] = 1;  // ENTER: axis unchanged
        ++irow;
      }
      print(geom_transform_cell(w, M, align, neg, force));
    } else if (a == "--boundary") print(geom_add_boundary_atoms(w));  // 27
    else if (a == "--swap-axes") print(geom_swap_axes(w, std::stoi(next())));  // 28
    else if (a == "--remove") print(geom_remove_atoms(w, atoms_of(next())));  // 16
    else if (a == "--crop") print(geom_crop_atoms(w, atoms_of(next())));        // 17
    else if (a == "--connect") {  // 26 -> 4 [THRES] [--connmat writes connmat.txt]
      std::string v = (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) ? next() : "";
      std::string f;
      const bool file = i + 1 < argc && std::string(argv[i + 1]) == "--connmat";
      if (file) ++i;
      g_out.print(connectivity(w, v.empty() ? 0.1 : std::stod(v), file ? &f : nullptr));
      if (file) g_out.file("connmat.txt", f);
    } else if (a == "--avgbond") {  // 26 -> 5: "E1,E2,CUTOFF[,cn]" (elements may be empty for one-element systems)
      std::vector<std::string> t;
      std::stringstream ss(next());
      std::string x;
      while (std::getline(ss, x, ',')) t.push_back(x);
      if (t.size() < 3) throw std::invalid_argument("--avgbond needs E1,E2,CUTOFF[,cn]");
      g_out.print(average_bond_length(w, t[0], t[1], std::stod(t[2]), t.size() > 3 && t[3] == "cn"));
    } else if (a == "--bla") {  // 26 -> 6: "CHAIN;BEGIN,END[;angles]" (CHAIN empty = all atoms)
      const std::string v = next();
      const size_t c1 = v.find(';'), c2 = v.find(';', c1 + 1);
      if (c1 == std::string::npos) throw std::invalid_argument("--bla needs CHAIN;BEGIN,END[;angles]");
      const std::string ch = v.substr(0, c1);
      const auto be = parse_list(v.substr(c1 + 1, c2 == std::string::npos ? std::string::npos : c2 - c1 - 1));
      if (be.size() != 2) throw std::invalid_argument("--bla needs two end atoms");
      std::string f;
      g_out.print(bla_boa(w, ch.empty() ? std::vector<int>{} : fragment_arg(ch), static_cast<int>(be[0]), static_cast<int>(be[1]),
                          c2 != std::string::npos && v.substr(c2 + 1) == "angles", &f));
      g_out.file("bondalter.txt", f);
    }
    else if (a == "--props") {  // 26 -> 1: atom list ("all" or empty = whole system)
      const std::string v = next();
      g_out.print(geometry_properties(w, v == "all" ? std::vector<int>{} : fragment_arg(v)) + " \n");
    }
    else throw std::invalid_argument("unknown option " + a);
  }
  std::string at = "[";
  for (int k = 0; k < w.natoms(); ++k)
    at += std::string(k ? "," : "") + "{\"Z\":" + std::to_string(w.atoms[static_cast<size_t>(k)].Z) + ",\"charge\":" +
          json_num(w.atoms[static_cast<size_t>(k)].nuclear_charge) + ",\"xyz_bohr\":" + json_vec3(w.atoms[static_cast<size_t>(k)].xyz_bohr) + "}";
  g_out.add("format", json_str(w.format));
  g_out.add("atoms", at + "]");
  g_out.add("cell", "{\"dims\":" + std::to_string(w.cell.dims) + ",\"vectors_bohr\":[" + json_vec3(w.cell.v[0]) + "," +
                        json_vec3(w.cell.v[1]) + "," + json_vec3(w.cell.v[2]) + "]}");
  g_out.add("electrons", "[" + json_num(w.n_alpha()) + "," + json_num(w.n_beta()) + "]");
  return g_out.finish();
}

// Main menu 6 (modify wavefunction) and the wavefunction writers. Actions run in the given order:
// --write-wfn PATH (6 -> 0, outwfn with isortatmind=1), --write-fch PATH (100 -> 2 -> 7, outfch), --write-mwfn "PATH[;0|1|2]" (100 -> 2 -> 32, outmwfn).
int cmd_modwfn(int argc, char** argv) {
  Wavefunction w = read_wavefunction(argv[2]);
  const Wavefunction w0 = w;  // MOocc_org / MOene_org
  bool in6 = false;
  int nthreads = 1;
  for (const auto& m : w.warnings) g_out.print(" Warning: " + m + "\n");
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument(a + " needs a value");
      return argv[++i];
    };
    if (a == "--nthreads") {
      nthreads = resolve_nthreads(std::stoi(next()));
      continue;
    }
    static const std::vector<std::string> not6 = {"--write-fch", "--write-mwfn", "--ab-overlap", "--orb-centroid", "--fock-export", "--export-xyz", "--biortho", "--orb-energy", "--lowdin-occ", "--fch-no", "--orb-int", "--combine", "--intermol-ovlp", "--orb-corres", "--coul-exc", "--atm-bond-dip", "--multipole", "--orb-as-basis", "--frag-nucatt", "--swap-occ-ene", "--edf-info", "--sanity", "--hf-energy", "--gtf-eri", "--orb-eri", "--promol-wfn", "--orbloc", "--eda-sbl", "--fod"};
    if (!in6 && std::find(not6.begin(), not6.end(), a) == not6.end()) {  // entering menu 6 (updatenelec)
      enter_modwfn(w);
      in6 = true;
    }
    auto semis = [](const std::string& v) {  // ';'-separated fields, empty fields kept
      std::vector<std::string> f;
      size_t p = 0;
      while (true) {
        const auto q = v.find(';', p);
        f.push_back(v.substr(p, q == std::string::npos ? std::string::npos : q - p));
        if (q == std::string::npos) break;
        p = q + 1;
      }
      return f;
    };
    auto nums = [&](const std::string& v) { return parse_list(v); };
    if (a == "--keep-atoms" || a == "--drop-atoms") {  // 6 -> -3 / -4
      g_out.print(wfn_keep_gtfs_of_atoms(w, next(), a == "--drop-atoms"));
    } else if (a == "--swap-gtf") {  // 11: "I,J,WHAT"
      const auto v = nums(next());
      g_out.print(wfn_swap_gtfs(w, static_cast<int>(v.at(0)), static_cast<int>(v.at(1)), static_cast<int>(v.at(2))));
    } else if (a == "--gtf-center") {  // 21: "I,CENTER"
      const auto v = nums(next());
      g_out.print(wfn_set_gtf_center(w, static_cast<int>(v.at(0)), static_cast<int>(v.at(1))));
    } else if (a == "--gtf-type") {  // 22: "I;NAME"
      const auto f = semis(next());
      g_out.print(wfn_set_gtf_type(w, std::stoi(f.at(0)), f.at(1)));
    } else if (a == "--gtf-exp") {  // 23: "I,EXP"
      const auto v = nums(next());
      g_out.print(wfn_set_gtf_exponent(w, static_cast<int>(v.at(0)), v.at(1)));
    } else if (a == "--gtf-coef") {  // 24: "I,ORB,VALUE"
      const auto v = nums(next());
      g_out.print(wfn_set_gtf_coefficient(w, static_cast<int>(v.at(0)), static_cast<int>(v.at(1)), v.at(2)));
    } else if (a == "--set-coef") {  // 25: "MODE;INDICES;ATOMS;TYPE;ORBITALS;VALUE"
      const auto f = semis(next());
      if (f.size() != 6) throw std::invalid_argument("--set-coef needs MODE;INDICES;ATOMS;TYPE;ORBITALS;VALUE");
      g_out.print(wfn_set_coefficients(w, std::stoi(f[0]), f[1], f[2], f[3], f[4], std::stod(f[5])));
    } else if (a == "--fod") {  // main-menu "fod" (FOD_wrapper): all orbitals
      g_out.print(wfn_fod_all(w));
    } else if (a == "--occ") {  // 26: "ORBITALS;VALUE" or "noa" / "nob"
      const auto f = semis(next());
      g_out.print(wfn_set_occupations(w, f.at(0), f.size() > 1 ? f[1] : "", w0));
    } else if (a == "--orbtype") {  // 27: "ORBITALS;TYPE"
      const auto f = semis(next());
      g_out.print(wfn_set_orbital_types(w, f.at(0), std::stoi(f.at(1))));
    } else if (a == "--energy") {  // 28: "ORBITALS;OP[;VALUE]"
      const auto f = semis(next());
      g_out.print(wfn_set_energies(w, f.at(0), std::stoi(f.at(1)), f.size() > 2 ? std::stod(f[2]) : 0.0, w0));
    } else if (a == "--swap-orb") {  // 29: "I,J"
      const auto v = nums(next());
      g_out.print(wfn_swap_orbitals(w, static_cast<int>(v.at(0)), static_cast<int>(v.at(1))));
    } else if (a == "--ene-occ") {  // 30: 1 eV, 2 Hartree
      g_out.print(wfn_exchange_energies_occupations(w, std::stoi(next())));
    } else if (a == "--translate" || a == "--translate-dup") {  // 31: "X,Y,Z[;A]"; 32: "X,Y,Z;N[;A]" (A: Angstrom)
      const auto f = semis(next());
      const auto v = nums(f.at(0));
      const Vec3 t{v.at(0), v.at(1), v.at(2)};
      if (a == "--translate") g_out.print(wfn_translate(w, t, f.size() > 1 && f[1] == "A"));
      else g_out.print(wfn_translate_duplicate(w, t, f.size() > 2 && f[2] == "A", std::stoi(f.at(1))));
    } else if (a == "--rotate-xyz") {  // 33: "ORB[;coords]" (ORB 0 = all)
      const auto f = semis(next());
      g_out.print(wfn_rotate_xyz(w, std::stoi(f.at(0)), f.size() > 1 && f[1] == "coords"));
    } else if (a == "--zero-inner") {  // 34
      g_out.print(wfn_zero_inner_occupations(w));
    } else if (a == "--irrep") {  // 35: "ACTION[;ACTION...]" with ACTION 1:LIST (discard) / 2 (recover) / 3 (reverse)
      std::vector<std::string> acts;
      for (const auto& f : semis(next()))
        if (!f.empty()) acts.push_back(f);
      g_out.print(wfn_select_irreps(w, acts, w0));
    } else if (a == "--invert") {  // 36: ORBITALS
      g_out.print(wfn_invert_phases(w, next()));
    } else if (a == "--split-spin") {  // 37
      g_out.print(wfn_split_spins(w));
    } else if (a == "--aufbau") {  // 38
      g_out.print(wfn_aufbau_occupations(w));
    } else if (a == "--ab-overlap") {  // 100 -> 5: "TYPE[;PATH]" (PATH: write ovlpmat.txt, the original's "y")
      const auto f = semis(next());
      std::string m;
      g_out.print(alpha_beta_overlap(w, std::stoi(f.at(0)), f.size() > 1 ? &m : nullptr));
      if (f.size() > 1) g_out.file(f[1], m);
    } else if (a == "--orb-centroid") {  // 100 -> 11: "I,J[;dummy]"
      const auto f = semis(next());
      const auto v = nums(f.at(0));
      g_out.print(orbital_overlap_centroid(w, static_cast<int>(v.at(0)), static_cast<int>(v.at(1)), f.size() > 1 && f[1] == "dummy", nthreads));
    } else if (a == "--biortho") {  // 100 -> 12: "RANGE;ENERGIES[;FOCKFILE][;order][;load]" (writes biortho.txt, biortho.fch)
      const auto f = semis(next());
      const int range = std::stoi(f.at(0)), ene = std::stoi(f.at(1));
      std::string fock, txt, fch;
      bool order = false, load = false;
      for (size_t k = 2; k < f.size(); ++k) {
        if (f[k] == "order") order = true;
        else if (f[k] == "load") load = true;
        else if (!f[k].empty()) fock = f[k];
      }
      Wavefunction r;
      g_out.print(biorthogonalize(w, range, ene, fock, order, &txt, &fch, &r));
      if (!txt.empty()) g_out.file("biortho.txt", txt);
      if (!fch.empty()) g_out.file("biortho.fch", fch);
      if (load && !fch.empty()) w = r;
    } else if (a == "--orbloc") {  // main function 19: "isel=1|2|3[;type=T;orbs=LIST][;method=1|2|10][;maxcyc=N][;crit=X][;core=0|1]
      // [;ene=0|1|2:FOCKFILE][;comp=0|1|2|3][;crit1c=X;crit2c=X][;exp=2|4][;reload=0|1]"; writes new.fch (and reloads it)
      OrbLocOptions o;
      int isel = 1, type = 1, reload = 1, lmocen = 0;
      std::vector<int> orbs;
      for (const auto& kv : semis(next())) {
        const auto e = kv.find('=');
        const std::string k = kv.substr(0, e), v = e == std::string::npos ? "" : kv.substr(e + 1);
        if (k == "isel") isel = std::stoi(v);
        else if (k == "type") type = std::stoi(v);
        else if (k == "orbs") { const Fragment fr = fragment_arg(v); orbs.assign(fr.begin(), fr.end()); }
        else if (k == "method") o.method = std::stoi(v);
        else if (k == "maxcyc") o.maxcyc = std::stoi(v);
        else if (k == "crit") o.crit = std::stod(v);
        else if (k == "core") o.docore = v != "0";
        else if (k == "ene") { o.energies = std::stoi(v.substr(0, 1)); if (v.size() > 2) o.fock_file = v.substr(2); }
        else if (k == "comp") o.compmethod = std::stoi(v);
        else if (k == "crit1c") o.crit1c = std::stod(v);
        else if (k == "crit2c") o.crit2c = std::stod(v);
        else if (k == "exp") o.pm_exponent = std::stoi(v);
        else if (k == "reload") reload = std::stoi(v);
        else if (k == "lmocen") lmocen = std::stoi(v);  // -8 (needs reload): 1 centres, 2 centres and dipole analysis
        else if (!k.empty()) throw std::invalid_argument("--orbloc: unknown key " + k);
      }
      std::string fch;
      std::vector<std::array<int, 3>> cls;
      g_out.print(localize_orbitals(w, isel, type, orbs, o, &fch, nthreads, &cls));
      if (!fch.empty()) {
        g_out.file("new.fch", fch);
        if (reload) {
          g_out.print(" Loading new.fch...\n");
          w = read_wavefunction("new.fch");
          g_out.print(" Loading finished!\n");
          if (lmocen > 0) {
            std::string c, dp;
            g_out.print(lmo_centers_dipoles(w, isel, o.docore, cls, lmocen == 2, &c, &dp));
            if (!c.empty()) g_out.file("LMOcen.txt", c);
            if (!dp.empty()) g_out.file("LMOdip.txt", dp);
          }
        }
      }
    } else if (a == "--promol-wfn") {  // 1000 -> 17: "ATOMWFN_DIR[;y]"
      const auto f = semis(next());
      g_out.print(promolecular_wavefunction(w, f.at(0), f.size() > 1 && (f[1] == "y" || f[1] == "Y")));
    } else if (a == "--eda-sbl") {  // 21 -> 2: Gaussian output with ExtraLinks=L608
      g_out.print(eda_sbl(w, next(), 75, 434, 10.0, nthreads));
    } else if (a == "--hf-energy") {  // 1000 -> 87
      g_out.print(hf_energy_report(w, nthreads));
    } else if (a == "--gtf-eri" || a == "--orb-eri") {  // 1000 -> 88 / 89: "I,J,K,L[;I,J,K,L...]"
      std::vector<std::array<int, 4>> q;
      for (const auto& x : semis(next())) {
        const auto v = nums(x);
        q.push_back({static_cast<int>(v.at(0)), static_cast<int>(v.at(1)), static_cast<int>(v.at(2)), static_cast<int>(v.at(3))});
      }
      g_out.print(a == "--gtf-eri" ? gtf_eri_report(w, q) : orbital_eri_report(w, q, nthreads));
    } else if (a == "--orb-as-basis") {  // 1000 -> 15 / -15: "15" or "-15"
      g_out.print(wfn_orbitals_as_basis(w, std::stoi(next()) < 0));
    } else if (a == "--frag-nucatt") {  // 1000 -> 90: "ORB;ATOMS"
      const auto f = semis(next());
      const Fragment fr = fragment_arg(f.at(1));
      const std::vector<int> at(fr.begin(), fr.end());
      g_out.print(orbital_fragment_nuclear_attraction(w, std::stoi(f.at(0)), at, nthreads));
    } else if (a == "--swap-occ-ene") {  // 1000 -> 91
      g_out.print(wfn_swap_occupations_energies(w));
    } else if (a == "--edf-info") {  // 1000 -> 99
      g_out.print(edf_information(w));
    } else if (a == "--sanity") {  // 1000 -> 100: 1|2|3
      g_out.print(wfn_sanity(w, std::stoi(next())));
    } else if (a == "--multipole") {  // 300 -> 5
      g_out.print(multipole_moments(w));
    } else if (a == "--atm-bond-dip") {  // 200 -> 2: "ACTION[;ACTION...]" (1:ATOM, 2:I,J | 2:b, 3:ATOM, 10)
      const auto f = semis(next());
      std::string dm[3];
      g_out.print(atomic_bond_dipoles(w, f, dm));
      if (!dm[0].empty()) {
        g_out.file("dipmatx.txt", dm[0]);
        g_out.file("dipmaty.txt", dm[1]);
        g_out.file("dipmatz.txt", dm[2]);
      }
    } else if (a == "--coul-exc") {  // 200 -> 17: "I,J;5:SPACING|7:ox,oy,oz,dx,dy,dz,nx,ny,nz;ACTION..." (1, 3, 2=V, 4=V)
      const auto f = semis(next());
      const auto ij = nums(f.at(0));
      const auto c = f.at(1).find(':');
      const int sel = std::stoi(f[1].substr(0, c));
      std::vector<double> gv;
      {
        std::string t = f[1].substr(c + 1);
        size_t p = 0;
        while (p <= t.size()) {
          const auto q = t.find(',', p);
          gv.push_back(std::stod(t.substr(p, q == std::string::npos ? std::string::npos : q - p)));
          if (q == std::string::npos) break;
          p = q + 1;
        }
      }
      std::string scr;
      const GridSpec g = grid_fixed_spacing(w, sel, gv, 6.0, &scr);
      g_out.print(scr);
      g_out.print(orbital_coulomb_exchange(w, static_cast<int>(ij.at(0)), static_cast<int>(ij.at(1)), g,
                                           std::vector<std::string>(f.begin() + 2, f.end()), nthreads));
    } else if (a == "--orb-corres") {  // 200 -> 6: "FILE2;RANGE1;RANGE2[;Q...]" (RANGE "" = all or "i,j"; Q orbital or -1/-2/-3)
      const auto f = semis(next());
      const Wavefunction w2 = read_wavefunction(f.at(0));
      std::array<int, 4> r{0, 0, 0, 0};
      for (int k = 0; k < 2; ++k)
        if (f.size() > static_cast<size_t>(k + 1) && !f[static_cast<size_t>(k + 1)].empty()) {
          const auto x = nums(f[static_cast<size_t>(k + 1)]);
          r[static_cast<size_t>(2 * k)] = static_cast<int>(x.at(0));
          r[static_cast<size_t>(2 * k + 1)] = static_cast<int>(x.at(1));
        }
      std::vector<int> q;
      for (size_t k = 3; k < f.size(); ++k) q.push_back(std::stoi(f[k]));
      std::string c1, c2, c3;
      g_out.print(orbital_correspondence(w, w2, r, q, &c1, &c2, &c3, nthreads));
      if (!c1.empty()) g_out.file("convmat.txt", c1);
      if (!c2.empty()) g_out.file("Snormmat.txt", c2);
      if (!c3.empty()) g_out.file("Snorm2mat.txt", c3);
    } else if (a == "--intermol-ovlp") {  // 100 -> 15: "MONOMER1;MONOMER2;Q1[;Q2...]" (Q: "i,j" or "o" -> ovlpint.txt)
      const auto f = semis(next());
      const Wavefunction m1 = read_wavefunction(f.at(0)), m2 = read_wavefunction(f.at(1));
      std::string t;
      g_out.print(intermolecular_orbital_overlap(w, m1, m2, std::vector<std::string>(f.begin() + 2, f.end()), &t));
      if (!t.empty()) g_out.file("ovlpint.txt", t);
    } else if (a == "--combine") {  // 100 -> 19: "1|2|3;FILE2[;FILE3...][;same][;flip=I,J]" (fragment 1 = the loaded file)
      const auto f = semis(next());
      const int ifile = std::stoi(f.at(0));
      std::vector<Wavefunction> frags{read_wavefunction(w.source_path)};  // the original reloads fragment 1 from disk
      bool same = false;
      std::vector<int> flip_idx;
      for (size_t k = 1; k < f.size(); ++k) {
        if (f[k] == "same") same = true;
        else if (f[k].rfind("flip=", 0) == 0)
          for (double x : nums(f[k].substr(5))) flip_idx.push_back(static_cast<int>(x));
        else if (!f[k].empty()) frags.push_back(read_wavefunction(f[k]));
      }
      std::vector<int> flip(frags.size(), 0);
      for (int x : flip_idx) flip.at(static_cast<size_t>(x - 1)) = 1;
      Wavefunction c;
      const std::string t = combine_fragments(frags, ifile, same, flip, &c);
      g_out.print(t);
      if (t.find("Error:") == std::string::npos) {
        const char* name = ifile == 1 ? "combine.wfn" : ifile == 2 ? "combine.mwfn" : "combine.fch";
        g_out.file(name, ifile == 1 ? wfn_text(c) : ifile == 2 ? mwfn_text(c, 0) : fch_text(c));
        g_out.print(std::string(" Combined wavefunction has been outputted to ") + name + " in current folder\n");
        if (ifile != 1) g_out.print(" The orbitals are sorted from occupation number from high to low\n");
      }
    } else if (a == "--orb-int") {  // 200 -> 10: "TYPE;RANGE[;I1,I2;J1,J2]" or "TYPE;6;I,J[;I,J...]" (writes orbint.txt)
      const auto f = semis(next());
      const int type = std::stoi(f.at(0)), range = std::stoi(f.at(1));
      std::array<int, 4> bnd{0, 0, 0, 0};
      std::vector<std::array<int, 2>> pairs;
      if (range == 5) {
        const auto x = nums(f.at(2)), y = nums(f.at(3));
        bnd = {static_cast<int>(x.at(0)), static_cast<int>(x.at(1)), static_cast<int>(y.at(0)), static_cast<int>(y.at(1))};
      } else if (range == 6) {
        for (size_t k = 2; k < f.size(); ++k) {
          const auto x = nums(f[k]);
          pairs.push_back({static_cast<int>(x.at(0)), static_cast<int>(x.at(1))});
        }
      }
      std::string t;
      g_out.print(orbital_integrals(w, type, range, bnd, pairs, &t, nthreads));
      if (range != 6 || w.kind == WfnKind::RestrictedMC || w.kind == WfnKind::UnrestrictedMC) g_out.file("orbint.txt", t);
    } else if (a == "--fch-no") {  // 200 -> 16: "DENSTYPE;NOTYPE[;y]" (y: export new.mwfn and reload it)
      const auto f = semis(next());
      const std::string t = fch_natural_orbitals(w, f.at(0), f.size() > 1 ? std::stoi(f[1]) : 1);
      g_out.print(t);
      if (f.size() > 2 && f[2] == "y" && t.find(" Done!") != std::string::npos) {
        int nzero = 0;
        g_out.file("new.mwfn", mwfn_text(w, 0, &nzero));
        g_out.print(" The NOs have been exported to new.mwfn in current folder\n Loading new.mwfn...\n");
        w = read_wavefunction("new.mwfn");
        g_out.print(" Loading finished, now you can use main function 0 to visualize NOs as isosurfaces, or perform various wavefunction analyses based on the NOs\n");
      }
    } else if (a == "--lowdin-occ") {  // 200 -> 21
      g_out.print(lowdin_orthogonalize_occupied(w));
    } else if (a == "--orb-energy") {  // 300 -> 6: "FOCKFILE;0|1|2|3" (1/3 write orbene.txt, 2/3 replace energies)
      const auto f = semis(next());
      std::string t;
      g_out.print(orbital_energies_from_fock(w, f.at(0), f.size() > 1 ? std::stoi(f[1]) : 0, &t));
      if (!t.empty()) g_out.file("orbene.txt", t);
    } else if (a == "--fock-export") {  // 100 -> 17: PATH
      const std::string path = next();
      std::string note;
      const std::string t = fock_export_text(w, &note);
      g_out.print(note);
      g_out.file(path, t);
    } else if (a == "--export-xyz") {  // 26 -> 2 -> -1 on the current atoms
      g_out.file(next(), xyz_text(w));
    } else if (a == "--write-wfn") {
      const std::string path = next();
      int nzero = 0;
      g_out.file(path, wfn_text(w, true, &nzero));
      if (nzero > 0) g_out.print(" Note: Found" + strf("%10d", nzero) + " zero occupied orbitals and have discarded them\n");
    } else if (a == "--write-fch") {
      g_out.file(next(), fch_text(w));
    } else if (a == "--write-mwfn") {  // "PATH[;0|1|2]" (2: with density and overlap matrices)
      const std::string v = next();
      const auto c = v.find(';');
      int nzero = 0;
      g_out.file(v.substr(0, c), mwfn_text(w, c == std::string::npos ? 0 : std::stoi(v.substr(c + 1)), &nzero));
      if (nzero > 0) g_out.print(" Note: There are" + strf("%5d", nzero) + " orbitals with all-zero coefficients, which were not exported\n");
    } else if (a == "--list-gtf") {  // 6 -> 1
      g_out.print(list_gtfs(w));
    } else if (a == "--list-basis") {  // 6 -> 2
      g_out.print(list_basis_functions(w));
    } else if (a == "--list-orb") {  // 6 -> 3
      g_out.print(list_orbitals(w));
    } else if (a == "--orb") {  // 6 -> 4: orbital index
      g_out.print(orbital_details(w, std::stoi(next())));
    } else if (a == "--fock") {  // 6 -> 7 -> 0: "gen|FILE[;PATH|-]" (gen: from orbital energies and coefficients)
      std::string v = next();
      const auto c = v.find(';');
      const std::string src = v.substr(0, c), dest = c == std::string::npos ? "intmat.txt" : v.substr(c + 1);
      std::string note;
      const FockMatrices f = src == "gen" ? fock_from_orbitals(w, &note) : load_fock_file(w, src, &note);
      g_out.print(note);
      const std::string t = fock_matrix_text(w, f);
      if (dest == "-") g_out.print(t);
      else g_out.file(dest, t);
    } else if (a == "--cmat" || a == "--pmat" || a == "--intmat") {  // 6 -> 5 / 6 / 7: "[TYPE;]PATH" (PATH "-" = screen)
      std::string v = next();
      int type = 0;
      if (a == "--intmat") {
        const auto c = v.find(';');
        type = std::stoi(v.substr(0, c));
        v = c == std::string::npos ? "intmat.txt" : v.substr(c + 1);
      }
      const std::string t = a == "--cmat" ? coefficient_matrix_text(w) : a == "--pmat" ? density_matrix_text(w) : integral_matrix_text(w, type);
      if (v == "-") g_out.print(t);
      else g_out.file(v, t);
    } else {
      throw std::invalid_argument("unknown option " + a);
    }
  }
  g_out.add("format", json_str(w.format));
  g_out.add("nmo", std::to_string(w.nmo()));
  g_out.add("nprims", std::to_string(w.nprims()));
  return g_out.finish();
}

int main(int argc, char** argv) {
  if (argc < 3) {
    usage();
    return 2;
  }
  std::string cmd = argv[1], file = argv[2];
  if (cmd == "fuzzy") {
    try {
      return cmd_fuzzy(argc, argv);
    } catch (const std::exception& e) {
      std::fprintf(stderr, "%s\n", e.what());
      return 1;
    }
  }
  {
    using Cmd = int (*)(int, char**);
    const std::vector<std::pair<std::string, Cmd>> p4 = {
        {"aigm", cmd_aigm}, {"anci", cmd_anci},   {"vdwpot", cmd_vdwpot}, {"igm", cmd_igm},         {"weak", cmd_weak},
        {"gridproc", cmd_gridproc}, {"topo", cmd_topo}, {"basin", cmd_basin}, {"surface", cmd_surface},
        {"geom", cmd_geom}, {"modwfn", cmd_modwfn}, {"export", cmd_export}, {"scfmon", cmd_scfmon}};
    for (const auto& [name, fn] : p4) {
      if (cmd != name) continue;
      std::vector<char*> args;  // --json is handled here, the command sees the other arguments
      for (int i = 0; i < argc; ++i) {
        if (i >= 3 && std::string(argv[i]) == "--json") g_out.json = true;
        else args.push_back(argv[i]);
      }
      g_out.command = name;
      try {
        return fn(static_cast<int>(args.size()), args.data());
      } catch (const std::exception& e) {
        return g_out.fail(e.what());
      }
    }
  }
  bool json = false, with_coef = false, alie_decomp = false;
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
    for (int i = 3; i < argc; ++i) {
      std::string a = argv[i];
      auto need = [&](int n) {
        if (i + n >= argc) throw std::invalid_argument("missing value after " + a);
      };
      if (a == "--json") json = true;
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
      } else if (a == "--ref") {  // 1000 -> 1 reference point of functions 17/19: "x,y,z" Bohr, "x,y,z A" Angstrom
        need(1);
        std::string s = argv[++i];
        const bool ang = s.find('A') != std::string::npos;
        for (char& ch : s)
          if (ch == ',' || ch == 'A') ch = ' ';
        std::istringstream in(s);
        Vec3 r{};
        if (!(in >> r[0] >> r[1] >> r[2])) throw std::invalid_argument("--ref needs x,y,z (Bohr) or \"x,y,z A\"");
        if (ang)
          for (double& x : r) x /= kBohrToAngstrom;
        fpar.ref = r;
      } else throw std::invalid_argument("unknown option " + a);
    }
    if (cmd == "nbo") return cmd_nbo(file, json);
    if (cmd == "etsnocv") {  // main function 23: --frags "F1;F2;..." --actions "A;B;..." (see ets_nocv_session)
      std::vector<std::string> acts, frs;
      {
        std::stringstream ss(adndp_actions);
        for (std::string x; std::getline(ss, x, ';');)
          if (!x.empty()) acts.push_back(x);
        std::stringstream sf(cda_frags);
        for (std::string x; std::getline(sf, x, ';');)
          if (!x.empty()) frs.push_back(x);
      }
      std::map<std::string, std::string> files;
      std::fputs(ets_nocv_session(file, frs, acts, &files, nthreads).c_str(), stdout);
      for (const auto& [n, t] : files) {
        std::ofstream f(n);
        f << t;
      }
      return 0;
    }
    if (cmd == "cdft") {  // main function 22: --actions "A;B;..." (see cdft_session)
      std::vector<std::string> acts;
      {
        std::stringstream ss(adndp_actions);
        for (std::string x; std::getline(ss, x, ';');)
          if (!x.empty()) acts.push_back(x);
      }
      std::map<std::string, std::string> files;
      std::fputs(cdft_session(file, acts, &files, nthreads).c_str(), stdout);
      for (const auto& [n, t] : files) {
        std::ofstream f(n);
        f << t;
      }
      return 0;
    }
    if (cmd == "other") {  // main functions 100/200/300 (P6 M7): --actions "A;B;..." (see other_session)
      std::vector<std::string> acts;
      {
        std::stringstream ss(adndp_actions);
        for (std::string x; std::getline(ss, x, ';');)
          if (!x.empty()) acts.push_back(x);
      }
      std::map<std::string, std::string> files;
      std::fputs(other_session(file, acts, &files, nthreads).c_str(), stdout);
      for (const auto& [n, t] : files) {
        std::ofstream f(n);
        f << t;
      }
      return 0;
    }
    if (cmd == "cda") {  // main function 16: --frags "F1;F2;..." --actions "A;B;..." (see cda_session)
      std::vector<std::string> acts, frs;
      {
        std::stringstream ss(adndp_actions);
        for (std::string x; std::getline(ss, x, ';');)
          if (!x.empty()) acts.push_back(x);
        std::stringstream sf(cda_frags);
        for (std::string x; std::getline(sf, x, ';');)
          if (!x.empty()) frs.push_back(x);
      }
      std::map<std::string, std::string> files;
      std::fputs(cda_session(file, frs, acts, &files).c_str(), stdout);
      for (const auto& [n, t] : files) {
        std::ofstream f(n);
        f << t;
      }
      return 0;
    }
    if (cmd == "adndp") {  // main function 14: --actions "A;B;..." (see adndp_session)
      std::vector<std::string> acts;
      {
        std::stringstream ss(adndp_actions);
        for (std::string x; std::getline(ss, x, ';');)
          if (!x.empty()) acts.push_back(x);
      }
      std::map<std::string, std::string> files;
      std::fputs(adndp_session(file, acts, &files).c_str(), stdout);
      for (const auto& [n, t] : files) {
        std::ofstream f(n);
        f << t;
      }
      return 0;
    }
    if (cmd == "chgint") {  // population menu 7 -> -2 on a .chg file
      if (frag1_arg.empty() || frag2_arg.empty()) throw std::invalid_argument("chgint requires --frag1 and --frag2");
      const auto at = read_chg_file(file);
      const ChargeInteraction r = fragment_charge_interaction(at, fragment_arg(frag1_arg), fragment_arg(frag2_arg));
      if (!json)
        std::fputs(r.report.c_str(), stdout);
      else
        std::printf("{\"hartree\":%s,\"kj_mol\":%s,\"kcal_mol\":%s}\n", g17(r.hartree).c_str(), g17(r.kj_mol).c_str(),
                    g17(r.kcal_mol).c_str());
      return 0;
    }
    Wavefunction w = read_wavefunction(file);
    if (cmd == "info") return cmd_info(w, json, with_coef);
    if (cmd == "orthonorm") return cmd_orthonorm(w, json);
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
      for (int k : orbs)
        if (k < 1 || k > w.nmo()) throw std::invalid_argument("orbital index out of range 1.." + std::to_string(w.nmo()));
      return cmd_point(w, pts, unit, deriv, orbs, nthreads, json);
    }
    if (cmd == "integrate") {
      if (func == 4 || func == 44) {
        if (orbital1 < 1 || orbital1 > w.nmo()) throw std::invalid_argument("--orbital out of range");
        fpar.orbital = orbital1 - 1;
      }
      return cmd_integrate(w, func, fpar, radpot, sphpot, radcut, nthreads, json);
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
    if (cmd == "charge" && w.cell.dims > 0 && (method == 2 || method == 10 || method == 11 || method == 12 || method == 13 || method == 18))
      throw std::invalid_argument("Error: This method currently does not support periodic wavefunction!");  // population.f90:72
    if (cmd == "charge" && method == 18) {
      RespOptions ro;
      ro.points.nthreads = nthreads;
      ro.two_stage = !resp_one_stage;
      ro.grid_type = resp_grid;
      ro.equivalence = resp_eqv;
      if (!frag1_arg.empty()) ro.points.fragment = fragment_arg(frag1_arg);
      ro.points.esp_type = esp_type;
      ro.points.radii = fit_radii;
      ro.points.mk_density = mk_density;
      ro.points.chelpg_spacing = chelpg_spacing;
      ro.points.chelpg_extension = chelpg_extension;
      if (!mk_layers_arg.empty())
        for (double x : parse_list(mk_layers_arg)) ro.points.mk_layers.push_back(x);
      if (!resp_eqv_file.empty()) {  // one group per line, e.g. 1,3-5 (str2arr syntax)
        std::ifstream in(resp_eqv_file);
        if (!in) throw std::runtime_error("cannot open " + resp_eqv_file);
        std::string line;
        while (std::getline(in, line))
          if (line.find_first_not_of(" \t\r") != std::string::npos) {
            line.erase(std::remove(line.begin(), line.end(), ' '), line.end());
            ro.equivalence_groups.push_back(fragment_arg(line));
          }
        ro.equivalence = 1;
      }
      if (!resp_chgcons_file.empty()) {  // "atoms value" per line, atoms in str2arr syntax
        std::ifstream in(resp_chgcons_file);
        if (!in) throw std::runtime_error("cannot open " + resp_chgcons_file);
        std::string line;
        while (std::getline(in, line)) {
          while (!line.empty() && (line.back() == ' ' || line.back() == '\r')) line.pop_back();
          if (line.empty()) continue;
          const size_t sp = line.rfind(' ');
          if (sp == std::string::npos) throw std::runtime_error("bad charge constraint line: " + line);
          std::string at = line.substr(0, sp);
          at.erase(std::remove(at.begin(), at.end(), ' '), at.end());
          ro.charge_constraints.push_back({fragment_arg(at), std::stod(line.substr(sp + 1))});
        }
      }
      const RespResult r = resp_charges(w, ro);
      if (!chg_arg.empty()) {
        std::ofstream cs(chg_arg);
        if (!cs) throw std::runtime_error("cannot write " + chg_arg);
        cs << chg_file_text(w, r.charge);
      }
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::printf("{\"method\":18,\"charge\":%s,\"npoints\":%zu,\"rmse\":%s,\"rrmse\":%s}\n", vec_json(r.charge).c_str(),
                    r.points.size(), g17(r.rmse).c_str(), g17(r.rrmse).c_str());
      }
      return 0;
    }
    if (cmd == "charge" && (method == 12 || method == 13)) {
      EspFitOptions eo;
      eo.nthreads = nthreads;
      if (!frag1_arg.empty()) eo.fragment = fragment_arg(frag1_arg);
      if (!atoms_arg.empty()) eo.atoms = fragment_arg(atoms_arg);
      eo.esp_type = esp_type;
      eo.radii = fit_radii;
      eo.mk_density = mk_density;
      eo.chelpg_spacing = chelpg_spacing;
      eo.chelpg_extension = chelpg_extension;
      if (!mk_layers_arg.empty())
        for (double x : parse_list(mk_layers_arg)) eo.mk_layers.push_back(x);
      const EspFitResult r = esp_fit_charges(w, method, eo);
      if (!chg_arg.empty()) {
        std::ofstream cs(chg_arg);
        if (!cs) throw std::runtime_error("cannot write " + chg_arg);
        cs << chg_file_text(w, r.charge);
      }
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::printf("{\"method\":%d,\"charge\":%s,\"npoints\":%zu,\"rmse\":%s,\"rrmse\":%s}\n", method,
                    vec_json(r.charge).c_str(), r.points.size(), g17(r.rmse).c_str(), g17(r.rrmse).c_str());
      }
      return 0;
    }
    if (cmd == "charge") {
      if (method == 21 || method == 22 || method == 23) {
        CmbisOptions co;
        co.nthreads = nthreads;
        co.pbc_spacing = pbc_spacing;
        co.grid_quality = cmbis_grid;
        co.constraint = cmbis_constraint;
        co.double_integration = cmbis_dblint;
        if (!cmbis_plot_arg.empty()) {
          std::ifstream pin(cmbis_plot_arg);
          if (!pin) throw std::runtime_error("fort.80 file not found: " + cmbis_plot_arg);
          std::ostringstream ss;
          ss << pin.rdbuf();
          co.plot_input = ss.str();
        }
        const CmbisResult r = method == 21 ? cmbis(w, co) : (method == 22 ? embis(w, co) : aembis(w, co));
        if (!chg_arg.empty()) {
          std::ofstream cs(chg_arg);
          if (!cs) throw std::runtime_error("cannot write " + chg_arg);
          cs << chg_file_text(w, r.charge);  // imode=0: printatmchg prints the raw charges, not normalized
        }
        if (cmbis_mpl) {
          // eoutatommpl/outatommpl: <name>.<ext> in the current folder, name = file name up to the first '.'
          std::string stem = file.substr(file.find_last_of('/') == std::string::npos ? 0 : file.find_last_of('/') + 1);
          if (stem.find('.') != std::string::npos) stem.erase(stem.find('.'));
          auto save = [&](const std::string& text, const char* ext) {
            const std::string fn = stem + "." + ext;
            std::ofstream out(fn);
            if (!out) throw std::runtime_error("cannot write " + fn);
            out << text;
            std::fprintf(stderr, " Atomic multipoles have been saved to %s in current folder\n", fn.c_str());
          };
          save(r.mpl_file, method == 21 ? "mbis_mpl" : (method == 22 ? "embis_mpl" : "aembis_mpl"));
          if (r.has_constrained) save(r.constrained_mpl_file, method == 21 ? "cmbis_mpl" : "cembis_mpl");
        }
        if (!json) {
          std::fputs(r.report.c_str(), stdout);
          if (!r.plot_output.empty()) std::fputs(r.plot_output.c_str(), stdout);
        } else {
          auto mpl = [&](const MbisMultipoles& m) {
            return "{\"achg\":" + mat_json(m.achg) + ",\"adip\":" + mat_json(m.adip) + ",\"aquad\":" + mat_json(m.aquad) +
                   ",\"aquadt\":" + mat_json(m.aquadt) + ",\"aoct\":" + mat_json(m.aoct) + ",\"aoctt\":" + mat_json(m.aoctt) +
                   ",\"ahex\":" + mat_json(m.ahex) + ",\"ahext\":" + mat_json(m.ahext) + ",\"mchg\":" + g17(m.mchg) +
                   ",\"mdip\":" + mat_json(m.mdip) + ",\"mquad\":" + mat_json(m.mquad) + ",\"mquadt\":" + mat_json(m.mquadt) +
                   ",\"moct\":" + mat_json(m.moct) + ",\"moctt\":" + mat_json(m.moctt) + ",\"mhex\":" + mat_json(m.mhex) +
                   ",\"mhext\":" + mat_json(m.mhext) + ",\"tsum1\":" + g17(m.tsum1) + ",\"tsum2\":" + g17(m.tsum2) + "}";
          };
          std::string o = "{\"method\":" + std::to_string(method) + ",\"cycles\":" + std::to_string(r.cycles) +
                          ",\"converged\":" + (r.converged ? "true" : "false") + ",\"charge\":" + vec_json(r.charge) +
                          ",\"atomic_volume\":" + vec_json(r.atomic_volume) + ",\"bond_order\":" + mat_json(r.bond_order) +
                          ",\"dsinfo\":" + g17(r.dsinfo) + ",\"multipoles\":" + mpl(r.mpl);
          if (r.has_dblint)
            o += ",\"dblint\":{\"nelec\":" + g17(r.dbl_nelec) + ",\"vnn\":" + g17(r.dbl_vnn) + ",\"vne\":" + g17(r.dbl_vne) +
                 ",\"jee\":" + g17(r.dbl_jee) + ",\"vaa_total\":" + g17(r.dbl_vaa_total) + ",\"vaa\":" + mat_json(r.dbl_vaa) + "}";
          if (r.has_constrained) {
            Eigen::VectorXd kap(static_cast<Eigen::Index>(r.kappa.size()));
            for (size_t k = 0; k < r.kappa.size(); ++k) kap[static_cast<Eigen::Index>(k)] = r.kappa[k];
            o += ",\"constrained\":{\"multipoles\":" + mpl(r.constrained_mpl) + ",\"dsinfo\":" + g17(r.constrained_dsinfo) +
                 ",\"kappa\":" + vec_json(kap) + "}";
          }
          std::printf("%s}\n", o.c_str());
        }
        return 0;
      }
      if (method != 1 && method != 2 && (method < 5 || method > 9) && method != 10 && method != 11 &&
          (method != 15 && method != 16 && method != -16) && method != 20 && method != 21 && method != 22 && method != 24 && method != 17 &&
          method != 19)
        throw std::invalid_argument("charge: unsupported --method");
      ChargeOptions opt;
      opt.nthreads = nthreads;
      if (!frag1_arg.empty()) opt.fragment = fragment_arg(frag1_arg);
      opt.atmrad_dir = atmrad_arg;
      if (!net_charge_arg.empty()) opt.net_charge = std::stod(net_charge_arg);
      opt.eem_parameter_set = eem_set;
      opt.qeq_variant = qeq_variant;
      opt.pbc_algorithm = pbc_grid;
      opt.pbc_spacing = pbc_spacing;
      opt.eqeq = eqeq;
      const ChargeResult r = compute_charges(w, static_cast<ChargeMethod>(method), opt);
      if (!chg_arg.empty()) {
        std::ofstream cs(chg_arg);
        if (!cs) throw std::runtime_error("cannot write " + chg_arg);
        cs << chg_file_text(w, chg_charges(r));
      }
      if (!json) {
        const std::string text = r.report.empty() ? format_charge_report(w, r) : r.report;
        std::fputs(text.c_str(), stdout);
        if (!outpath.empty()) {
          std::ofstream os(outpath);
          os << text;
        }
      } else {
        std::string o = "{\"method\":" + std::to_string(method) +
                        (r.iterations ? ",\"iterations\":" + std::to_string(r.iterations) : "") +
                        ",\"population\":" + vec_json(r.population) +
                        ",\"alpha_population\":" + vec_json(r.alpha_population) +
                        ",\"beta_population\":" + vec_json(r.beta_population) +
                        ",\"spin_population\":" + vec_json(r.spin_population) + ",\"charge\":" + vec_json(r.charge) +
                        (r.normalized_charge.size() ? ",\"normalized_charge\":" + vec_json(r.normalized_charge) : "") +
                        ",\"basis_population\":" + vec_json(r.basis_population) +
                        ",\"basis_alpha_population\":" + vec_json(r.basis_alpha_population) +
                        ",\"basis_beta_population\":" + vec_json(r.basis_beta_population) +
                        ",\"basis_spin_population\":" + vec_json(r.basis_spin_population) +
                        ",\"shell_population\":" + vec_json(r.shell_population) +
                        ",\"shell_alpha_population\":" + vec_json(r.shell_alpha_population) +
                        ",\"shell_beta_population\":" + vec_json(r.shell_beta_population) +
                        ",\"shell_spin_population\":" + vec_json(r.shell_spin_population) +
                        ",\"gross_atom\":" + mat_json(r.gross_atom);
        if (r.fragment_charge) o += ",\"fragment_charge\":" + g17(*r.fragment_charge);
        if (r.fragment_population) o += ",\"fragment_population\":" + g17(*r.fragment_population);
        if (r.fragment_spin_population) o += ",\"fragment_spin_population\":" + g17(*r.fragment_spin_population);
        std::printf("%s}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "orbcomp" && method == 100) {
      LobaOptions lo;
      lo.nthreads = nthreads;
      lo.mloba = mloba;
      if (loba_threshold > 0) lo.threshold_percent = loba_threshold;
      if (!frag1_arg.empty()) lo.fragment = fragment_arg(frag1_arg);
      const LobaResult r = loba(w, lo);
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::string o = "{\"method\":100,\"oxidation_state\":[";
        for (size_t i = 0; i < r.oxidation_state.size(); ++i) o += (i ? "," : "") + std::to_string(r.oxidation_state[i]);
        o += "],\"sum\":" + std::to_string(r.sum) + ",\"atom_composition\":" + mat_json(r.atom_composition);
        if (r.fragment_oxidation_state) o += ",\"fragment\":" + std::to_string(*r.fragment_oxidation_state);
        std::printf("%s}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "orbcomp") {
      if (method < 1 || method > 10) throw std::invalid_argument("orbcomp: unsupported --method");
      std::vector<int> selected;
      for (int k : orbs) {
        if (k < 1 || k > w.nmo()) throw std::invalid_argument("orbital index out of range");
        selected.push_back(k - 1);
      }
      OrbCompOptions opt;
      opt.nthreads = nthreads;
      opt.method = static_cast<OrbCompMethod>(method);
      opt.atmrad_dir = atmrad_arg;
      if (!frag1_arg.empty()) opt.fragment1 = fragment_arg(frag1_arg);
      if (!frag2_arg.empty()) opt.fragment2 = fragment_arg(frag2_arg);
      const OrbCompResult r = orbital_composition(w, selected, opt);
      if (!json) {
        std::fputs(format_orbital_composition(w, r, opt).c_str(), stdout);
      } else {
        std::string o = "{\"method\":" + std::to_string(method) + ",\"orbitals\":[";
        for (size_t k = 0; k < r.orbitals.size(); ++k) {
          const auto& x = r.orbitals[k];
          if (k) o += ",";
          o += "{\"orbital\":" + std::to_string(x.orbital + 1) + ",\"basis_local\":" + vec_json(x.basis_local) +
               ",\"basis_cross\":" + vec_json(x.basis_cross) + ",\"basis_total\":" + vec_json(x.basis_total) +
               ",\"shell_total\":" + vec_json(x.shell_total) + ",\"atom_total\":" + vec_json(x.atom_total) +
               ",\"fragment1\":" + g17(100.0 * (x.fragment1 + x.fragment_internal_cross + x.fragment_external_cross)) +
               ",\"fragment12_total\":" + g17(100.0 * x.fragment12_total) +
               ",\"delocalization_index\":" + g17(x.delocalization_index) +
               ",\"sum_before_normalization\":" + g17(x.sum_before_normalization) + "}";
        }
        std::printf("%s]}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "bondorder" && (method == 7 || method == 8)) {
      FuzzyBondOptions fo;
      fo.nthreads = nthreads;
      if (pbc_spacing_set) fo.pbc_spacing = pbc_spacing;
      if (!frag1_arg.empty()) fo.fragment1 = fragment_arg(frag1_arg);
      if (!frag2_arg.empty()) fo.fragment2 = fragment_arg(frag2_arg);
      const FuzzyBondResult r = method == 7 ? fuzzy_bond_order(w, fo) : laplacian_bond_order(w, fo);
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
        if (!outpath.empty()) {
          std::ofstream out(outpath);
          out << r.matrix_file;
        }
      } else {
        std::string o = "{\"method\":" + std::to_string(method) + ",\"total\":" + mat_json(r.total);
        if (r.spin_resolved) o += ",\"alpha\":" + mat_json(r.alpha) + ",\"beta\":" + mat_json(r.beta);
        if (method == 7) o += ",\"aom_error\":" + g17(r.aom_error);
        if (r.fragment_total) o += ",\"fragment_total\":" + g17(*r.fragment_total);
        std::printf("%s}\n", o.c_str());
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
    if (cmd == "bondorder" && method == 20) {
      BodOptions bo;
      bo.mode = bod_mode;
      bo.file = bod_file;
      if (bod_mode == 1 || bod_mode == 2) {
        const Fragment c = fragment_arg(atoms_arg);
        if (c.size() != 2) throw std::invalid_argument("BOD modes 1/2 need --atoms i,j");
        bo.center1 = c[0];
        bo.center2 = c[1];
      } else if (bod_mode == 3) {
        bo.fragment1 = fragment_arg(frag1_arg);
        bo.fragment2 = fragment_arg(frag2_arg);
      }
      const BodResult r = bod_nado(w, bo);
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::string o = "{\"method\":20,\"eigenvalues\":" + vec_json(r.eigenvalues);
        if (r.eigenvalues_beta.size()) o += ",\"eigenvalues_beta\":" + vec_json(r.eigenvalues_beta);
        std::printf("%s}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "bondorder" && method == 10) {
      IbsiOptions io;
      io.nthreads = nthreads;
      io.grid = ibsi_grid;
      io.igm_type = ibsi_igm;
      if (!frag1_arg.empty()) io.fragment1 = fragment_arg(frag1_arg);
      if (!frag2_arg.empty()) io.fragment2 = fragment_arg(frag2_arg);
      for (double x : parse_list(atoms_arg)) io.atoms.push_back(static_cast<int>(x));
      const IbsiResult r = ibsi(w, io);
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::printf("{\"method\":10,\"dg_pair\":%s,\"ibsi\":%s}\n", mat_json(r.dg_pair).c_str(), mat_json(r.ibsi).c_str());
      }
      return 0;
    }
    if (cmd == "bondorder") {
      if (method != 1 && method != 2 && method != 3 && method != 4 && method != 5 && method != 6 && method != 11)
        throw std::invalid_argument("bondorder: P3-M1 supports --method 1|2|3|4|5|6|7|8|10|11");
      Fragment atoms;
      for (double x : parse_list(atoms_arg)) {
        if (x < 1 || x != std::floor(x)) throw std::invalid_argument("--atoms must contain positive integers");
        atoms.push_back(static_cast<int>(x));
      }
      if (method == 2 || method == 11) {
        if (atoms.empty()) throw std::invalid_argument("this bond-order method requires --atoms");
        if (method == 2) {
          McboOptions mo;
          mo.type = mcbo_type;
          const McboResult r = multicenter_bond_order(w, atoms, mo);
          if (!json) {
            std::printf("The multicenter bond order: %.10f\n", r.mixed);
            std::printf("The normalized multicenter bond order: %.10f\n", r.normalized_mixed);
            if (r.total != r.mixed) {
              std::printf("Alpha: %.7f\nBeta: %.7f\nTotal: %.7f\n", r.alpha, r.beta, r.total);
              std::printf("Normalized total: %.7f\n", r.normalized_total);
            }
          } else {
            std::printf("{\"method\":2,\"mixed\":%s,\"alpha\":%s,\"beta\":%s,\"total\":%s,"
                        "\"normalized_mixed\":%s,\"normalized_total\":%s}\n",
                        g17(r.mixed).c_str(), g17(r.alpha).c_str(), g17(r.beta).c_str(), g17(r.total).c_str(),
                        g17(r.normalized_mixed).c_str(), g17(r.normalized_total).c_str());
          }
        } else {
          const Av1245Result r = av1245(w, atoms);
          if (!json) {
            for (size_t i = 0; i < r.four_center.size(); ++i)
              std::printf("4-center electron sharing index of %d %d %d %d: %.8f\n",
                          atoms[i], atoms[(i + 1) % atoms.size()], atoms[(i + 3) % atoms.size()],
                          atoms[(i + 4) % atoms.size()], r.four_center[i]);
            std::printf("AV1245 times 1000 for the selected atoms is %.8f\n", r.av1245 * 1000.0);
            std::printf("AVmin times 1000 for the selected atoms is %.6f\n", r.avmin * 1000.0);
          } else {
            std::string o = "{\"method\":11,\"four_center\":[";
            for (size_t i = 0; i < r.four_center.size(); ++i) o += (i ? "," : "") + g17(r.four_center[i]);
            o += "],\"av1245\":" + g17(r.av1245) + ",\"avmin\":" + g17(r.avmin) + ",\"avmin_atoms\":[";
            for (size_t i = 0; i < r.avmin_atoms.size(); ++i) o += (i ? "," : "") + std::to_string(r.avmin_atoms[i]);
            std::printf("%s]}\n", o.c_str());
          }
        }
        return 0;
      }
      if (method == 5 || method == 6) {
        if (atoms.size() != 2) throw std::invalid_argument("this bond-order method requires --atoms a,b");
        if (method == 5) {
          std::vector<BondOrderOrbitalContribution> rows;
          if (orbital1 > 0) rows.push_back(decompose_mulliken_bond_order(w, atoms[0], atoms[1], orbital1 - 1));
          else for (int i = 0; i < w.nmo(); ++i)
            if (w.occ[static_cast<size_t>(i)] != 0.0)
              rows.push_back(decompose_mulliken_bond_order(w, atoms[0], atoms[1], i));
          if (!json) {
            for (const auto& r : rows)
              std::printf("Orbital %6d Occ: %10.6f Energy: %12.6f contributes %14.8f\n",
                          r.orbital + 1, r.occupancy, r.energy, r.value);
          } else {
            std::string o = "{\"method\":5,\"contributions\":[";
            for (size_t i = 0; i < rows.size(); ++i) {
              if (i) o += ",";
              o += "{\"orbital\":" + std::to_string(rows[i].orbital + 1) + ",\"occ\":" + g17(rows[i].occupancy) +
                   ",\"energy\":" + g17(rows[i].energy) + ",\"value\":" + g17(rows[i].value) + "}";
            }
            std::printf("%s]}\n", o.c_str());
          }
        } else {
          const OrbitalPerturbationResult r = orbital_perturbed_mayer(w, atoms[0], atoms[1]);
          if (!json) {
            std::printf("Mayer bond order before orbital occupancy-perturbation: %.6f\n", r.before_total);
            for (const auto& p : r.perturbations)
              std::printf("%6d %12.5f %11.5f %12.6f %12.6f\n", p.orbital + 1, p.occupancy, p.energy,
                          p.total, p.variance);
            std::printf("Summing up occupancy perturbation from all orbitals: %.5f\n", r.summed_variance);
          } else {
            std::string o = "{\"method\":6,\"before\":" + g17(r.before_total) + ",\"perturbations\":[";
            for (size_t i = 0; i < r.perturbations.size(); ++i) {
              const auto& p = r.perturbations[i];
              if (i) o += ",";
              o += "{\"orbital\":" + std::to_string(p.orbital + 1) + ",\"occ\":" + g17(p.occupancy) +
                   ",\"energy\":" + g17(p.energy) + ",\"total\":" + g17(p.total) +
                   ",\"variance\":" + g17(p.variance) + "}";
            }
            std::printf("%s],\"summed_variance\":%s}\n", o.c_str(), g17(r.summed_variance).c_str());
          }
        }
        return 0;
      }
      BondOrderOptions opt;
      if (!frag1_arg.empty()) opt.fragment1 = fragment_arg(frag1_arg);
      if (!frag2_arg.empty()) opt.fragment2 = fragment_arg(frag2_arg);
      const BondOrderResult r = bond_order_matrix(w, static_cast<BondOrderMethod>(method), opt);
      if (!json) std::fputs(format_bond_order_report(w, r, opt).c_str(), stdout);
      else {
        std::string o = "{\"method\":" + std::to_string(method) + ",\"total\":" + mat_json(r.total) +
                        ",\"alpha\":" + mat_json(r.alpha) + ",\"beta\":" + mat_json(r.beta) +
                        ",\"valence\":" + vec_json(r.valence) + ",\"free_valence\":" + vec_json(r.free_valence);
        if (r.fragment_total) o += ",\"fragment_total\":" + g17(*r.fragment_total);
        std::printf("%s}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "func") {
      if (pts.empty()) throw std::invalid_argument("func: give --xyz or --points-file");
      if (func == 4 || func == 44) {
        if (orbital1 < 1 || orbital1 > w.nmo())
          throw std::invalid_argument("func 4/44: --orbital must be in 1.." + std::to_string(w.nmo()));
        fpar.orbital = orbital1 - 1;
      }
      return cmd_func(w, pts, unit, func, fpar, nthreads, json);
    }
    usage();
    return 2;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "openmtf: error: %s\n", e.what());
    return 1;
  }
}
