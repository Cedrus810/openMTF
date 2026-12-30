// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/command_spec.hpp"

#include <algorithm>
#include <charconv>
#include <cstdio>
#include <cstdlib>
#include <sstream>

namespace openmtf {
namespace {

OptionSpec flag(std::string name, std::string python_name, std::string help, std::string cli_only = {}) {
  OptionSpec o;
  o.name = std::move(name);
  o.kind = OptionKind::flag;
  o.python_name = std::move(python_name);
  o.cli_only_reason = std::move(cli_only);
  o.help = std::move(help);
  return o;
}

OptionSpec value(std::string name, OptionKind kind, std::string default_value, std::string python_name,
                 std::string help) {
  OptionSpec o;
  o.name = std::move(name);
  o.kind = kind;
  o.arity = 1;
  o.default_value = std::move(default_value);
  o.python_name = std::move(python_name);
  o.help = std::move(help);
  return o;
}

OptionSpec with_unit(OptionSpec o, std::string unit) {
  o.unit = std::move(unit);
  return o;
}

OptionSpec one_based(OptionSpec o) {
  o.index_base = "1";
  return o;
}

OptionSpec required(OptionSpec o) {
  o.required = true;
  return o;
}

OptionSpec choices(OptionSpec o, std::vector<std::string> values) {
  o.choices = std::move(values);
  return o;
}

OptionSpec repeatable(OptionSpec o) {
  o.repeatable = true;
  return o;
}

OptionSpec with_arity(OptionSpec o, int arity) {
  o.arity = arity;
  return o;
}

OptionSpec value_optional(OptionSpec o) {
  o.optional_value = true;
  return o;
}

OptionSpec cli_only(OptionSpec o, std::string reason) {
  o.python_name.clear();
  o.cli_only_reason = std::move(reason);
  return o;
}

// Options shared by the stable commands.
OptionSpec opt_json() {
  return flag("--json", "", "print the canonical JSON envelope (schema_version 1)",
              "output format; Python returns structured data");
}
OptionSpec opt_envelope() {
  return flag("--json-envelope", "", "alias of --json (canonical JSON envelope)",
              "output format; openmtf.run() returns the envelope as a dict");
}
OptionSpec opt_json_legacy() {
  return flag("--json-legacy", "", "print the pre-P8-M7 JSON shape instead of the canonical envelope",
              "compatibility output format; Python returns structured data");
}
OptionSpec opt_nthreads() {
  return value("--nthreads", OptionKind::integer, "1", "nthreads", "OpenMP threads; 0 = physical cores");
}
OptionSpec opt_xyz() {
  OptionSpec o = repeatable(with_unit(value("--xyz", OptionKind::vec3, "", "points", "a point X Y Z"),
                                      "--unit"));
  o.arity = 3;
  return o;
}
OptionSpec opt_points_file() {
  return cli_only(repeatable(value("--points-file", OptionKind::string, "", "",
                                   "file with one point per line, as 'x y z' or 'x,y,z'")),
                  "Python passes the points array directly");
}
OptionSpec opt_unit() {
  return choices(value("--unit", OptionKind::enumeration, "bohr", "unit", "unit of --xyz and --points-file"),
                 {"bohr", "angstrom"});
}
OptionSpec opt_func() {
  return required(value("--func", OptionKind::integer, "", "func", "real-space function 1..25, 44 or 100 (user-defined, see --user)"));
}
OptionSpec opt_orbital() {
  return one_based(value("--orbital", OptionKind::integer, "", "orbital", "orbital of functions 4 and 44"));
}
OptionSpec opt_edr_d() {
  return with_unit(value("--edr-d", OptionKind::real, "0.85", "edr_d", "length scale d of function 20"), "bohr");
}
OptionSpec opt_ref() {
  return with_unit(value("--ref", OptionKind::string, "0,0,0", "ref",
                         "reference point of functions 17 and 19: 'x,y,z' (Bohr) or 'x,y,z A' (Angstrom)"),
                   "bohr");
}

OptionSpec opt_user() {
  return value("--user", OptionKind::integer, "0", "user", "user-defined function of --func 100 (iuserfunc)");
}
OptionSpec opt_user_par() {
  return repeatable(value("--user-par", OptionKind::string, "", "user_par",
                          "NAME=VALUE, a parameter of the user-defined function"));
}
/// The same two options for ordered commands: they apply to the next function 100.
OptionSpec act_user() {
  return repeatable(value("--user", OptionKind::integer, "", "user", "user-defined function of the next function 100 (iuserfunc)"));
}

CommandSpec legacy(std::string name, std::string summary, std::string positionals, std::string options,
                   std::vector<std::string> python_api, std::string doc_anchor, std::string cli_only_reason = {}) {
  CommandSpec c;
  c.name = std::move(name);
  c.summary = std::move(summary);
  std::istringstream ps(positionals);
  for (std::string p; ps >> p;) c.positionals.push_back(p);
  std::istringstream os(options);
  for (std::string o; os >> o;) {
    OptionSpec spec;
    spec.name = o;
    c.options.push_back(spec);
  }
  c.status = CommandStatus::legacy;
  c.python_api = std::move(python_api);
  c.doc_anchor = std::move(doc_anchor);
  c.cli_only_reason = std::move(cli_only_reason);
  return c;
}

CommandSpec stable(std::string name, std::string summary, std::string positionals,
                   std::vector<std::string> python_api, std::string doc_anchor) {
  CommandSpec c = legacy(std::move(name), std::move(summary), std::move(positionals), "", std::move(python_api),
                         std::move(doc_anchor));
  c.status = CommandStatus::stable;
  return c;
}

std::vector<CommandSpec> build_specs() {
  std::vector<CommandSpec> v;
  {
    CommandSpec c;
    c.name = "info";
    c.summary = "system summary: atoms, basis, orbitals, EDF";
    c.positionals = {"<file>"};
    c.options = {opt_json(), opt_envelope(),
                 flag("--with-coef", "with_coef", "include the GTF coefficient matrix in the JSON output")};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "openmtf.load"};
    c.doc_anchor = "wavefunction-information";
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "orthonorm";
    c.summary = "largest deviation of C S C^T from the identity over the orbitals in the file";
    c.positionals = {"<file>"};
    c.options = {opt_json(), opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run"};
    c.doc_anchor = "wavefunction-information";
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "point";
    c.summary = "electron density (alpha, beta, spin; gradient, Hessian) and orbital values at points";
    c.positionals = {"<file>"};
    c.options = {opt_xyz(),
                 opt_points_file(),
                 opt_unit(),
                 choices(value("--deriv", OptionKind::integer, "2", "deriv", "derivative order of the density"),
                         {"0", "1", "2"}),
                 one_based(value("--orbitals", OptionKind::int_list, "", "orbitals", "orbitals to evaluate, i,j,...")),
                 opt_nthreads(),
                 opt_json(),
                 opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "Wavefunction.density", "Wavefunction.orbitals"};
    c.doc_anchor = "density-and-orbitals-at-points";
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "func";
    c.summary = "a standard real-space function at points";
    c.positionals = {"<file>"};
    c.options = {opt_func(),      opt_xyz(),  opt_points_file(),
                 opt_unit(),      opt_orbital(), opt_edr_d(),
                 opt_ref(), opt_user(), opt_user_par(),
                 choices(value("--esp-code", OptionKind::enumeration, "libreta", "esp_code",
                               "ESP code of function 12: libreta (main functions 3-5) or old (main function 1)"),
                         {"libreta", "old"}),
                 opt_nthreads(),  opt_json(), opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "Wavefunction.func"};
    c.doc_anchor = "real-space-functions-at-points";
    v.push_back(c);
  }
  {
    CommandSpec c = stable("point-report", "all properties at a point or nucleus (main function 1 screen format)",
                           "<file>", {"Wavefunction.point_report"}, "point-report");
    c.options = {flag("--alie-decomp", "alie_decomp", "also print the per-orbital ALIE decomposition"),
                 value("--atom", OptionKind::integer, "0", "atom", "nucleus index (1-based)"),
                 value("--func", OptionKind::integer, "1", "func", "function whose gradient/Hessian block is printed"),
                 opt_user(), opt_user_par(),
                 one_based(value("--orbital", OptionKind::integer, "", "orbital", "orbital of functions 4 and 44")),
                 opt_unit(), with_arity(opt_xyz(), 3), opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "integrate";
    c.summary = "whole-space integration of a real-space function on the Becke grid";
    c.positionals = {"<file>"};
    c.options = {opt_func(),
                 value("--radpot", OptionKind::integer, "75", "radpot", "radial points per atom"),
                 value("--sphpot", OptionKind::integer, "434", "sphpot", "angular (Lebedev) points per atom"),
                 with_unit(value("--radcut", OptionKind::real, "10", "radcut", "radial cutoff"), "bohr"),
                 flag("--per-atom", "", "accepted for compatibility; atomic contributions are always printed",
                      "no-op; atomic contributions are always returned"),
                 opt_orbital(),
                 opt_edr_d(),
                 opt_ref(), opt_user(), opt_user_par(),
                 opt_nthreads(),
                 opt_json(),
                 opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "Wavefunction.integrate"};
    c.doc_anchor = "whole-space-integration";
    v.push_back(c);
  }
  {
    CommandSpec c = stable("intgrid", "write the Becke integration grid (intpt.txt)", "<file>",
                           {"openmtf.becke_grid"}, "whole-space-integration");
    c.options = {value("--radpot", OptionKind::integer, "75", "radpot", "radial points per atom"),
                 value("--sphpot", OptionKind::integer, "434", "sphpot", "angular points per shell"),
                 with_unit(value("--radcut", OptionKind::real, "10", "radcut", "radial cutoff"), "bohr"),
                 value("--out", OptionKind::string, "", "out", "output file (default stdout)"), opt_nthreads(),
                 opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("line", "function values along a line", "<file>", {"Wavefunction.line"},
                           "lines-planes-grids");
    c.options = {opt_func(), value("--atoms", OptionKind::string, "", "atoms", "two atom indices a,b"),
                 value("--points", OptionKind::string, "", "points", "x1,y1,z1,x2,y2,z2[A]"),
                 with_unit(value("--aug", OptionKind::real, "", "aug", "extension at both ends"), "bohr"),
                 value("--npts", OptionKind::integer, "", "npts", "number of points"),
                 value("--out", OptionKind::string, "", "out", "output line.txt file"), opt_unit(), opt_orbital(),
                 opt_edr_d(), opt_ref(), opt_user(), opt_user_par(), choices(value("--esp-code", OptionKind::enumeration, "libreta", "esp_code",
                                                       "ESP implementation"), {"libreta", "old"}),
                 opt_nthreads(), opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("plane", "function values on a plane", "<file>", {"Wavefunction.plane"},
                           "lines-planes-grids");
    c.options = {opt_func(), value("--atoms", OptionKind::string, "", "atoms", "three atom indices a,b,c"),
                 value("--points", OptionKind::string, "", "points", "P1;P2;P3"),
                 choices(value("--axis", OptionKind::enumeration, "", "axis", "xy, xz or yz"), {"xy", "xz", "yz"}),
                 value("--at", OptionKind::string, "0", "at", "fixed coordinate, optional A suffix"),
                 value("--parallel-atoms", OptionKind::string, "", "parallel_atoms", "atoms defining the fitted plane"),
                 with_unit(value("--distance", OptionKind::real, "0", "distance", "plane offset"), "angstrom"),
                 with_unit(value("--length", OptionKind::real, "0", "length", "square side length"), "angstrom"),
                 with_unit(value("--aug", OptionKind::real, "", "aug", "plane extension"), "bohr"),
                 value("--n", OptionKind::string, "100,100", "n", "n1,n2"),
                 value("--out", OptionKind::string, "", "out", "output plane.txt file"), opt_unit(), opt_orbital(),
                 opt_edr_d(), opt_ref(), opt_user(), opt_user_par(), choices(value("--esp-code", OptionKind::enumeration, "libreta", "esp_code",
                                                       "ESP implementation"), {"libreta", "old"}),
                 opt_nthreads(), opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("grid", "function values on a 3D grid, cube output", "<file>", {"Wavefunction.grid"},
                           "lines-planes-grids");
    c.options = {opt_func(),
                 choices(value("--quality", OptionKind::enumeration, "", "quality", "automatic grid quality"),
                         {"low", "medium", "high"}),
                 value("--counts", OptionKind::string, "", "counts", "nx,ny,nz"),
                 value("--origin", OptionKind::string, "", "origin", "x,y,z"),
                 value("--spacing", OptionKind::string, "", "spacing", "d or dx,dy,dz"),
                 value("--lengths", OptionKind::string, "", "lengths", "periodic box lengths a,b,c"),
                 value("--n", OptionKind::string, "", "n", "nx,ny,nz with --origin"),
                 with_unit(value("--aug", OptionKind::real, "6", "aug", "box extension"), "bohr"),
                 value("--cube", OptionKind::string, "", "cube", "output cube file"),
                 value("--vti", OptionKind::string, "", "vti", "output VTI file"),
                 value("--vasp", OptionKind::string, "", "vasp", "output VASP grid file"),
                 cli_only(flag("--stats", "", "statistics are always printed"), "compatibility flag; output is always printed"),
                 opt_unit(), opt_orbital(), opt_edr_d(), opt_ref(), opt_user(), opt_user_par(),
                 choices(value("--esp-code", OptionKind::enumeration, "libreta", "esp_code", "ESP implementation"),
                         {"libreta", "old"}),
                 opt_nthreads(), opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {  // P8-M4 batch 2
    CommandSpec c;
    c.name = "charge";
    c.summary = "atomic charges (main function 7)";
    c.positionals = {"<file>"};
    c.options = {
        required(choices(value("--method", OptionKind::integer, "", "method", "charge method (main function 7 menu)"),
                         {"1", "2", "5", "6", "7", "8", "9", "10", "11", "12", "13", "15", "16", "-16", "17", "18",
                          "19", "20", "21", "22", "23", "24"})),
        one_based(value("--frag1", OptionKind::index_set, "", "frag1", "fragment whose charge is summed, e.g. 1,3-5")),
        value("--atmrad", OptionKind::string, "", "atmrad",
              "folder of atomic .rad files (Hirshfeld-I 15); default 'atmrad' in the working directory"),
        value("--chg", OptionKind::string, "", "chg", "also write the charges as a .chg file (artifact) of this name"),
        value("--net-charge", OptionKind::real, "", "net_charge",
              "net charge for EEM (17) and QEq/EQEq (24); default: nuclear charges minus electrons"),
        choices(value("--eem-set", OptionKind::integer, "2", "eem_set", "EEM parameter set (17)"), {"1", "2", "3", "4"}),
        choices(value("--qeq-variant", OptionKind::integer, "1", "qeq_variant", "QEq variant (24)"), {"1", "2", "3"}),
        flag("--eqeq", "eqeq", "EQEq instead of QEq (24)"),
        value("--pbc-grid", OptionKind::integer, "1", "pbc_grid",
              "periodic Hirshfeld/CM5: 1 = evenly distributed grid (the original's default)"),
        with_unit(value("--pbc-spacing", OptionKind::real, "0.2", "pbc_spacing", "periodic grid spacing"), "bohr"),
        one_based(value("--atoms", OptionKind::index_set, "", "atoms",
                        "ESP fitting (12/13): atoms used to generate fitting points; default all")),
        choices(value("--esp-type", OptionKind::integer, "1", "esp_type", "ESP fitting: 1 = nuclear + electronic ESP, 2 = electronic only"),
                {"1", "2"}),
        choices(value("--fit-radii", OptionKind::integer, "1", "fit_radii", "ESP fitting radii set"), {"1", "2"}),
        value("--mk-density", OptionKind::real, "0", "mk_density", "MK point density; 0 = method default"),
        value("--mk-layers", OptionKind::string, "", "mk_layers", "MK layer scale factors a,b,...; default method"),
        value("--chelpg-spacing", OptionKind::real, "0", "chelpg_spacing", "CHELPG grid spacing; 0 = method default"),
        value("--chelpg-extension", OptionKind::real, "0", "chelpg_extension",
              "CHELPG box extension; 0 = method default"),
        flag("--resp-one-stage", "resp_one_stage", "RESP: one-stage fit instead of the standard two stages"),
        choices(value("--resp-grid", OptionKind::integer, "1", "resp_grid", "RESP fitting points: 1 = MK, 2 = CHELPG"),
                {"1", "2"}),
        choices(value("--resp-eqv", OptionKind::integer, "2", "resp_eqv",
                      "RESP equivalence: 0 none, 2 H in each =CH2, -CH2-, CH3; --resp-eqv-file gives custom groups"),
                {"0", "2"}),
        value("--resp-eqv-file", OptionKind::string, "", "resp_eqv_file",
              "RESP equivalence groups, one per line (1,3-5)"),
        value("--resp-chgcons-file", OptionKind::string, "", "resp_chgcons_file",
              "RESP charge constraints, 'atoms value' per line"),
        value("--cmbis-grid", OptionKind::integer, "0", "cmbis_grid", "MBIS grid menu value (-3..3)"),
        value("--cmbis-constraint", OptionKind::integer, "0", "cmbis_constraint", "MBIS multipole constraint menu value"),
        flag("--cmbis-dblint", "cmbis_dblint", "MBIS: proceed to double numerical integration"),
        value("--cmbis-plot", OptionKind::string, "", "cmbis_plot", "cMBIS density plot input (fort.80 content)"),
        flag("--cmbis-mpl", "cmbis_mpl", "MBIS: write atomic multipoles <name>.mbis_mpl etc. (artifacts)"),
        cli_only(value("--out", OptionKind::string, "", "", "also write the text report to this file (methods with a "
                                                            "population report)"),
                 "the text report is the envelope's 'report'"),
        opt_nthreads(),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "Wavefunction.charges", "Wavefunction.cmbis", "Wavefunction.esp_fit",
                    "Wavefunction.resp"};
    c.doc_anchor = "atomic-charges";
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "orbcomp";
    c.summary = "orbital composition (main function 8)";
    c.positionals = {"<file>"};
    c.options = {
        required(choices(value("--method", OptionKind::integer, "", "method",
                               "composition method (main function 8 menu); 100 = LOBA"),
                         {"1", "2", "3", "4", "5", "6", "8", "9", "10", "100"})),
        one_based(value("--orbitals", OptionKind::int_list, "", "orbitals", "orbitals i,j,...; default all")),
        value("--loba-threshold", OptionKind::real, "50", "loba_threshold", "LOBA occupancy threshold in percent"),
        flag("--mloba", "mloba", "mLOBA instead of LOBA"),
        one_based(value("--frag1", OptionKind::index_set, "", "frag1", "fragment 1, e.g. 1,3-5")),
        one_based(value("--frag2", OptionKind::index_set, "", "frag2", "fragment 2 (methods 4/5)")),
        value("--atmrad", OptionKind::string, "", "atmrad",
              "folder of atomic .rad files (Hirshfeld-I 10); default 'atmrad' in the working directory"),
        opt_nthreads(),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "Wavefunction.orbcomp", "Wavefunction.loba"};
    c.doc_anchor = "orbital-composition";
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "chgint";
    c.summary = "electrostatic interaction of two fragments from a .chg file";
    c.positionals = {"<chg-file>"};
    c.options = {required(one_based(value("--frag1", OptionKind::index_set, "", "frag1", "fragment 1, e.g. 1,3-5"))),
                 required(one_based(value("--frag2", OptionKind::index_set, "", "frag2", "fragment 2"))),
                 opt_json(),
                 opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "openmtf.chg_interaction"};
    c.doc_anchor = "atomic-charges";
    v.push_back(c);
  }
  {
    CommandSpec c = stable("aom", "atomic overlap matrices (AOM.txt)", "<file>", {"Wavefunction.aom"},
                           "bond-orders-and-atomic-overlap-matrices");
    c.options = {value("--out", OptionKind::string, "", "out", "output AOM file"), opt_nthreads(),
                 with_unit(value("--pbc-spacing", OptionKind::real, "0.0", "pbc_spacing", "periodic grid spacing"), "bohr"),
                 opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "bondorder";
    c.summary = "bond orders (main function 9)";
    c.positionals = {"<file>"};
    c.options = {
        required(choices(value("--method", OptionKind::integer, "", "method", "bond-order method (main function 9 menu)"),
                         {"1", "2", "3", "4", "5", "6", "7", "8", "10", "11", "20"})),
        one_based(value("--atoms", OptionKind::index_set, "", "atoms",
                        "atoms: ring/sequence for 2 and 11, the pair for 5/6 and BOD modes 1/2, IBSI atoms for 10")),
        one_based(value("--orbital", OptionKind::integer, "", "orbital",
                        "method 5: decompose only this orbital; default all occupied")),
        choices(value("--bod-mode", OptionKind::integer, "1", "bod_mode", "BOD/NAdO (20) mode"), {"1", "2", "3", "4"}),
        value("--bod-file", OptionKind::string, "", "bod_file",
              "BOD/NAdO (20) input: AOM.txt / BOM.txt / FOM.txt; default by mode in the working directory"),
        choices(value("--bod-energy", OptionKind::integer, "0", "bod_energy",
                      "BOD/NAdO (20) energies: 0 zero, 1 from orbitals, 2 from --bod-fock"), {"0", "1", "2"}),
        value("--bod-fock", OptionKind::string, "", "bod_fock", "BOD/NAdO (20) Fock matrix file for --bod-energy 2"),
        value("--bod-out", OptionKind::string, "NAdOs.mwfn", "bod_out", "BOD/NAdO (20) exported wavefunction file"),
        choices(value("--ibsi-grid", OptionKind::integer, "2", "ibsi_grid", "IBSI (10) integration grid"),
                {"1", "2", "3", "4", "5"}),
        value("--ibsi-igm", OptionKind::integer, "0", "ibsi_igm", "IBSI (10) IGM type: 1, 2 or -1; 0 = default"),
        choices(value("--mcbo-type", OptionKind::integer, "0", "mcbo_type",
                      "multicenter bond order (2): 0 ordered, 1 forward/reverse average, 2 all permutations"),
                {"0", "1", "2"}),
        one_based(value("--frag1", OptionKind::index_set, "", "frag1", "fragment 1, e.g. 1,3-5")),
        one_based(value("--frag2", OptionKind::index_set, "", "frag2", "fragment 2")),
        with_unit(value("--pbc-spacing", OptionKind::real, "", "pbc_spacing",
                        "periodic grid spacing of fuzzy bond orders (7/8); default method"), "bohr"),
        cli_only(value("--out", OptionKind::string, "", "", "methods 7/8: also write the bond-order matrix file"),
                 "the matrix is in the envelope's 'result'"),
        opt_nthreads(),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "Wavefunction.bond_order", "Wavefunction.multicenter_bond_order",
                    "Wavefunction.ibsi", "Wavefunction.bod_nado"};
    c.doc_anchor = "bond-orders-and-atomic-overlap-matrices";
    v.push_back(c);
  }
  {
    CommandSpec c = stable("nbo", "read an NBO output (NAO, NBO data)", "<nbo-output>",
                           {"openmtf.read_nbo_output", "openmtf.NaoInfo"}, "nbo-output");
    c.options = {opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("excitation", "read and analyze excited-state information from Gaussian/ORCA/GAMESS/Firefly/BDF/plain text",
                           "<output-file>", {"openmtf.read_excitations", "openmtf.analyze_excitation"},
                           "excitation-output");
    c.options = {flag("--details", "details", "also print every MO pair and coefficient"),
                  value("--wfn", OptionKind::string, "", "wfn",
                        "companion restricted, ROHF or unrestricted wavefunction for excitation analysis"),
                 one_based(value("--state", OptionKind::integer, "1", "state", "excited-state index")),
                  flag("--tdm", "tdm", "generate the transition density matrix (not defined for spin-flip states)"),
                  flag("--nto", "nto", "generate natural transition orbitals (not defined for spin-flip states)"),
                 choices(value("--tdm-type", OptionKind::integer, "1", "tdm_type",
                               "transition density type: 1 electric, 2 velocity"), {"1", "2"}),
                 value("--tdm-out", OptionKind::string, "tdmat.txt", "tdm_out", "transition density matrix output file"),
                 value("--nto-out", OptionKind::string, "NTO.mwfn", "nto_out", "NTO orbital output file"),
                 flag("--delta-r", "delta_r", "calculate the Delta_r charge-transfer length"),
                 value("--delta-r-out", OptionKind::string, "delta_r.txt", "delta_r_out", "Delta_r output file"),
                 flag("--dipole-decomp", "dipole_decomp", "decompose the transition dipole moment"),
                 choices(value("--dipole-type", OptionKind::enumeration, "electric", "dipole_type",
                               "moment of --dipole-decomp and --state-dipoles"), {"electric", "magnetic"}),
                 one_based(value("--state2", OptionKind::integer, "", "state2",
                                 "decompose the moment between --state and this excited state")),
                 flag("--atom-dipole-matrix", "atom_dipole_matrix", "also write AAtrdipX/Y/Z.txt and AAtrdip.txt"),
                 flag("--state-dipoles", "state_dipoles", "(transition) dipole moments of and between all states"),
                 flag("--ground-only", "ground_only", "--state-dipoles: only between ground and excited states"),
                 flag("--natural-orbitals", "natural_orbitals", "natural orbitals of the excited state (NO_000N.mwfn)"),
                 value("--no-threshold", OptionKind::real, "0.01", "no_threshold",
                       "--natural-orbitals: ignore smaller coefficients in the cross terms"),
                 choices(value("--g-factor", OptionKind::enumeration, "", "g_factor",
                               "dissymmetry factors from the transition moments of the file"), {"ecd", "cpl"}),
                 value("--transdip-out", OptionKind::string, "transdip.txt", "transdip_out", "orbital-pair dipole output file"),
                 value("--trdip-out", OptionKind::string, "trdipcontri.txt", "trdip_out", "basis/atom dipole output file"),
                 flag("--ifct", "ifct", "interfragment charge-transfer analysis"),
                 value("--ifct-out", OptionKind::string, "IFCT.txt", "ifct_out", "IFCT report output file"),
                 flag("--cts", "cts", "charge-transfer spectrum for all excited states"),
                 flag("--transcharge", "transcharge", "Mulliken atomic transition charges"),
                 flag("--major-transitions", "major_transitions", "list major MO transitions in all excited states"),
                 value("--major-threshold", OptionKind::real, "5", "major_threshold",
                       "minimum MO-pair contribution in percent"),
                 value("--major-out", OptionKind::string, "", "major_out",
                       "major MO transition output file; default <input>_exc.txt"),
                 flag("--lambda", "lambda_index", "calculate the lambda charge-transfer index"),
                 value("--lambda-out", OptionKind::string, "lambda.txt", "lambda_out", "lambda output file"),
                 value("--lambda-threshold", OptionKind::real, "0", "lambda_threshold",
                       "minimum orbital-pair contribution to print"),
                 flag("--ghost-hunter", "ghost_hunter", "calculate the ghost-hunter index from hole/electron grids"),
                 value("--ghost-grid-quality", OptionKind::integer, "1", "ghost_grid_quality",
                       "grid quality for ghost-hunter: 1-3"),
                 value("--ghost-aug3d", OptionKind::real, "6", "ghost_aug3d", "grid extension in Bohr"),
                 value("--ghost-cross-threshold", OptionKind::real, "0.01", "ghost_cross_threshold",
                       "ignore smaller coefficients in hole/electron cross terms"),
                 value("--ghost-nthreads", OptionKind::integer, "1", "ghost_nthreads",
                       "threads for ghost-hunter grid evaluation"),
                 flag("--ghost-cubes", "ghost_cubes", "write hole.cub, electron.cub and transdens.cub"),
                 value("--ghost-out", OptionKind::string, "ghost_hunter.txt", "ghost_out",
                       "ghost-hunter report output file"),
                 flag("--hole-electron", "hole_electron",
                      "hole-electron analysis on the grid of the --ghost-grid-quality, --ghost-aug3d, "
                      "--ghost-cross-threshold and --ghost-nthreads options"),
                 value("--he-cubes", OptionKind::string, "", "he_cubes",
                       "--hole-electron: comma-separated grids to write as cube files, or all"),
                 flag("--he-magnetic", "he_magnetic", "--hole-electron: also the transition magnetic dipole density"),
                 flag("--he-coulomb", "he_coulomb", "--hole-electron: hole-electron Coulomb attraction energy"),
                 value("--he-out", OptionKind::string, "hole_electron.txt", "he_out",
                       "hole-electron report output file"),
                 flag("--he-mo", "he_mo", "orbital contributions to hole and electron"),
                 flag("--he-basis", "he_basis", "basis-function contributions to hole and electron"),
                 choices(value("--he-atoms", OptionKind::enumeration, "", "he_atoms",
                               "atom and --frag contributions to hole and electron by this partition"),
                         {"mulliken", "hirshfeld"}),
                 value("--he-threshold", OptionKind::real, "0.5", "he_threshold",
                       "--he-mo and --he-basis: smallest contribution to list, in percent"),
                 repeatable(value("--set-coeff", OptionKind::string, "", "set_coeff",
                                  "set coefficients of --state before the analyses, e.g. '12->46=0.1', '8A-9A->*=0'")),
                 value("--pairs", OptionKind::real, "", "pairs",
                       "list the MO pairs of --state with at least this absolute coefficient"),
                 value("--export-state", OptionKind::string, "", "export_state",
                       "write --state to this plain-text excitation file"),
                 choices(value("--tdm-symmetrize", OptionKind::enumeration, "none", "tdm_symmetrize",
                               "symmetrize the matrix of --tdm and --transition-matrix"), {"none", "mean", "sqrt2"}),
                 value("--transition-matrix", OptionKind::integer, "", "transition_matrix",
                       "atom or --frag transition matrix (tmat.txt); 1-4: contraction of the transition density matrix"),
                 choices(value("--tm-spin", OptionKind::enumeration, "total", "tm_spin",
                               "--transition-matrix: spin of the transition density matrix"), {"total", "alpha", "beta"}),
                 flag("--tm-hydrogens", "tm_hydrogens", "--transition-matrix: include hydrogens"),
                 flag("--tm-normalize", "tm_normalize", "--transition-matrix: divide by the sum of all elements"),
                 flag("--ct", "ct", "charge transfer from a density difference; the input is a grid data file"),
                 flag("--ct-cubes", "ct_cubes", "--ct: write Cpos.cub and Cneg.cub"),
                 flag("--density-polarization", "density_polarization",
                      "calculate electron density polarization from external point charges"),
                 repeatable(value("--charge", OptionKind::string, "", "charge",
                                  "point charge x,y,z,q; x/y/z in Angstrom, q in e")),
                 value("--polar-spacing", OptionKind::real, "0.2", "polar_spacing",
                       "density-polarization grid spacing in Bohr"),
                 value("--polar-aug3d", OptionKind::real, "6", "polar_aug3d",
                       "density-polarization grid extension in Bohr"),
                 value("--polar-state", OptionKind::integer, "1", "polar_state",
                       "excited state for the transition-density cube"),
                 value("--polar-nthreads", OptionKind::integer, "1", "polar_nthreads",
                       "threads for density-polarization grid evaluation"),
                 flag("--polar-cubes", "polar_cubes", "write denspolar.cub, transdens.cub and extpot.cub"),
                 value("--polar-out", OptionKind::string, "density_polarization.txt", "polar_out",
                       "density-polarization report output file"),
                 repeatable(one_based(value("--frag", OptionKind::index_set, "", "frag",
                                            "atoms of one fragment for IFCT/CTS/--he-atoms/--transition-matrix"))),
                 opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("spectrum", "read and broaden IR/Raman/UV-Vis/ECD/VCD/ROA/NMR spectra", "<spectrum-file>",
                           {"openmtf.read_spectrum", "openmtf.analyze_spectrum"}, "spectra");
    c.options = {required(choices(value("--type", OptionKind::enumeration, "", "type", "spectrum type"),
                                   {"ir", "raman", "uv-vis", "ecd", "vcd", "roa", "nmr"})),
                 choices(value("--broadening", OptionKind::enumeration, "", "broadening", "broadening function"),
                         {"lorentzian", "gaussian", "pseudo-voigt"}),
                 value("--fwhm", OptionKind::real, "", "fwhm", "override FWHM of all transitions"),
                 value("--gaussian-weight", OptionKind::real, "0.5", "gaussian_weight",
                       "Gaussian weight for pseudo-Voigt broadening"),
                 value("--scale", OptionKind::real, "", "scale", "curve scale ratio"),
                 value("--shift", OptionKind::real, "0", "shift", "shift of the X axis"),
                 value("--points", OptionKind::integer, "3000", "points", "number of curve points"),
                 value("--xlow", OptionKind::real, "", "xlow", "lower X limit (with --xhigh)"),
                 value("--xhigh", OptionKind::real, "", "xhigh", "upper X limit (with --xlow)"),
                 choices(value("--unit", OptionKind::enumeration, "", "unit", "output X unit"),
                          {"cm-1", "ev", "nm", "1000cm-1", "ppm"}),
                  choices(value("--uv-direction", OptionKind::integer, "0", "uv_direction",
                                 "directional UV-Vis: 0 total, 1 X, 2 Y, 3 Z, 4 XY, 5 XZ, 6 YZ, 7 vector"),
                          {"0", "1", "2", "3", "4", "5", "6", "7"}),
                  value("--uv-vector", OptionKind::string, "1,0,0", "uv_vector",
                        "direction vector for --uv-direction 7"),
                  flag("--contributions", "contributions", "write individual transition contributions"),
                   value("--contribution-threshold", OptionKind::real, "0", "contribution_threshold",
                         "only export contributions from transitions with at least this absolute strength; 0 = all"),
                  value("--contribution-out", OptionKind::string, "spectrum_contributions.txt", "contribution_out",
                        "individual-contribution output file"),
                  value("--element", OptionKind::string, "", "element", "NMR element to plot; empty = automatic"),
                  choices(value("--shift-mode", OptionKind::enumeration, "shielding", "shift_mode",
                                 "NMR X data: shielding, reference chemical shift or linear scaling"),
                          {"shielding", "reference", "scaling"}),
                  value("--reference", OptionKind::real, "0", "reference", "NMR reference shielding in ppm"),
                  value("--slope", OptionKind::real, "1", "slope", "NMR scaling slope"),
                  value("--intercept", OptionKind::real, "0", "intercept", "NMR scaling intercept in ppm"),
                  value("--degeneracy", OptionKind::real, "0.05", "degeneracy", "NMR degeneracy tolerance in ppm"),
                  value("--weight", OptionKind::real, "1", "weight", "weight of the primary spectrum in a mixture"),
                  repeatable(value("--mix", OptionKind::string, "", "mix",
                                    "additional spectrum in a mixture, as path=weight")),
                  flag("--no-normalize-mix", "no_normalize_mix", "do not normalize mixture weights to sum to one"),
                  value("--curve-all-out", OptionKind::string, "curveall.txt", "curve_all_out",
                        "all individual mixture curves output file"),
                 choices(value("--rotatory-form", OptionKind::enumeration, "velocity", "rotatory_form",
                               "ECD rotatory-strength representation"), {"length", "velocity"}),
                 choices(value("--roa-type", OptionKind::integer, "2", "roa_type", "ROA type 1..6"),
                         {"1", "2", "3", "4", "5", "6"}),
                 value("--incident-frequency", OptionKind::integer, "1", "incident_frequency",
                       "incident-frequency index for pre-resonance Raman/ROA"),
                 value("--curve-out", OptionKind::string, "spectrum_curve.txt", "curve_out", "curve output file"),
                 value("--line-out", OptionKind::string, "spectrum_line.txt", "line_out", "discrete-line output file"),
                 value("--transition-out", OptionKind::string, "transinfo.txt", "transition_out",
                       "transition-data output file"),
                 opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    auto xyz = [](std::string name, std::string python, std::string help) {
      return with_arity(with_unit(value(std::move(name), OptionKind::vec3, "", std::move(python), std::move(help)), "bohr"), 3);
    };
    auto sets = [](std::string name, std::string python, std::string help) {
      return repeatable(one_based(value(std::move(name), OptionKind::index_set, "", std::move(python), std::move(help))));
    };
    CommandSpec c = stable("dos", "density of states, COHP, local DOS and photoelectron spectrum (main function 10)", "<file>",
                           {"openmtf.analyze_dos"}, "density-of-states");
    c.options = {choices(value("--type", OptionKind::enumeration, "dos", "type", "what to compute"), {"dos", "cohp", "ldos", "ldos-line", "pes"}),
                 choices(value("--unit", OptionKind::enumeration, "", "unit", "energy unit (default a.u.; eV for periodic systems and COHP)"), {"au", "ev"}),
                 choices(value("--spin", OptionKind::enumeration, "", "spin", "orbitals of an unrestricted wavefunction (default alpha)"), {"alpha", "beta", "both"}),
                 choices(value("--broadening", OptionKind::enumeration, "gaussian", "broadening", "broadening function"), {"lorentzian", "gaussian", "pseudo-voigt"}),
                 value("--gaussian-weight", OptionKind::real, "0.5", "gaussian_weight", "Gaussian weight for pseudo-Voigt broadening"),
                 value("--fwhm", OptionKind::real, "", "fwhm", "FWHM of all levels"),
                 value("--scale", OptionKind::real, "", "scale", "curve scale ratio"),
                 value("--shift", OptionKind::string, "0", "shift", "shift of the energies, or homo: minus the HOMO energy"),
                 value("--xlow", OptionKind::real, "", "xlow", "lower energy limit"),
                 value("--xhigh", OptionKind::real, "", "xhigh", "upper energy limit"),
                 value("--points", OptionKind::integer, "3000", "points", "number of curve points"),
                 choices(value("--method", OptionKind::enumeration, "", "method", "orbital composition for PDOS (default mulliken; scpa for periodic systems)"),
                         {"mulliken", "scpa", "hirshfeld", "becke"}),
                 sets("--frag", "frag", "atoms of one fragment"), sets("--frag-basis", "frag_basis", "basis functions of one fragment"),
                 sets("--frag-mo", "frag_mo", "orbitals of one MO-PDOS set"),
                 flag("--no-opdos", "no_opdos", "no OPDOS between fragments 1 and 2"),
                 flag("--opdos-nearest", "opdos_nearest", "OPDOS between nearest atoms"),
                 value("--degeneracy", OptionKind::real, "", "degeneracy", "line heights show the degeneracy, threshold in eV"),
                 repeatable(value("--set", OptionKind::string, "", "set", "energy|occ|strength|fwhm:INDICES:VALUE for some levels")),
                 value("--fock-file", OptionKind::string, "", "fock_file", "COHP: read the Fock/KS matrix from this file"),
                 flag("--lowdin", "lowdin", "COHP: use the Lowdin orthonormal basis"),
                 xyz("--point", "point", "point of the local DOS"), xyz("--from", "line_from", "start of the line (ldos-line)"),
                 xyz("--to", "line_to", "end of the line (ldos-line)"),
                 value("--line-points", OptionKind::integer, "200", "line_points", "points along the line (ldos-line)"),
                 flag("--levels", "levels", "list the levels and write them to a file that can be read back"),
                 value("--curve-out", OptionKind::string, "", "curve_out", "curve output file"),
                 value("--line-out", OptionKind::string, "", "line_out", "discrete-line output file"),
                 value("--levels-out", OptionKind::string, "", "levels_out", "level output file (with --levels)"),
                 opt_nthreads(), opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    const auto real = OptionKind::real, integer = OptionKind::integer, text = OptionKind::string;
    CommandSpec c = stable("polar", "(hyper)polarizabilities: Gaussian output, sum over states, vectors, densities (main function 24)", "<file>",
                           {"openmtf.analyze_polar"}, "hyperpolarizability");
    c.options = {
        choices(value("--type", OptionKind::enumeration, "parse", "type", "what to do"), {"parse", "sos", "vectors", "density", "inputs"}),
        choices(value("--order", OptionKind::enumeration, "alpha", "order", "quantity (delta: sos only)"), {"alpha", "beta", "gamma", "delta"}),
        choices(value("--task", integer, "1", "task", "parse: kind of the Gaussian task (options 1-7 of the original)"), {"1", "2", "3", "4", "5", "6", "7"}),
        choices(value("--unit", OptionKind::enumeration, "au", "unit", "parse: unit of the report"), {"au", "si", "esu"}),
        one_based(value("--frequency", integer, "", "frequency", "parse: index of the frequency of a frequency-dependent task")),
        flag("--shg", "shg", "parse: beta(-2w;w,w) or gamma(-2w;w,w,0) at this frequency"),
        value("--hrs-angle", real, "", "hrs_angle", "parse: HRS intensity for 360 angles from this one (degree)"),
        flag("--tensors", "tensors", "parse: write alpha.txt, beta.txt, gamma.txt (a.u.)"),
        value("--freq", text, "", "freq", "sos: external frequencies, a.u. or \"532,-532 nm\" (default static)"),
        value("--states", integer, "", "states", "sos: number of states (default all)"),
        flag("--scan-states", "scan_states", "sos: variation with the number of states"),
        value("--states-step", integer, "1", "states_step", "sos: step of --scan-states for gamma"),
        value("--scan-freq", text, "", "scan_freq", "sos, alpha: from,to,step in a.u."),
        value("--freq-file", text, "", "freq_file", "sos, beta/gamma: file with 2/3 frequencies per line"),
        value("--scan-w1", text, "", "scan_w1", "sos, beta: begin,end,steps of w1"),
        value("--scan-w2", text, "", "scan_w2", "sos, beta: begin,end,steps of w2"),
        value("--levels", text, "", "levels", "sos: two-level (2 or 1-10) or three-level (1,4) model of beta"),
        value("--structure", text, "", "structure", "vectors: structure file that sets the sphere radius"),
        with_unit(value("--sphere-radius", real, "", "sphere_radius", "vectors: sphere radius (default 2, or from --structure)"), "angstrom"),
        value("--sphere-points", integer, "600", "sphere_points", "vectors: points on the sphere"),
        value("--arrow-scale", real, "0.015", "arrow_scale", "vectors: length scale of the arrows on the sphere"),
        value("--arrow-radius", real, "0.025", "arrow_radius", "vectors: radius of the arrows on the sphere"),
        value("--vector-scale", real, "0.05", "vector_scale", "vectors: length scale of the vector representation"),
        value("--vector-radius", real, "0.15", "vector_radius", "vectors: arrow radius of the vector representation"),
        flag("--no-color", "no_color", "vectors: do not colour the arrows by length"),
        value("--longest", real, "", "longest", "vectors: length of the longest arrow"),
        choices(value("--direction", OptionKind::enumeration, "z", "direction", "density/inputs: direction of the field"), {"x", "y", "z"}),
        value("--wfx-dir", text, ".", "wfx_dir", "density: folder with X-1.wfx, X+1.wfx, ..."),
        flag("--contribution", "contribution", "density: spatial contribution (times minus the coordinate)"),
        value("--grid-quality", integer, "1", "grid_quality", "density: grid quality 1-3 (setgrid)"),
        value("--grid-n", OptionKind::int_list, "", "grid_n", "density: nx,ny,nz"),
        with_unit(value("--grid-spacing", real, "", "grid_spacing", "density: grid spacing"), "bohr"),
        value("--cube-out", text, "polar_density.cub", "cube_out", "density: cube file"),
        value("--charge", integer, "", "charge", "inputs: net charge (default from the wavefunction, or 0)"),
        value("--multiplicity", integer, "", "multiplicity", "inputs: spin multiplicity (default from the wavefunction, or 1)"),
        opt_nthreads(), opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {  // P8-M4 batch 3
    CommandSpec c;
    c.name = "weak";
    c.summary = "NCI, IRI, DORI and related analyses (main function 20)";
    c.positionals = {"<file>"};
    c.options = {
        required(choices(value("--option", OptionKind::integer, "", "option",
                               "main function 20 option: 1 NCI, 2 NCI with promolecular density, 4 IRI, 5 DORI"),
                         {"1", "2", "4", "5"})),
        value("--grid-quality", OptionKind::integer, "1", "grid_quality", "grid quality 1-3 (setgrid)"),
        flag("--scatter", "scatter", "write the scatter data output.txt (post-processing 2)"),
        flag("--cubes", "cubes", "write func1.cub and func2.cub (post-processing 3)"),
        value("--set-within", OptionKind::string, "", "set_within",
              "low,high,value: set function 2 to value where function 1 is in [low,high] (post-processing -2)"),
        value("--set-outside", OptionKind::string, "", "set_outside",
              "low,high,value: set function 2 to value where function 1 is >= high or <= low (post-processing -3)"),
        flag("--restore", "restore", "restore the original function 2 (post-processing -4)"),
        flag("--screen-covalent", "screen_covalent",
             "IRI: set IRI to 100 where sign(lambda2)rho <= -0.1 (post-processing 9)"),
        value("--f2-range", OptionKind::string, "", "f2_range",
              "low,high: points whose function 2 is in [low,high] into output.txt (post-processing 8)"),
        opt_nthreads(),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "Wavefunction.weak"};
    c.doc_anchor = "weak-interactions";
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "igm";
    c.summary = "IGM, mIGM and IGMH analyses (main function 20)";
    c.positionals = {"<file>"};
    c.options = {
        choices(value("--type", OptionKind::integer, "1", "type",
                      "1 IGM, -1 mIGM, 2 IGMH (main function 20 options 10, -10, 11)"),
                {"1", "-1", "2"}),
        required(repeatable(value("--frag", OptionKind::string, "", "frag",
                                  "atoms of one fragment (LIST); 'a' = all atoms (single fragment), 'c' = atoms not "
                                  "in the previous fragments (last fragment)"))),
        value("--sl2r", OptionKind::integer, "0", "sl2r",
              "sign(lambda2)rho from 1 the actual, 2 the promolecular density; 0 = 1 if the file has orbitals"),
        value("--grid-quality", OptionKind::integer, "1", "grid_quality", "grid quality 1-3 (setgrid)"),
        value("--vdwscl", OptionKind::real, "0", "vdwscl", "IGMvdwscl of settings.ini; 0 = no prescreening"),
        value("--screen-intra", OptionKind::string, "", "screen_intra",
              "low,high: dg_intra = 0 where sign(lambda2)rho is outside [low,high] (post-processing 5)"),
        value("--set-dg", OptionKind::string, "", "set_dg",
              "low,high,value: dg = value where sign(lambda2)rho > high or < low (post-processing 7)"),
        value("--set-dginter", OptionKind::string, "", "set_dginter",
              "low,high,value: the same for dg_inter (post-processing 8)"),
        flag("--scatter", "scatter", "write the scatter data output.txt (post-processing 2)"),
        flag("--cubes", "cubes",
             "write sl2r.cub, dg_inter.cub and, without prescreening, dg_intra.cub and dg.cub (post-processing 3)"),
        value("--pairs", OptionKind::string, "", "pairs",
              "i,j: atom-pair contributions between fragments i and j, atmdg.txt and IBSIW.txt (post-processing 6)"),
        value("--pair-grid", OptionKind::integer, "2", "pair_grid", "integration grid of --pairs (1-5)"),
        flag("--pdb", "pdb", "with --pairs: also write atmdg.pdb"),
        opt_nthreads(),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "Wavefunction.igm"};
    c.doc_anchor = "weak-interactions";
    v.push_back(c);
  }
  {
    CommandSpec c = stable("aigm", "averaged IGM over trajectory frames", "<file>", {"openmtf.aigm"},
                           "weak-interactions");
    c.options = {required(value("--type", OptionKind::integer, "", "type", "1 = IGM, -1 = mIGM")),
                 repeatable(value("--frag", OptionKind::string, "", "frag", "fragment indices; c = remaining atoms")),
                 value("--frames", OptionKind::string, "", "frames", "first,last"),
                 value("--grid-quality", OptionKind::integer, "1", "grid_quality", "grid quality 1-3"),
                 value("--vdwscl", OptionKind::real, "2", "vdwscl", "vdW screening scale"),
                 flag("--scatter", "scatter", "write output.txt"), flag("--cubes", "cubes", "write average cubes"),
                 flag("--avgrdg", "avgrdg", "write avgRDG.cub"), flag("--tfi", "tfi", "write thermflu.cub"),
                 flag("--std", "std", "write standard-deviation cubes"), opt_nthreads(), opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("anci", "averaged NCI over trajectory frames", "<file>", {"openmtf.anci"},
                           "weak-interactions");
    c.options = {value("--frames", OptionKind::string, "", "frames", "first,last"),
                 value("--grid-quality", OptionKind::integer, "1", "grid_quality", "grid quality 1-3"),
                 flag("--scatter", "scatter", "write output.txt"), flag("--cubes", "cubes", "write average cubes"),
                 flag("--tfi", "tfi", "write thermflu.cub"), flag("--avgdens", "avgdens", "write avgdens.cub"),
                 opt_nthreads(), opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("vdwpot", "van der Waals potential grid", "<file>", {"Wavefunction.vdw_potential"},
                           "weak-interactions");
    c.options = {one_based(value("--probe", OptionKind::integer, "6", "probe", "probe element index")),
                 value("--grid-quality", OptionKind::integer, "1", "grid_quality", "grid quality 1-3"),
                 flag("--cubes", "cubes", "write repul.cub, disp.cub and vdW.cub"), opt_nthreads(), opt_json(),
                 opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("fuzzy", "fuzzy atomic space analysis (main function 15)", "<file>", {"Wavefunction.fuzzy"},
                           "fuzzy-atomic-space");
    c.options = {required(value("--task", OptionKind::integer, "", "task", "fuzzy task number")),
                 value("--partition", OptionKind::integer, "", "partition", "partition type 1-5"),
                 with_unit(value("--pbc-spacing", OptionKind::real, "", "pbc_spacing", "periodic grid spacing"), "bohr"),
                 value("--fom-mayer", OptionKind::real, "", "fom_mayer", "FOM Mayer threshold"),
                 with_unit(value("--pbc-partition-spacing", OptionKind::real, "", "pbc_partition_spacing",
                                 "periodic partition spacing"), "bohr"),
                 value("--radius", OptionKind::integer, "", "radius", "radius definition"),
                 repeatable(value("--radius-set", OptionKind::string, "", "radius_set", "Z,radius")),
                 value("--becke-iter", OptionKind::integer, "", "becke_iter", "Becke iterations"),
                 value("--aom-grid", OptionKind::integer, "", "aom_grid", "AOM grid kind"),
                 value("--atoms", OptionKind::string, "", "atoms", "atom list"),
                 repeatable(value("--flu-ref", OptionKind::string, "", "flu_ref", "Z1,Z2,value")),
                 value("--func", OptionKind::integer, "1", "func", "real-space function"),
                 opt_user(), opt_user_par(),
                 one_based(value("--orbital", OptionKind::integer, "", "orbital", "orbital index")),
                 value("--frag1", OptionKind::string, "", "frag1", "fragment 1"),
                 value("--frag2", OptionKind::string, "", "frag2", "fragment 2"),
                 repeatable(value("--ring", OptionKind::string, "", "ring", "ring or atom set")),
                 repeatable(value("--set", OptionKind::string, "", "set", "atom set")),
                 value("--orbitals", OptionKind::string, "", "orbitals", "orbital list"),
                 value("--info", OptionKind::integer, "1", "info", "information mode"),
                 repeatable(value("--free", OptionKind::string, "", "free", "Z=path")),
                 flag("--to-file", "to_file", "write task output to file"),
                 value("--atomwfn", OptionKind::string, "", "atomwfn", "atomic wavefunction directory"),
                 value("--atmrad", OptionKind::string, "", "atmrad", "atomic radial density directory"),
                 flag("--all-orbitals", "all_orbitals", "use all orbitals"),
                 flag("--ispecial2", "ispecial2", "special Hirshfeld mode"),
                 value("--radpot", OptionKind::integer, "", "radpot", "radial points"),
                 value("--sphpot", OptionKind::integer, "", "sphpot", "angular points"),
                 with_unit(value("--radcut", OptionKind::real, "", "radcut", "radial cutoff"), "bohr"),
                 flag("--no-auto-grid", "no_auto_grid", "disable automatic grid"),
                 flag("--no-files", "no_files", "do not write files"), opt_nthreads(), opt_json(), opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "topo";
    c.summary = "topology analysis (main function 2)";
    c.positionals = {"<file>"};
    auto act = [](OptionSpec o) { return repeatable(std::move(o)); };
    c.options = {
        act(value("--func", OptionKind::integer, "", "func", "-11: select the real-space function (default 1, rho)")),
        act(one_based(value("--orbital", OptionKind::integer, "", "orbital", "orbital of the next --func"))),
        act_user(), opt_user_par(),
        act(value("--iri-type", OptionKind::integer, "", "iri_type", "next --func 24: 1 IRI, 2 IRI-pi")),
        act(value("--set", OptionKind::string, "", "set",
                  "-1: name=value of a search parameter (maxcyc stepscale gradconv dispconv minicpdis vdwsumcrit "
                  "singularcrit trustrad method range maxpathpt pathstep pathfin nsurfpt nsurfpath surfstep sphrad "
                  "numsearchpt sphcen)")),
        act(flag("--restore-defaults", "restore_defaults", "-1 -> -1: restore the default search parameters")),
        act(one_based(value("--search-atoms", OptionKind::index_set, "", "search_atoms",
                            "-1 -> 10: confine searches 2-5 to these atoms"))),
        act(with_arity(value("--search-frags", OptionKind::string, "", "search_frags",
                             "-1 -> 10: two atom lists L1 L2, search between them"), 2)),
        act(choices(value("--search", OptionKind::integer, "", "search",
                          "2 nuclear positions, 3 midpoints of atom pairs, 4 triangle centers, 5 pyramid centers"),
                    {"2", "3", "4", "5"})),
        act(value("--start", OptionKind::string, "", "start", "1: search from x,y,z (Bohr; ,A = Angstrom)")),
        act(one_based(value("--start-atoms", OptionKind::index_set, "", "start_atoms",
                            "1: search from atom i or the midpoint of i,j"))),
        act(value("--start-file", OptionKind::string, "", "start_file", "1: search from the points (x y z, Bohr) of a file")),
        act(value("--sphere", OptionKind::string, "", "sphere",
                  "6: random points around 'center' (the current sphere center), 'all' atoms or a LIST of atoms")),
        act(value("--paths", OptionKind::integer, "", "paths",
                  "8 bond paths ((3,-1) to (3,-3)); 9 (3,+1) to (3,+3) paths")),
        act(flag("--summary", "summary", "0: summary of the CPs")),
        act(value("--cp-summary", OptionKind::string, "", "cp_summary",
                  "-4 -> 1/-1: CP list, in Angstrom if the value is a, otherwise in Bohr")),
        act(flag("--cps-full", "cps_full", "CP list with full-precision coordinates (index x y z type, Bohr)")),
        act(flag("--cps-txt", "cps_txt", "-4 -> 4: write CPs.txt")),
        act(value("--load-cps", OptionKind::string, "", "load_cps", "-4 -> 5: load CPs from a CPs.txt file")),
        act(value("--add-cp", OptionKind::string, "", "add_cp", "-4 -> 3: add a CP x,y,z,type (Bohr)")),
        act(value("--delete-cps", OptionKind::string, "", "delete_cps",
                  "-4 -> 2: delete CPs, MODE[:ARGS] (-1 all, 1:LIST, 2:lo,hi, 3-6 by type, 7:factor:LIST)")),
        act(value("--cpprop", OptionKind::integer, "", "cpprop",
                  "7: properties of CP N; 0 / -1: all CPs into CPprop.txt (-1 without the electronic ESP)")),
        act(flag("--paths-summary", "paths_summary", "-5 -> 1: summary of the paths")),
        act(value("--path-detail", OptionKind::integer, "", "path_detail", "-5 -> 2: points of path N")),
        act(value("--delete-paths", OptionKind::string, "", "delete_paths", "-5 -> 3: delete the paths LIST; 0 = all")),
        act(flag("--paths-txt", "paths_txt", "-5 -> 4: write paths.txt")),
        act(value("--load-paths", OptionKind::string, "", "load_paths", "-5 -> 5: load paths from a paths.txt file")),
        act(with_arity(value("--retain", OptionKind::string, "", "retain",
                             "-5 -> 8: keep the paths between atom lists L1 and L2; y = also delete their BCPs"), 3)),
        act(flag("--bpcp", "bpcp", "-5 -> 9: write bpcp.txt")),
        act(value("--surfaces", OptionKind::integer, "", "surfaces",
                  "10: interbasin surface of CP N (N > 0 add, N < 0 delete, 0 all)")),
        act(value("--surpath", OptionKind::integer, "", "surpath", "10: write surpath.txt of the surface of CP N")),
        act(one_based(value("--shannon", OptionKind::index_set, "", "shannon",
                            "20: Shannon aromaticity index of these CPs (function 1)"))),
        act(with_arity(value("--curvature", OptionKind::string, "", "curvature",
                             "21: at CP N or point x,y,z[,A], along dir:x,y,z or the normal of plane:LIST"), 2)),
        act(value("--measure", OptionKind::string, "", "measure",
                  "-9: one measurement, e.g. 'a1 c3', 'c6 a2 a5', 'c2 c4 a3 c7'")),
        opt_nthreads(),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.ordered = true;
    c.python_api = {"openmtf.run", "openmtf.Topology", "openmtf.TopoParams"};
    c.doc_anchor = "topology-analysis";
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "basin";
    c.summary = "basin analysis (main function 17)";
    c.positionals = {"<file>"};
    auto act = [](OptionSpec o) { return repeatable(std::move(o)); };
    c.options = {
        act(value("--method", OptionKind::integer, "", "method",
                  "-1 -> 1: 1 on-grid, 2 near-grid, 3 near-grid with boundary refinement (default 3)")),
        act(flag("--minima", "minima", "-1 -> 2: toggle locating minima instead of maxima")),
        act(value("--clus-value", OptionKind::real, "", "clus_value",
                  "-6 -> 1: relative value difference of attractors to cluster (percent; default 0.5)")),
        act(value("--clus-dist", OptionKind::integer, "", "clus_dist",
                  "-6 -> 2: grid distance of attractors to cluster (default 5)")),
        act(value("--lowval", OptionKind::integer, "", "lowval",
                  "attractors with low value: 1 keep, 2 unassign, 3 assign to the nearest significant attractor "
                  "(default 3)")),
        act(one_based(value("--orbital", OptionKind::integer, "", "orbital", "orbital of the next orbital function"))),
        act_user(), opt_user_par(),
        act(value("--grid-mode", OptionKind::integer, "", "grid_mode",
                  "grid of the next --gen: 1-4 quality, 5 spacing, 6 counts, 7 origin/step/counts, 8 center, 11 periodic")),
        act(value("--grid-ext", OptionKind::string, "", "grid_ext",
                  "-10: box extension 1:DIST (Bohr), 2:SCALE (vdW radii), 3:ISO (rho isovalue or menu choice 1-9)")),
        act(value("--spacing", OptionKind::real, "", "spacing", "grid spacing of modes 5, 8, 11 (Bohr)")),
        act(value("--counts", OptionKind::string, "", "counts", "nx,ny,nz of modes 6, 7")),
        act(value("--origin", OptionKind::string, "", "origin", "x,y,z of modes 7, 11 (Bohr)")),
        act(value("--step", OptionKind::string, "", "step", "dx,dy,dz of mode 7 (Bohr)")),
        act(value("--center", OptionKind::string, "", "center",
                  "mode 8 center: x,y,z (Angstrom), aI (atom I) or aI,aJ (midpoint)")),
        act(value("--lengths", OptionKind::string, "", "lengths", "a,b,c box lengths of modes 8, 11 (Bohr)")),
        act(value("--gen", OptionKind::integer, "", "gen", "1: generate basins of real-space function N")),
        act(flag("--regen", "regen", "1 -> 2: regenerate from the grid data in memory")),
        act(flag("--load", "load", "1: load basinana.txt/basinana.cub instead of regenerating")),
        act(one_based(value("--cluster", OptionKind::index_set, "", "cluster", "-6 -> 3: merge these attractors"))),
        act(flag("--info", "info", "-3: attractor list, also sorted by value")),
        act(flag("--info-nosort", "info_nosort", "-3: attractor list")),
        act(value("--measure", OptionKind::string, "", "measure", "-2: one measurement, e.g. 'a1 c3', 'c6 a2 a5', 'd3 a1'")),
        act(choices(value("--attfile", OptionKind::integer, "", "attfile",
                          "-4: write the attractors as 1 attractors.pdb, 2 .pqr, 3 .txt, 4 .gjf"),
                    {"1", "2", "3", "4"})),
        act(value("--cubes", OptionKind::string, "", "cubes",
                  "-5: a basin.cub; LIST[:IGRID] basinNNNN.cub; b:MONO:DI basinsyn/basinfunc.cub; c:LIST:VALUE "
                  "basinsel.cub")),
        act(flag("--export", "export", "-45: write basinana.txt and basinana.cub")),
        act(value("--integrate", OptionKind::string, "", "integrate",
                  "2: integrate function N, 0 the grid data in memory, -1:F.cub an external grid")),
        act(value("--multipoles", OptionKind::string, "", "multipoles",
                  "3: multipoles of basin N[,N...]; -1 all on screen, -2 all into multipole.txt")),
        act(value("--lidi", OptionKind::string, "", "lidi", "4: LI/DI with grid 1 uniform or 2 mixed; :y writes LIDI.txt")),
        act(value("--bom", OptionKind::integer, "", "bom", "5: BOM.txt with grid 1 uniform or 2 mixed")),
        act(value("--aom", OptionKind::integer, "", "aom", "6: AOM.txt with grid 1 uniform or 2 mixed")),
        act(value("--mixed", OptionKind::string, "", "mixed",
                  "7: TYPE:FUNC, 1 mixed grid, 2 exact, 3 approximate boundary refinement")),
        act(value_optional(choices(value("--mixed-multipoles", OptionKind::enumeration, "", "mixed_multipoles",
                                         "8: multipoles with mixed grids; y writes multipole.txt and atom_moment.txt"),
                                   {"y"}))),
        act(value("--extbasin", OptionKind::string, "", "extbasin",
                  "9: populations in basins of basin.cub, A:B[,A:B...] (attractor:basin) or none")),
        act(value("--help-helv", OptionKind::string, "", "help_helv", "10: HELP/HELV of ELF basins LIST[:ELF:RHO]")),
        act(value("--orbcomp", OptionKind::string, "", "orbcomp",
                  "11: orbital composition, menu inputs separated by ';' (-4 writes orbcomp.txt)")),
        act(flag("--elf-labels", "elf_labels", "12: ELF basin labels")),
        act(value("--centers-from", OptionKind::string, "", "centers_from",
                  "option 3 expansion centers from another session's basinana.txt")),
        act(value("--aim-charges", OptionKind::integer, "", "aim_charges",
                  "AIM charges with grid quality N (main function 7 -> 14)")),
        act(flag("--chg", "chg", "right after --aim-charges: write <name>.chg")),
        act(value("--aim-di", OptionKind::integer, "", "aim_di",
                  "AIM delocalization indices with grid quality N (main function 9 -> 12)")),
        opt_nthreads(),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.ordered = true;
    c.python_api = {"openmtf.run", "openmtf.Basins", "openmtf.BasinGridSetup", "openmtf.aim_charges",
                    "openmtf.aim_di"};
    c.doc_anchor = "basin-analysis";
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "surface";
    c.summary = "quantitative molecular surface analysis (main function 12)";
    c.positionals = {"<file>"};
    auto act = [](OptionSpec o) { return repeatable(std::move(o)); };
    c.options = {
        act(one_based(value("--orbital", OptionKind::integer, "", "orbital", "orbital of an orbital function in --surface 2"))),
        act_user(), opt_user_par(),
        act(value("--surface", OptionKind::string, "", "surface",
                  "1: 1:ISO rho, 2:FUNC:ISO function, 5:LIST Hirshfeld, 6:LIST Becke, 10:CUBE:ISO grid data")),
        act(value("--mapped", OptionKind::string, "", "mapped",
                  "2: mapped function N[:ARG] (3:file.chg atomic charges, 5:d EDR, 6:n,start,inc D(r), -1 user-defined)")),
        act(value("--spacing", OptionKind::real, "", "spacing", "3: grid spacing (Bohr)")),
        act(value("--vdw-scale", OptionKind::real, "", "vdw_scale", "4: vdW scale factor")),
        act(value_optional(value("--toggle-elim", OptionKind::real, "", "toggle_elim",
                                 "4 -> 2: toggle the elimination of vertices; switching on takes the merging criterion"))),
        act(value("--nbisec", OptionKind::integer, "", "nbisec", "4: number of bisections")),
        act(flag("--analyze", "analyze", "0: generate the surface and analyze the mapped function")),
        act(flag("--analyze-nomap", "analyze_nomap", "6: generate the surface without the mapped function")),
        act(flag("--surf-cube", "surf_cube", "-2: write surf.cub")),
        act(flag("--extrema-txt", "extrema_txt", "1: write surfanalysis.txt")),
        act(flag("--extrema-pdb", "extrema_pdb", "2: write surfanalysis.pdb")),
        act(value("--discard-min", OptionKind::string, "", "discard_min", "3: discard minima in lo,hi or 'd'")),
        act(value("--discard-max", OptionKind::string, "", "discard_max", "4: discard maxima in lo,hi or 'd'")),
        act(value_optional(value("--vtx-pdb", OptionKind::real, "", "vtx_pdb", "6: write vtx.pdb (scale, default 1)"))),
        act(value_optional(value("--vtx-pdb-conect", OptionKind::real, "", "vtx_pdb_conect",
                                 "66: write vtx.pdb with connections (scale, default 1)"))),
        act(flag("--vtx-txt", "vtx_txt", "7: write vtx.txt")),
        act(flag("--vtx-pqr", "vtx_pqr", "8: write vtx.pqr and extrema.pqr")),
        act(value("--area-range", OptionKind::string, "", "area_range",
                  "9: areas in value ranges, FRAG;lo,hi;n[;unit] (FRAG empty or all = whole surface)")),
        act(value("--dist", OptionKind::string, "", "dist",
                  "10: distances from x,y,z (Angstrom), an atom, g (geometry center) or f (farthest vertices)")),
        act(value_optional(value("--atom-props", OptionKind::string, "", "atom_props",
                                 "11: properties on the surface of every atom; y writes locsurf.pqr"))),
        act(value("--frag-props", OptionKind::string, "", "frag_props",
                  "12: properties on the surface of a fragment LIST[:y] (:y writes locsurf.pqr)")),
        act(flag("--mapfunc-cube", "mapfunc_cube", "13: write mapfunc.cub")),
        act(value("--extreme-area", OptionKind::string, "", "extreme_area",
                  "14: region around extreme type,index bounded by crit, selsurf.pqr")),
        act(flag("--surf-basins", "surf_basins", "15: write surfbasin.pdb")),
        act(flag("--tri-pdb", "tri_pdb", "16: write tri.pdb")),
        act(value("--discard-ext", OptionKind::string, "", "discard_ext", "18: discard extrema T:LIST (1 maxima, 2 minima)")),
        act(value("--merge-ext", OptionKind::string, "", "merge_ext", "19: merge extrema T:LIST (1 maxima, 2 minima)")),
        act(value("--contact-in", OptionKind::string, "", "contact_in", "20 -> 1: inside atoms LIST[:ELEMENT]")),
        act(value("--contact-out", OptionKind::string, "", "contact_out", "20 -> 2: outside atoms LIST[:ELEMENT]")),
        act(value_optional(value("--contacts", OptionKind::string, "", "contacts",
                                 "20 -> 0: contact statistics; files also writes the fingerprint files"))),
        act(flag("--element-contacts", "element_contacts", "20 -> 3: contacts by element")),
        opt_nthreads(),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.ordered = true;
    c.python_api = {"openmtf.run", "openmtf.Surface"};
    c.doc_anchor = "surface-analysis";
    v.push_back(c);
  }
  {
    CommandSpec c;
    c.name = "gridproc";
    c.summary = "process grid data (main function 13)";
    c.positionals = {"<grid-file>"};
    std::vector<std::string> options;
    for (int k = 0; k <= 20; ++k) options.push_back(std::to_string(k));
    c.options = {
        required(choices(value("--option", OptionKind::integer, "", "option", "main function 13 option (one per run)"),
                         options)),
        value("--value", OptionKind::real, "", "value",
              "options 2-4 plane position (Angstrom); 11 constant; 12 isovalue; 13 vdW scale; 14 vdW scale"),
        value("--value2", OptionKind::real, "", "value2",
              "option 12 deviation (percent); 13, 14, 15 value set to the selected points"),
        value("--range", OptionKind::string, "", "range",
              "a,b: options 5-7 coordinate range (Angstrom), 10 and 15 value range, 16 original range, 18 range"),
        value("--range2", OptionKind::string, "", "range2", "a,b: option 16 new range"),
        value("--file2", OptionKind::string, "", "file2", "second grid file of options 11 and 12"),
        value("--calc", OptionKind::integer, "", "calc", "option 11 operation (1-22)"),
        value("--var", OptionKind::string, "X", "var", "option 11 operation 20: X, Y or Z"),
        one_based(value("--atoms", OptionKind::index_set, "", "atoms", "atoms of options 8 (three) and 13")),
        one_based(value("--frag1", OptionKind::index_set, "", "frag1", "option 14 fragment 1")),
        one_based(value("--frag2", OptionKind::index_set, "", "frag2", "option 14 fragment 2")),
        value("--points", OptionKind::string, "", "points",
              "option 9: x1,y1,z1,x2,y2,z2,x3,y3,z3 of three points in the plane (Angstrom)"),
        value("--tol", OptionKind::real, "0", "tol", "options 8, 9: distance tolerance (Angstrom); 0 = recommended"),
        flag("--no-project", "no_project", "options 8, 9: do not project the data to the XY plane"),
        value("--region", OptionKind::integer, "0", "region",
              "option 17 region: 0 all points, 1 rectangle, 2 cylinder, 3 sphere"),
        value("--vrange", OptionKind::string, "", "vrange", "a,b: option 17 value limits"),
        value("--cyl", OptionKind::string, "", "cyl", "option 17 cylinder: x1,y1,z1,x2,y2,z2,radius (Angstrom)"),
        value("--sphere", OptionKind::string, "", "sphere", "option 17 sphere: x,y,z,radius (Angstrom)"),
        value("--dir", OptionKind::string, "Z", "dir", "option 18 direction: X, Y or Z"),
        repeatable(value("--interp", OptionKind::string, "", "interp",
                         "option 18: curve,position (Bohr) to interpolate; curve 1 integral, 2 local, 3 plane average")),
        value("--fractions", OptionKind::string, "", "fractions",
              "option 19: translation along the three axes as fractions of the box (0 = none)"),
        flag("--wrap", "wrap", "option 19: wrap atoms that leave the box"),
        value("--dup", OptionKind::string, "", "dup", "option 20: n1,n2,n3 copies along the three axes"),
        flag("--dup-atoms", "dup_atoms", "option 20: also build the supercell of the atoms"),
        value("--export", OptionKind::string, "", "export", "write the grid afterwards as a cube file of this name"),
        flag("--vasp-second", "vasp_second", "VASP grid files: load the second data set when present"),
        flag("--chg-density", "chg_density", "CHGCAR/CHG: divide the data by the cell volume"),
        flag("--locpot-esp", "locpot_esp", "LOCPOT: negate the data"),
        flag("--locpot-au", "locpot_au", "LOCPOT: convert from eV to atomic units"),
        value("--nthreads", OptionKind::integer, "1", "nthreads", "accepted for compatibility; not used"),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.python_api = {"openmtf.run", "openmtf.gridproc", "openmtf.read_cube", "openmtf.read_grid_file"};
    c.doc_anchor = "grid-processing";
    v.push_back(c);
  }
  {  // P8-M4 batch 4: geometry session (actions in the order given)
    CommandSpec c;
    c.name = "geom";
    c.summary = "geometry operations and properties (main function 26 and related)";
    c.positionals = {"<file>"};
    auto act = [](OptionSpec o) { return repeatable(std::move(o)); };
    c.options = {
        act(value("--export-xyz", OptionKind::string, "", "export_xyz", "26 -> 2 -> -1: write the current structure as xyz")),
        act(value("--export-pdb", OptionKind::string, "", "export_pdb", "26 -> 2 -> -2: write the current structure as pdb")),
        act(value("--export-cif", OptionKind::string, "", "export_cif", "26 -> 2 -> -4: write the current structure as cif")),
        act(value("--mpp", OptionKind::string, "", "mpp", "26 -> 3: LIST | a | h [:pqr PATH]")),
        act(flag("--size", "size", "26 -> 8 [new.pdb with --size-pdb]")),
        act(flag("--size-pdb", "size_pdb", "26 -> 8: write new.pdb of the molecular size box")),
        act(value("--ring", OptionKind::string, "", "ring", "26 -> 16, atoms in order")),
        act(value("--fragdist", OptionKind::string, "", "fragdist", "26 -> 17: \"LIST1;LIST2\"")),
        act(flag("--restore", "restore", "-9 (disabled once the wavefunction has been transformed)")),
        act(value("--point-report", OptionKind::string, "", "point_report", "main menu 1 at x,y,z (Bohr) on the current system")),
        act(value("--displace", OptionKind::string, "", "displace", "18: \"LIST;TYPE;SIGMA(A, empty 0.03);N(empty 1)[;SEED]\" -> new.xyz")),
        act(value("--translate", OptionKind::string, "", "translate", "1: \"LIST;x,y,z\" (Angstrom)")),
        act(value("--center", OptionKind::string, "", "center", "2: \"TYPE;LIST\"")),
        act(value("--rotate", OptionKind::string, "", "rotate", "3: \"LIST;HOW;DEG[;i,j | ;x,y,z]\"")),
        act(value("--apply-matrix", OptionKind::string, "", "apply_matrix", "4: \"LIST;m11,...,m33;APPLY\"")),
        act(value("--align", OptionKind::string, "", "align", "5/6/8: \"WHAT;ARG;AXIS[;x,y,z]\" (ARG: 5 \"i,j\", 6 \"x,y,z\", 8 LIST)")),
        act(value("--mirror", OptionKind::string, "", "mirror", "9: \"LIST;PLANE\"")),
        act(value("--invert", OptionKind::string, "", "invert", "10: LIST (\"\" = all)")),
        act(value("--plane", OptionKind::string, "", "plane", "11: \"LIST;PLANE\"")),
        act(value("--scale", OptionKind::string, "", "scale", "12: \"LIST;COORD;FACTOR[;cell]\"")),
        act(value("--reorder", OptionKind::string, "", "reorder", "13: \"MODE[;LIST | ;i-j,k-l for mode 7]\"")),
        act(value("--add-atom", OptionKind::string, "", "add_atom", "15: \"El;x,y,z\" (Angstrom)")),
        act(value("--supercell", OptionKind::string, "", "supercell", "19: \"n1,n2,n3\"")),
        act(flag("--whole", "whole", "20")),
        act(value("--scale-cell", OptionKind::string, "", "scale_cell", "21: \"WHICH;FACTOR\"")),
        act(flag("--wrap", "wrap", "22")),
        act(value("--translate-axes", OptionKind::string, "", "translate_axes", "23: \"d1[,d2[,d3]]\" (Angstrom)")),
        act(value("--center-cell", OptionKind::string, "", "center_cell", "24: LIST (\"\" = all)")),
        act(value("--extract", OptionKind::string, "", "extract", "25: \"ATOM[;CRIT]\"")),
        act(value("--set-cell", OptionKind::string, "", "set_cell", "26: \"OPT[;v1,v2,v3]\"")),
        act(value("--orthocell", OptionKind::string, "", "orthocell", "29: \"[N1,N2,...][;select=K][;force]\" (N: max multiplier of each search round)")),
        act(value("--slab", OptionKind::string, "", "slab", "32: \"H,K,L[;rep=N|sub=N|thick=X][;vac=X][;cut=K|shift=W][;size=NA[,NB]|len=LA[,LB]][;zbot=Z][;noprim][;ortho][;tol=X]\"")),
        act(value("--hetero", OptionKind::string, "", "hetero", "33: \"FILE_B[;strain=P][;maxatoms=N][;mode=1|2|3][;gamma=90|hex|LO,HI][;twist=T,TOL]")),
        act(value("--distmap", OptionKind::string, "", "distmap", "26 -> 10: \"[surf=1|2|3][;iso=X][;scale=S][;x=LO,HI][;y=LO,HI][;nx=N][;ny=N][;zstep=S]")),
        act(value("--free-region", OptionKind::string, "", "free_region", "26 -> 11 / 300 -> 1: \"[pbc=0|1][;smooth=0|1][;method=1|2|3][;fwhm=X][;becke=N]")),
        act(value("--cavity", OptionKind::string, "", "cavity", "26 -> 15 / cav: \"[atoms=LIST][;cen=1|2|3|4][;pt=x,y,z][;adjust=0-7]\" (pt: Angstrom or fractional)")),
        act(value("--homa", OptionKind::string, "", "homa", "25 -> 6/6a/6b: \"ACTION[;ACTION...]\" (see homa_bird_session)")),
        act(value("--eda-ff", OptionKind::string, "", "eda_ff", "21 -> 1: \"ACTION[;ACTION...]\" (see eda_ff_session)")),
        act(value("--mcvol", OptionKind::string, "", "mcvol", "26 -> 13: \"METHOD;I[;ISO;K][;seed=N]\" (method 1 vdW spheres, 2 density isosurface)")),
        act(value_optional(value("--primcell", OptionKind::string, "", "primcell", "31: [SYMPREC] (Angstrom, default 0.01)"))),
        act(value("--transform-cell", OptionKind::string, "", "transform_cell", "30: \"ROW1;ROW2[;ROW3][;noalign][;neg][;force]\", rows like \"1,1/2,0\" (empty = unchanged)")),
        act(flag("--boundary", "boundary", "27")),
        act(value("--swap-axes", OptionKind::string, "", "swap_axes", "28")),
        act(value("--remove", OptionKind::string, "", "remove", "16")),
        act(value("--crop", OptionKind::string, "", "crop", "17")),
        act(value_optional(value("--connect", OptionKind::string, "", "connect", "26 -> 4 [THRES] [--connmat writes connmat.txt]"))),
        act(value("--avgbond", OptionKind::string, "", "avgbond", "26 -> 5: \"E1,E2,CUTOFF[,cn]\" (elements may be empty for one-element systems)")),
        act(value("--bla", OptionKind::string, "", "bla", "26 -> 6: \"CHAIN;BEGIN,END[;angles]\" (CHAIN empty = all atoms)")),
        act(value("--props", OptionKind::string, "", "props", "26 -> 1: atom list (\"all\" or empty = whole system)")),
        act(flag("--connmat", "connmat", "right after --connect: also write connmat.txt")),
        value("--nthreads", OptionKind::integer, "1", "nthreads", "accepted for compatibility; not used"),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.ordered = true;
    c.python_api = {"openmtf.run", "Wavefunction.geometry_properties", "Wavefunction.planarity", "Wavefunction.molecular_size",
                    "Wavefunction.ring_size", "Wavefunction.fragment_distance", "Wavefunction.connectivity",
                    "Wavefunction.average_bond_length", "Wavefunction.bla_boa", "Wavefunction.geom_translate",
                    "Wavefunction.geom_rotate"};
    v.push_back(c);
  }
  {  // P8-M4 batch 4: wavefunction session (actions in the order given)
    CommandSpec c;
    c.name = "modwfn";
    c.summary = "inspect and modify the wavefunction (main function 6 and related)";
    c.positionals = {"<file>"};
    auto act = [](OptionSpec o) { return repeatable(std::move(o)); };
    c.options = {
        act(value("--keep-atoms", OptionKind::string, "", "keep_atoms", "6 -> -3 / -4")),
        act(value("--drop-atoms", OptionKind::string, "", "drop_atoms", "6 -> -3 / -4")),
        act(value("--swap-gtf", OptionKind::string, "", "swap_gtf", "11: \"I,J,WHAT\"")),
        act(value("--gtf-center", OptionKind::string, "", "gtf_center", "21: \"I,CENTER\"")),
        act(value("--gtf-type", OptionKind::string, "", "gtf_type", "22: \"I;NAME\"")),
        act(value("--gtf-exp", OptionKind::string, "", "gtf_exp", "23: \"I,EXP\"")),
        act(value("--gtf-coef", OptionKind::string, "", "gtf_coef", "24: \"I,ORB,VALUE\"")),
        act(value("--set-coef", OptionKind::string, "", "set_coef", "25: \"MODE;INDICES;ATOMS;TYPE;ORBITALS;VALUE\"")),
        act(flag("--fod", "fod", "main-menu \"fod\" (FOD_wrapper): all orbitals")),
        act(value("--occ", OptionKind::string, "", "occ", "26: \"ORBITALS;VALUE\" or \"noa\" / \"nob\"")),
        act(value("--orbtype", OptionKind::string, "", "orbtype", "27: \"ORBITALS;TYPE\"")),
        act(value("--energy", OptionKind::string, "", "energy", "28: \"ORBITALS;OP[;VALUE]\"")),
        act(value("--swap-orb", OptionKind::string, "", "swap_orb", "29: \"I,J\"")),
        act(value("--ene-occ", OptionKind::string, "", "ene_occ", "30: 1 eV, 2 Hartree")),
        act(value("--translate", OptionKind::string, "", "translate", "31: \"X,Y,Z[;A]\"; 32: \"X,Y,Z;N[;A]\" (A: Angstrom)")),
        act(value("--translate-dup", OptionKind::string, "", "translate_dup", "31: \"X,Y,Z[;A]\"; 32: \"X,Y,Z;N[;A]\" (A: Angstrom)")),
        act(value("--rotate-xyz", OptionKind::string, "", "rotate_xyz", "33: \"ORB[;coords]\" (ORB 0 = all)")),
        act(flag("--zero-inner", "zero_inner", "34")),
        act(value("--irrep", OptionKind::string, "", "irrep", "35: \"ACTION[;ACTION...]\" with ACTION 1:LIST (discard) / 2 (recover) / 3 (reverse)")),
        act(value("--invert", OptionKind::string, "", "invert", "36: ORBITALS")),
        act(flag("--split-spin", "split_spin", "37")),
        act(flag("--aufbau", "aufbau", "38")),
        act(value("--ab-overlap", OptionKind::string, "", "ab_overlap", "100 -> 5: \"TYPE[;PATH]\" (PATH: write ovlpmat.txt, the original's \"y\")")),
        act(value("--orb-centroid", OptionKind::string, "", "orb_centroid", "100 -> 11: \"I,J[;dummy]\"")),
        act(value("--biortho", OptionKind::string, "", "biortho", "100 -> 12: \"RANGE;ENERGIES[;FOCKFILE][;order][;load]\" (writes biortho.txt, biortho.fch)")),
        act(value("--orbloc", OptionKind::string, "", "orbloc", "main function 19: \"isel=1|2|3[;type=T;orbs=LIST][;method=1|2|10][;maxcyc=N][;crit=X][;core=0|1]")),
        act(value("--promol-wfn", OptionKind::string, "", "promol_wfn", "1000 -> 17: \"ATOMWFN_DIR[;y]\"")),
        act(value("--eda-sbl", OptionKind::string, "", "eda_sbl", "21 -> 2: Gaussian output with ExtraLinks=L608")),
        act(flag("--hf-energy", "hf_energy", "1000 -> 87")),
        act(value("--gtf-eri", OptionKind::string, "", "gtf_eri", "1000 -> 88 / 89: \"I,J,K,L[;I,J,K,L...]\"")),
        act(value("--orb-eri", OptionKind::string, "", "orb_eri", "1000 -> 88 / 89: \"I,J,K,L[;I,J,K,L...]\"")),
        act(value("--orb-as-basis", OptionKind::string, "", "orb_as_basis", "1000 -> 15 / -15: \"15\" or \"-15\"")),
        act(value("--frag-nucatt", OptionKind::string, "", "frag_nucatt", "1000 -> 90: \"ORB;ATOMS\"")),
        act(flag("--swap-occ-ene", "swap_occ_ene", "1000 -> 91")),
        act(flag("--edf-info", "edf_info", "1000 -> 99")),
        act(value("--sanity", OptionKind::string, "", "sanity", "1000 -> 100: 1|2|3")),
        act(flag("--multipole", "multipole", "300 -> 5")),
        act(value("--atm-bond-dip", OptionKind::string, "", "atm_bond_dip", "200 -> 2: \"ACTION[;ACTION...]\" (1:ATOM, 2:I,J | 2:b, 3:ATOM, 10)")),
        act(value("--coul-exc", OptionKind::string, "", "coul_exc", "200 -> 17: \"I,J;5:SPACING|7:ox,oy,oz,dx,dy,dz,nx,ny,nz;ACTION...\" (1, 3, 2=V, 4=V)")),
        act(value("--orb-corres", OptionKind::string, "", "orb_corres", "200 -> 6: \"FILE2;RANGE1;RANGE2[;Q...]\" (RANGE \"\" = all or \"i,j\"; Q orbital or -1/-2/-3)")),
        act(value("--intermol-ovlp", OptionKind::string, "", "intermol_ovlp", "100 -> 15: \"MONOMER1;MONOMER2;Q1[;Q2...]\" (Q: \"i,j\" or \"o\" -> ovlpint.txt)")),
        act(value("--combine", OptionKind::string, "", "combine", "100 -> 19: \"1|2|3;FILE2[;FILE3...][;same][;flip=I,J]\" (fragment 1 = the loaded file)")),
        act(value("--orb-int", OptionKind::string, "", "orb_int", "200 -> 10: \"TYPE;RANGE[;I1,I2;J1,J2]\" or \"TYPE;6;I,J[;I,J...]\" (writes orbint.txt)")),
        act(value("--fch-no", OptionKind::string, "", "fch_no", "200 -> 16: \"DENSTYPE;NOTYPE[;y]\" (y: export new.mwfn and reload it)")),
        act(flag("--lowdin-occ", "lowdin_occ", "200 -> 21")),
        act(value("--orb-energy", OptionKind::string, "", "orb_energy", "300 -> 6: \"FOCKFILE;0|1|2|3\" (1/3 write orbene.txt, 2/3 replace energies)")),
        act(value("--fock-export", OptionKind::string, "", "fock_export", "100 -> 17: PATH")),
        act(value("--export-xyz", OptionKind::string, "", "export_xyz", "26 -> 2 -> -1 on the current atoms")),
        act(value("--write-wfn", OptionKind::string, "", "write_wfn", "6 -> 0: write the wavefunction as .wfn (outwfn)")),
        act(value("--write-fch", OptionKind::string, "", "write_fch", "100 -> 2 -> 7: write the wavefunction as .fch (outfch)")),
        act(value("--write-mwfn", OptionKind::string, "", "write_mwfn", "\"PATH[;0|1|2]\" (2: with density and overlap matrices)")),
        act(flag("--list-gtf", "list_gtf", "6 -> 1")),
        act(flag("--list-basis", "list_basis", "6 -> 2")),
        act(flag("--list-orb", "list_orb", "6 -> 3")),
        act(value("--orb", OptionKind::string, "", "orb", "6 -> 4: orbital index")),
        act(value("--fock", OptionKind::string, "", "fock", "6 -> 7 -> 0: \"gen|FILE[;PATH|-]\" (gen: from orbital energies and coefficients)")),
        act(value("--cmat", OptionKind::string, "", "cmat", "6 -> 5 / 6 / 7: \"[TYPE;]PATH\" (PATH \"-\" = screen)")),
        act(value("--pmat", OptionKind::string, "", "pmat", "6 -> 5 / 6 / 7: \"[TYPE;]PATH\" (PATH \"-\" = screen)")),
        act(value("--intmat", OptionKind::string, "", "intmat", "6 -> 5 / 6 / 7: \"[TYPE;]PATH\" (PATH \"-\" = screen)")),
        opt_nthreads(),
        opt_json(),
        opt_envelope()};
    c.status = CommandStatus::stable;
    c.ordered = true;
    c.python_api = {"openmtf.run"};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("export", "write the wavefunction or input files of other programs (main function 100 -> 2)",
                           "<file>", {"Wavefunction.molden_text", "Wavefunction.wfx_text", "Wavefunction.gjf_text"},
                           "export-files");
    c.options = {required(value("--format", OptionKind::string, "", "format", "output format")),
                 required(value("--out", OptionKind::string, "", "out", "output file")),
                 flag("--orca", "orca", "ORCA-specific MKL option"), flag("--bohr", "bohr", "CML coordinates in Bohr"),
                 value("--fock", OptionKind::string, "", "fock", "gen or Fock matrix file"),
                 value("--date", OptionKind::string, "", "date", "Molden title date"),
                 value("--mwfn-matrices", OptionKind::integer, "0", "mwfn_matrices", "matrices in mwfn output"),
                 value("--zmat", OptionKind::integer, "0", "zmat", "Gaussian coordinate mode"),
                 flag("--guess", "guess", "include guess keywords"),
                 value("--custom", OptionKind::string, "", "custom", "charge;multiplicity;atoms"),
                 value("--bq", OptionKind::string, "", "bq", "Bq charge;multiplicity;atoms"),
                 value("--template", OptionKind::string, "", "template", "input template file"),
                 value("--mopac", OptionKind::string, "", "mopac", "MOPAC key=value list"),
                 value("--dalton-guess", OptionKind::integer, "0", "dalton_guess", "Dalton guess"),
                 value("--mol-out", OptionKind::string, "", "mol_out", "Dalton .mol output"),
                 value("--bndmat", OptionKind::string, "", "bndmat", "bond-order matrix file"),
                 value("--orca-input", OptionKind::string, "", "orca_input", "ORCA key=value list"),
                 value("--psi4", OptionKind::string, "", "psi4", "PSI4 key=value list"),
                 value("--cp2k", OptionKind::string, "", "cp2k", "CP2K key=value list"), opt_nthreads(), opt_json(),
                 opt_envelope()};
    v.push_back(c);
  }
  {
    CommandSpec c = stable("scfmon", "SCF convergence table of a Gaussian output (100 -> 6)", "<gaussian-output>",
                           {"openmtf.scf_monitor_text"}, "scf-monitor");
    c.options = {value("--last", OptionKind::integer, "0", "last", "only the last N SCF steps"), opt_nthreads(),
                 opt_json(), opt_envelope()};
    v.push_back(c);
  }
  // P8-M4 batch 4: action sessions; --json emits the canonical envelope, --json-legacy keeps the old text output.
  auto session = [](std::string name, std::string summary, std::string actions_help, bool frags,
                    std::vector<std::string> python_api) {
    CommandSpec c;
    c.name = std::move(name);
    c.summary = std::move(summary);
    c.positionals = {"<file>"};
    c.options.push_back(value("--actions", OptionKind::string, "", "actions", std::move(actions_help)));
    if (frags)
      c.options.push_back(value("--frags", OptionKind::string, "", "frags",
                                "';'-separated fragment wavefunction files, in the order of the original's prompts"));
    c.options.push_back(opt_nthreads());
    c.options.push_back(opt_json());
    c.options.push_back(opt_envelope());
    c.status = CommandStatus::stable;
    c.python_api = std::move(python_api);
    return c;
  };
  v.push_back(session("adndp", "AdNDP analysis session (main function 14)",
                      "';'-separated actions of the session (adndp.hpp)", false, {"openmtf.run"}));
  v.push_back(session("cdft", "conceptual DFT session (main function 22)",
                      "';'-separated actions of the session (cdft.hpp)", false, {"openmtf.run"}));
  v.push_back(session("other", "main functions 100/200/300 session",
                      "';'-separated actions of the session (otherfunc.hpp)", false, {"openmtf.run", "openmtf.other"}));
  v.push_back(session("etsnocv", "ETS-NOCV session (main function 23)",
                      "';'-separated actions of the session (ets_nocv.hpp)", true, {"openmtf.run"}));
  v.push_back(session("cda", "charge decomposition analysis session (main function 16)",
                      "';'-separated actions of the session (cda.hpp)", true, {"openmtf.run"}));
  for (auto& c : v) {
    if (c.status == CommandStatus::stable && find_option(c, "--json") && !find_option(c, "--json-legacy")) {
      const auto it = std::find_if(c.options.begin(), c.options.end(),
                                   [](const OptionSpec& o) { return o.name == "--json"; });
      c.options.insert(it + 1, opt_json_legacy());
    }
  }
  return v;
}

std::string json_quote(const std::string& text) {
  std::string out = "\"";
  for (unsigned char c : text) {
    if (c == '"' || c == '\\') {
      out += '\\';
      out += static_cast<char>(c);
    } else if (c == '\n') {
      out += "\\n";
    } else if (c < 0x20) {
      char buffer[8];
      std::snprintf(buffer, sizeof buffer, "\\u%04x", c);
      out += buffer;
    } else {
      out += static_cast<char>(c);
    }
  }
  return out + "\"";
}

std::string json_list(const std::vector<std::string>& values) {
  std::string out = "[";
  for (std::size_t i = 0; i < values.size(); ++i) out += (i ? "," : "") + json_quote(values[i]);
  return out + "]";
}

bool parse_integer(const std::string& s, long long& v) {
  const auto* end = s.data() + s.size();
  const auto r = std::from_chars(s.data(), end, v);
  return r.ec == std::errc() && r.ptr == end;
}

bool parse_real(const std::string& s) {
  if (s.empty()) return false;
  char* end = nullptr;
  std::strtod(s.c_str(), &end);
  return end == s.c_str() + s.size();
}

std::string value_hint(const OptionSpec& o) {
  switch (o.kind) {
    case OptionKind::flag: return "";
    case OptionKind::integer: return o.choices.empty() ? " N" : " " + [&] {
      std::string s;
      for (std::size_t i = 0; i < o.choices.size(); ++i) s += (i ? "|" : "") + o.choices[i];
      return s;
    }();
    case OptionKind::real: return " X";
    case OptionKind::string: return " S";
    case OptionKind::enumeration: {
      std::string s = " ";
      for (std::size_t i = 0; i < o.choices.size(); ++i) s += (i ? "|" : "") + o.choices[i];
      return s;
    }
    case OptionKind::int_list: return " i,j,...";
    case OptionKind::index_set: return " LIST";
    case OptionKind::vec3: return " X Y Z";
    case OptionKind::unspecified: return "";
  }
  return "";
}

}  // namespace

const char* to_string(OptionKind kind) {
  switch (kind) {
    case OptionKind::flag: return "flag";
    case OptionKind::integer: return "integer";
    case OptionKind::real: return "real";
    case OptionKind::string: return "string";
    case OptionKind::enumeration: return "enumeration";
    case OptionKind::int_list: return "int_list";
    case OptionKind::index_set: return "index_set";
    case OptionKind::vec3: return "vec3";
    case OptionKind::unspecified: return "unspecified";
  }
  return "unspecified";
}

const char* to_string(CommandStatus status) { return status == CommandStatus::stable ? "stable" : "legacy"; }

const std::vector<CommandSpec>& command_specs() {
  static const std::vector<CommandSpec> specs = build_specs();
  return specs;
}

const CommandSpec* find_command_spec(std::string_view name) {
  for (const auto& spec : command_specs())
    if (spec.name == name) return &spec;
  return nullptr;
}

const OptionSpec* find_option(const CommandSpec& spec, std::string_view name) {
  for (const auto& option : spec.options)
    if (option.name == name) return &option;
  return nullptr;
}

std::string command_specs_json() {
  std::string out = "{\"schema_version\":1,\"commands\":[";
  bool first_command = true;
  for (const auto& c : command_specs()) {
    if (!first_command) out += ",";
    first_command = false;
    out += "{\"name\":" + json_quote(c.name) + ",\"summary\":" + json_quote(c.summary) +
           ",\"status\":" + json_quote(to_string(c.status)) + ",\"positionals\":" + json_list(c.positionals) +
           ",\"python_api\":" + json_list(c.python_api) + ",\"cli_only_reason\":" + json_quote(c.cli_only_reason) +
           ",\"doc_anchor\":" + json_quote(c.doc_anchor) + ",\"ordered\":" + (c.ordered ? "true" : "false") +
           ",\"options\":[";
    for (std::size_t i = 0; i < c.options.size(); ++i) {
      const auto& o = c.options[i];
      if (i) out += ",";
      out += "{\"name\":" + json_quote(o.name) + ",\"kind\":" + json_quote(to_string(o.kind)) +
             ",\"arity\":" + std::to_string(o.arity) + ",\"optional_value\":" + (o.optional_value ? "true" : "false") +
             ",\"required\":" + (o.required ? "true" : "false") +
             ",\"repeatable\":" + (o.repeatable ? "true" : "false") + ",\"default\":" + json_quote(o.default_value) +
             ",\"choices\":" + json_list(o.choices) + ",\"unit\":" + json_quote(o.unit) +
             ",\"index_base\":" + json_quote(o.index_base) + ",\"python_name\":" + json_quote(o.python_name) +
             ",\"cli_only_reason\":" + json_quote(o.cli_only_reason) + ",\"help\":" + json_quote(o.help) + "}";
    }
    out += "]}";
  }
  return out + "]}\n";
}

std::string command_help(const CommandSpec& spec) {
  std::string out = "openmtf " + spec.name;
  for (const auto& p : spec.positionals) out += " " + p;
  out += "\n  " + spec.summary + "\n";
  if (spec.status == CommandStatus::legacy) {
    out += "  options (legacy registration, see doc/cli.md):";
    for (const auto& o : spec.options) out += " " + o.name;
    return out + "\n";
  }
  if (spec.ordered) out += "  the options are actions, run in the order given; each may be repeated\n";
  out += "options:\n";
  for (const auto& o : spec.options) {
    std::string head = "  " + o.name + value_hint(o);
    if (head.size() < 28) head.resize(28, ' ');
    else head += "  ";
    std::string tail = o.help;
    std::vector<std::string> notes;
    if (o.required) notes.push_back("required");
    if (!o.default_value.empty()) notes.push_back("default " + o.default_value);
    if (!o.unit.empty()) notes.push_back(o.unit == "--unit" ? "unit per --unit" : "unit " + o.unit);
    if (o.index_base == "1") notes.push_back("1-based");
    if (o.repeatable) notes.push_back("repeatable");
    if (o.optional_value) notes.push_back("value optional");
    if (!notes.empty()) {
      tail += " (";
      for (std::size_t i = 0; i < notes.size(); ++i) tail += (i ? ", " : "") + notes[i];
      tail += ")";
    }
    out += head + tail + "\n";
  }
  return out;
}

namespace {
/// Value tokens after the option at argv[i]: its arity, or for an optional value 1 only if the next token exists and
/// does not start with "--" (the P4 commands' optional values, e.g. surface --toggle-elim [CRIT]).
int value_count(const OptionSpec& o, int argc, const char* const* argv, int i) {
  if (!o.optional_value) return o.arity;
  return i + 1 < argc && std::string_view(argv[i + 1]).substr(0, 2) != "--" ? 1 : 0;
}
}  // namespace

void validate_arguments(const CommandSpec& spec, int argc, const char* const* argv, int first) {
  std::vector<std::string> seen;
  for (int i = first; i < argc; ++i) {
    const std::string a = argv[i];
    const OptionSpec* o = find_option(spec, a);
    if (!o) throw UsageError("unknown option " + a + " for command " + spec.name);
    const int arity = value_count(*o, argc, argv, i);
    if (i + arity >= argc) throw UsageError("missing value after " + a);
    for (int k = 1; k <= arity; ++k) {
      const std::string x = argv[i + k];
      if (find_option(spec, x)) throw UsageError("missing value after " + a);
      long long n = 0;
      switch (o->kind) {
        case OptionKind::integer:
          if (!parse_integer(x, n)) throw UsageError(a + " expects an integer, got '" + x + "'");
          if (!o->choices.empty() && std::find(o->choices.begin(), o->choices.end(), x) == o->choices.end())
            throw UsageError(a + " must be one of" + value_hint(*o) + ", got '" + x + "'");
          break;
        case OptionKind::real:
        case OptionKind::vec3:
          if (!parse_real(x)) throw UsageError(a + " expects a number, got '" + x + "'");
          break;
        case OptionKind::enumeration:
          if (std::find(o->choices.begin(), o->choices.end(), x) == o->choices.end())
            throw UsageError(a + " must be one of" + value_hint(*o) + ", got '" + x + "'");
          break;
        case OptionKind::int_list: {
          std::string s = x;
          for (char& c : s)
            if (c == ',') c = ' ';
          std::istringstream ss(s);
          std::string item;
          bool any = false;
          while (ss >> item) {
            if (!parse_integer(item, n)) throw UsageError(a + " expects integers i,j,..., got '" + x + "'");
            any = true;
          }
          if (!any) throw UsageError(a + " expects integers i,j,..., got '" + x + "'");
          break;
        }
        case OptionKind::index_set:
          try {
            parse_index_set(x);
          } catch (const std::invalid_argument& e) {
            throw UsageError(a + ": " + e.what());
          }
          break;
        default: break;
      }
    }
    seen.push_back(a);
    i += arity;
  }
  for (const auto& o : spec.options)
    if (o.required && std::find(seen.begin(), seen.end(), o.name) == seen.end())
      throw UsageError("missing required option " + o.name + " for command " + spec.name);
  if (find_option(spec, "--json-legacy")) {
    const bool legacy = std::find(seen.begin(), seen.end(), "--json-legacy") != seen.end();
    const bool canonical = std::find(seen.begin(), seen.end(), "--json") != seen.end() ||
                           std::find(seen.begin(), seen.end(), "--json-envelope") != seen.end();
    if (legacy && canonical)
      throw UsageError("--json-legacy cannot be combined with --json or --json-envelope for command " + spec.name);
  }
}

std::vector<int> parse_index_set(const std::string& text) {
  std::vector<int> f;
  std::stringstream ss(text);
  std::string tok;
  while (std::getline(ss, tok, ',')) {
    if (tok.empty()) continue;
    const std::size_t dash = tok.find('-', 1);
    try {
      std::size_t used = 0;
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

const OptionSpec& ArgValues::option(const std::string& name) const {
  const OptionSpec* o = find_option(*spec_, name);
  if (!o) throw std::logic_error("registry of '" + spec_->name + "' has no option " + name);
  return *o;
}

void ArgValues::add(const std::string& option_name, std::string value) {
  option(option_name);
  entries_.push_back({option_name, {value}});
  values_.emplace_back(option_name, std::move(value));
}

void ArgValues::add(const std::string& option_name, std::vector<std::string> tokens) {
  const OptionSpec& o = option(option_name);
  std::string value = o.kind == OptionKind::flag || (o.optional_value && tokens.empty()) ? "1" : "";
  for (std::size_t k = 0; k < tokens.size(); ++k) value += (k ? " " : "") + tokens[k];
  values_.emplace_back(option_name, value);
  entries_.push_back({option_name, std::move(tokens)});
}

bool ArgValues::has(const std::string& option_name) const {
  option(option_name);
  for (const auto& [k, v] : values_)
    if (k == option_name) return true;
  return false;
}

std::string ArgValues::text(const std::string& option_name) const {
  const OptionSpec& o = option(option_name);
  for (auto it = values_.rbegin(); it != values_.rend(); ++it)
    if (it->first == option_name) return it->second;
  return o.default_value;
}

std::vector<std::string> ArgValues::all(const std::string& option_name) const {
  option(option_name);
  std::vector<std::string> out;
  for (const auto& [k, v] : values_)
    if (k == option_name) out.push_back(v);
  return out;
}

int ArgValues::integer(const std::string& option_name) const {
  const std::string t = text(option_name);
  if (t.empty()) throw std::invalid_argument(option_name + " is required");
  return std::stoi(t);
}

double ArgValues::real(const std::string& option_name) const {
  const std::string t = text(option_name);
  if (t.empty()) throw std::invalid_argument(option_name + " is required");
  return std::strtod(t.c_str(), nullptr);
}

std::vector<int> ArgValues::index_set(const std::string& option_name) const {
  return has(option_name) ? parse_index_set(text(option_name)) : std::vector<int>{};
}

std::vector<int> ArgValues::int_list(const std::string& option_name) const {
  std::vector<int> out;
  if (!has(option_name)) return out;
  std::string s = text(option_name);
  for (char& c : s)
    if (c == ',') c = ' ';
  std::istringstream in(s);
  for (int k; in >> k;) out.push_back(k);
  return out;
}

ArgValues collect_arguments(const CommandSpec& spec, int argc, const char* const* argv, int first) {
  validate_arguments(spec, argc, argv, first);
  ArgValues v(spec);
  for (int i = first; i < argc; ++i) {
    const OptionSpec* o = find_option(spec, argv[i]);
    const int arity = value_count(*o, argc, argv, i);
    std::vector<std::string> tokens;
    for (int k = 1; k <= arity; ++k) tokens.emplace_back(argv[i + k]);
    v.add(o->name, std::move(tokens));
    i += arity;
  }
  return v;
}

}  // namespace openmtf
