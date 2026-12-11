// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// P8-M4 batch 4: geom, modwfn and the action sessions adndp, cda, cdft, etsnocv, other (see session_commands.hpp).
// The geom and modwfn bodies are the former CLI functions (apps/openmtf/main.cpp cmd_geom/cmd_modwfn), moved
// unchanged except that the actions come from SessionArgs::steps and the text and files go to the Result.
#include "openmtf/session_commands.hpp"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "command_util.hpp"
#include "openmtf/adndp.hpp"
#include "openmtf/cda.hpp"
#include "openmtf/cdft.hpp"
#include "openmtf/eda.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/ets_nocv.hpp"
#include "openmtf/export.hpp"
#include "openmtf/geometry.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/io.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/modwfn.hpp"
#include "openmtf/orbloc.hpp"
#include "openmtf/orbtools.hpp"
#include "openmtf/otherfunc.hpp"
#include "openmtf/point_report.hpp"
#include "openmtf/threads.hpp"
#include "openmtf/wfn_write.hpp"

namespace openmtf {
namespace {

using command_util::guarded;
using command_util::make_meta;
using command_util::media_type;

// ---- helpers as the CLI had them (apps/openmtf/main.cpp), so that values and messages stay the same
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

/// The former CliOutput of the CLI, collecting into a Result: print() appends to the report, file() records an
/// artifact (with write_through also writing it at once, "cannot write PATH" on failure, as before), add() appends a
/// JSON member of the legacy object.
template <class R>
struct Out {
  R& r;
  bool write_through;
  std::string fields;
  void print(const std::string& s) { r.report += s; }
  void file(const std::string& path, const std::string& content) {
    if (write_through) {
      std::ofstream o(path);
      if (!o) throw std::runtime_error("cannot write " + path);
      o << content;
    }
    r.artifacts.push_back({path, media_type(path), content});
  }
  void add(const std::string& key, const std::string& json_value) { fields += "," + json_str(key) + ":" + json_value; }
};

}  // namespace

// Main menu 26 (geometry) on any loadable file, including structure-only files (xyz, pdb, pqr, chg, gro, gjf/com,
// mop, mol/sdf, mol2, cif, POSCAR). Actions run in the given order: --export-xyz/--export-pdb/--export-cif PATH
// (26 -> 2 -> -1/-2/-4). --json adds the atoms (Z, xyz_bohr), the cell and the electron counts.
Result<GeomCommandResult> run_geom(const std::string& file, const SessionArgs& args, bool write_through) {
  Result<GeomCommandResult> result;
  Out<decltype(result)> g_out{result, write_through, {}};
  return guarded(result, [&] {
  const auto& steps = args.steps;
  Wavefunction w = read_wavefunction(file);
  result.meta = make_meta("geom", file, args.parameters);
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
  for (std::size_t i = 0; i < steps.size(); ++i) {
    const std::string a = steps[i].option;
    std::size_t k = 0;
    auto next = [&]() -> std::string {
      if (k >= steps[i].tokens.size()) throw std::invalid_argument("missing value after " + a);
      return steps[i].tokens[k++];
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
      const std::string v = k < steps[i].tokens.size() ? next() : "";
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
      std::string v = k < steps[i].tokens.size() ? next() : "";
      std::string f;
      const bool file = i + 1 < steps.size() && steps[i + 1].option == "--connmat";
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
  result.value.fields = g_out.fields;
  });
}

// Main menu 6 (modify wavefunction) and the wavefunction writers. Actions run in the given order:
// --write-wfn PATH (6 -> 0, outwfn with isortatmind=1), --write-fch PATH (100 -> 2 -> 7, outfch), --write-mwfn "PATH[;0|1|2]" (100 -> 2 -> 32, outmwfn).
Result<ModwfnCommandResult> run_modwfn(const std::string& file, const SessionArgs& args, bool write_through) {
  Result<ModwfnCommandResult> result;
  Out<decltype(result)> g_out{result, write_through, {}};
  return guarded(result, [&] {
  const auto& steps = args.steps;
  Wavefunction w = read_wavefunction(file);
  result.meta = make_meta("modwfn", file, args.parameters);
  const Wavefunction w0 = w;  // MOocc_org / MOene_org
  bool in6 = false;
  int nthreads = 1;
  for (const auto& m : w.warnings) g_out.print(" Warning: " + m + "\n");
  for (std::size_t i = 0; i < steps.size(); ++i) {
    const std::string a = steps[i].option;
    std::size_t k = 0;
    auto next = [&]() -> std::string {
      if (k >= steps[i].tokens.size()) throw std::invalid_argument(a + " needs a value");
      return steps[i].tokens[k++];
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
  result.value.fields = g_out.fields;
  });
}


// ---- adndp, cda, cdft, etsnocv, other

ActionSessionArgs action_session_args(const ArgValues& v) {
  ActionSessionArgs a;
  auto split = [](const std::string& s) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    for (std::string x; std::getline(ss, x, ';');)
      if (!x.empty()) out.push_back(x);
    return out;
  };
  a.actions = split(v.text("--actions"));
  a.parameters["actions"] = v.text("--actions");
  if (v.spec().name == "cda" || v.spec().name == "etsnocv") {
    a.fragments = split(v.text("--frags"));
    a.parameters["frags"] = v.text("--frags");
  }
  a.nthreads = resolve_nthreads(v.integer("--nthreads"));
  a.parameters["nthreads"] = v.text("--nthreads");
  return a;
}

Result<ActionSessionResult> run_action_session(const std::string& command, const std::string& path,
                                               const ActionSessionArgs& a) {
  Result<ActionSessionResult> r;
  std::map<std::string, std::string> files;
  if (command == "adndp") r.report = adndp_session(path, a.actions, &files);
  else if (command == "cda") r.report = cda_session(path, a.fragments, a.actions, &files);
  else if (command == "cdft") r.report = cdft_session(path, a.actions, &files, a.nthreads);
  else if (command == "etsnocv") r.report = ets_nocv_session(path, a.fragments, a.actions, &files, a.nthreads);
  else if (command == "other") r.report = other_session(path, a.actions, &files, a.nthreads);
  else throw std::invalid_argument("not an action session: " + command);
  r.meta = make_meta(command.c_str(), path, a.parameters);
  r.value.session = command;
  for (auto& [name, text] : files) r.artifacts.push_back({name, media_type(name), std::move(text)});
  return r;
}

}  // namespace openmtf
