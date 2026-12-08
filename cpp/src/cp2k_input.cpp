// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// CP2K input file generator: cp2kmate.f90 outCP2Kinp (68-3577), testidx_contiguous (3581), outCP2K_LIST (3593),
// determine_vacuumsize (3631). Line numbers in comments refer to cp2kmate.f90.
#include "openmtf/cp2k_input.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "fortran_fmt.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/qcinput.hpp"
#include "pbc.hpp"

namespace openmtf {

namespace {

constexpr double b2a = 0.529177210903;  // define.f90
constexpr double pi = 3.141592653589793;
using detail::fmt_1PE;
using detail::fmt_F;
std::string I(long long v, int w) { return detail::fmt_I(v, w); }
size_t U(long long i) { return static_cast<size_t>(i); }

// Number of valence electrons of the default GTH pseudopotential of each element (Nval, 113-122), Z = 0..103
constexpr int kNval[] = {0,
                         1,  2,                                                                          // H-He
                         3,  4,  3,  4,  5,  6,  7,  8,                                                  // Li-Ne
                         9,  10, 3,  4,  5,  6,  7,  8,                                                  // Na-Ar
                         9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 11, 12, 13, 4,  5,  6,  7,  8,          // K-Kr
                         9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 11, 12, 13, 4,  5,  6,  7,  8,          // Rb-Xe
                         9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 29, 30, 31, 32, 33, 34, 35,             // Cs,Ba,La-Lu
                         12, 13, 14, 15, 16, 17, 18, 11, 12, 13, 4,  5,  6,  7,  8,                      // Hf-Rn
                         0,  0,  21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35};            // Fr,Ra,Ac-Lr
int nval(int z) { return z >= 0 && z < static_cast<int>(sizeof kNval / sizeof kNval[0]) ? kNval[z] : 0; }

std::string trim(const std::string& s) {
  const size_t b = s.find_first_not_of(" \t");
  if (b == std::string::npos) return "";
  return s.substr(b, s.find_last_not_of(" \t") - b + 1);
}
std::string rtrim(const std::string& s) {
  const size_t e = s.find_last_not_of(' ');
  return e == std::string::npos ? "" : s.substr(0, e + 1);
}
std::string pad(std::string s, size_t n) {  // character*n assignment
  s.resize(n, ' ');
  return s;
}
std::string ind2name(int z) { return std::string(z == 0 ? "Bq" : element_symbol(z)); }  // trimmed
std::string atom_name(const Atom& a) {  // a%name (character*2), trimmed
  std::string s = a.symbol.empty() ? std::string(element_symbol(a.Z)) : a.symbol;
  return rtrim(s.substr(0, std::min<size_t>(2, s.size())));
}
bool contains(const std::string& s, const char* t) { return s.find(t) != std::string::npos; }

// Fortran list-directed reads of numbers separated by commas and/or blanks
std::vector<double> nums(const std::string& v) {
  std::string s = v;
  for (char& c : s)
    if (c == ',') c = ' ';
  std::istringstream in(s);
  std::vector<double> r;
  std::string t;
  while (in >> t) {
    try {
      size_t used = 0;
      r.push_back(std::stod(t, &used));
    } catch (const std::exception&) {
      throw std::invalid_argument("cannot read a number from \"" + v + "\"");
    }
  }
  return r;
}
int inum(const std::string& v) {
  const auto x = nums(v);
  if (x.empty()) throw std::invalid_argument("missing value");
  return static_cast<int>(x[0]);
}
std::vector<std::string> split(const std::string& s, char c) {
  std::vector<std::string> r;
  std::string x;
  std::stringstream ss(s);
  while (std::getline(ss, x, c)) r.push_back(x);
  if (!s.empty() && s.back() == c) r.push_back("");
  return r;
}

/// str2arr (util.f90:1002): comma-separated indices and ranges a-b
std::vector<int> str2arr(const std::string& s) {
  std::vector<int> r;
  for (const std::string& tok0 : split(s, ',')) {
    const std::string tok = trim(tok0);
    if (tok.empty()) continue;
    const size_t d = tok.find('-');
    try {
      if (d == std::string::npos) {
        r.push_back(std::stoi(tok));
      } else {
        const int lo = std::stoi(tok.substr(0, d)), hi = std::stoi(tok.substr(d + 1));
        for (int i = lo; i <= hi; ++i) r.push_back(i);
      }
    } catch (const std::exception&) {
      throw std::invalid_argument("cannot read an atom list from \"" + s + "\"");
    }
  }
  return r;
}

struct Extent {
  double x, y, z;
};
Extent extents(const Wavefunction& w) {  // maxval(a%x)-minval(a%x) etc. (Bohr)
  double mn[3] = {1e300, 1e300, 1e300}, mx[3] = {-1e300, -1e300, -1e300};
  for (const Atom& a : w.atoms)
    for (int k = 0; k < 3; ++k) {
      mn[k] = std::min(mn[k], a.xyz_bohr[U(k)]);
      mx[k] = std::max(mx[k], a.xyz_bohr[U(k)]);
    }
  return {mx[0] - mn[0], mx[1] - mn[1], mx[2] - mn[2]};
}

/// determine_vacuumsize (3631)
void determine_vacuumsize(Cp2kOptions& o, const Wavefunction& w) {
  const bool big = o.itask == 9 || o.itask == 10 || o.itask == 13;
  if (o.ipsolver == 1 || o.ipsolver == 2 || o.ipsolver == 4) {
    double buff = o.ipsolver == 1 ? (big ? 6 : 5) : o.ipsolver == 2 ? (big ? 12 : 10) : (big ? 4.2 : 3.5);
    if (o.ipsolver == 4) o.icentering = 1;
    o.vacsize = {buff / b2a, buff / b2a, buff / b2a};
  } else if (o.ipsolver == 3) {
    const double buff = big ? 5 : 4;
    const Extent e = extents(w);
    o.vacsize = {(e.x * b2a + 2 * buff) / 2 / b2a, (e.y * b2a + 2 * buff) / 2 / b2a, (e.z * b2a + 2 * buff) / 2 / b2a};
  }
}

int nadded_default(const Wavefunction& w) {  // nint(ncenter/2D0), at least 30
  const int n = static_cast<int>(std::lround(w.natoms() / 2.0));
  return n < 30 ? 30 : n;
}
bool gamma_only(const Cp2kOptions& o) { return o.kpoint[0] == 1 && o.kpoint[1] == 1 && o.kpoint[2] == 1; }
bool openshell(const Cp2kOptions& o, int multispin) {
  return multispin > 1 || std::any_of(o.kindmag.begin(), o.kindmag.end(), [](double m) { return m != 0; });
}
int default_netchg(const Wavefunction& w) {  // netchg=sum(a%charge)-nint(nelec) (integer assignment truncates)
  double s = 0;
  for (const Atom& a : w.atoms) s += a.nuclear_charge;
  return static_cast<int>(s - static_cast<double>(std::llround(w.n_electrons())));
}
int default_multispin(const Wavefunction& w) { return static_cast<int>(std::llround(w.n_alpha() - w.n_beta())) + 1; }

void add(std::string* note, const std::string& s) {
  if (note) *note += s + "\n";
}

/// The magnetization menu (-9 -> 9, 568-647): items are the inputs given to it, "q" is implied at the end.
void magnetization_menu(Cp2kOptions& o, const Wavefunction& w, const std::string& value, std::string* note) {
  cp2k_init_kinds(o, w);
  const std::vector<std::string> items = value.empty() ? std::vector<std::string>{} : split(value, '|');
  const int n = w.natoms();
  for (size_t it = 0; it < items.size(); ++it) {
    const std::string c = items[it];
    if (c == "q") break;
    std::vector<int> sel;
    const size_t istar = c.find('*');
    if (istar != std::string::npos) {  // select an element
      std::string nm = c.substr(istar + 1);
      nm.resize(std::max<size_t>(nm.size(), 2), ' ');
      nm[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(nm[0])));
      nm[1] = static_cast<char>(std::tolower(static_cast<unsigned char>(nm[1])));
      int iele = 0;
      for (int z = 1; z <= 150 && iele == 0; ++z) {
        std::string s = std::string(element_symbol(z));
        s.resize(2, ' ');
        if (nm.substr(0, 2) == s) iele = z;
      }
      for (int i = 0; i < n; ++i)
        if (w.atoms[U(i)].Z == iele) sel.push_back(i + 1);
      if (sel.empty()) {
        add(note, "Error: No atom was selected");
        continue;
      }
    } else if (c.empty() || c[0] < '0' || c[0] > '9') {  // change kind name: "OLD NEW"
      std::string s = c;
      for (char& ch : s)
        if (ch == ',') ch = ' ';
      std::istringstream in(s);
      std::string a, b;
      in >> a >> b;
      if (b.empty()) throw std::invalid_argument("mag: renaming needs \"OLD NEW\"");
      for (std::string& k : o.kindname)
        if (rtrim(k) == a) k = rtrim(pad(b, 8));
      continue;
    } else {
      sel = str2arr(c);
    }
    for (int i : sel)
      if (i < 1 || i > n) throw std::invalid_argument("mag: atom index out of range");
    const int z0 = w.atoms[U(sel[0] - 1)].Z;
    if (!std::all_of(sel.begin(), sel.end(), [&](int i) { return w.atoms[U(i - 1)].Z == z0; })) {
      add(note, "Error: Not all atoms you selected belong to the same element!");
      continue;
    }
    if (it + 1 >= items.size()) throw std::invalid_argument("mag: missing magnetization after " + c);
    const double m = nums(items[++it]).at(0);
    o.kindmag.push_back(m);
    o.kindeleidx.push_back(z0);
    o.kindname.push_back(std::string(1, '\0'));  // not yet named (static storage of the original: NUL)
    const int nk = static_cast<int>(o.kindname.size());
    for (int i : sel) o.atmkind[U(i - 1)] = nk;
    std::string name;
    for (int isuffix = 0;; ++isuffix) {  // which suffix can be used
      name = isuffix > 0 ? ind2name(z0) + "_" + std::to_string(isuffix) : ind2name(z0);
      bool used = false;
      for (int k = 0; k < nk - 1; ++k)
        if (rtrim(o.kindname[U(k)]) == name) used = true;
      if (!used) break;
      int cnt = 0;
      for (int k : o.atmkind)
        if (rtrim(o.kindname[U(k - 1)]) == name) ++cnt;
      if (cnt == 0) break;
    }
    o.kindname.back() = rtrim(pad(name, 8));
  }
  double s = 0;  // "q": multispin=nint(sum(kindmag(atmkind(:))))+1
  for (int k : o.atmkind) s += o.kindmag[U(k - 1)];
  o.multispin = static_cast<int>(std::lround(s)) + 1;
}

/// outCP2K_LIST (3593) with testidx_contiguous (3581)
std::string cp2k_list(const std::vector<int>& list, const std::string& spacestr, const std::string& header) {
  std::string t;
  if (list.empty()) return t;
  const int mn = *std::min_element(list.begin(), list.end()), mx = *std::max_element(list.begin(), list.end());
  bool conti = true;
  for (int i = mn; i <= mx && conti; ++i)
    if (std::find(list.begin(), list.end(), i) == list.end()) conti = false;
  const int n = static_cast<int>(list.size());
  if (conti) {
    if (n == 1) t += spacestr + header + " " + std::to_string(mx) + "\n";
    else t += spacestr + header + " " + I(mn, 7) + ".." + std::to_string(mx) + "\n";
  } else {
    for (int i = 0, iline = 1;; ++iline) {
      t += iline == 1 ? spacestr + header + " " : spacestr;
      if (i * 12 < n - 12) {
        for (int k = 12 * i; k < 12 * i + 12; ++k) t += I(list[U(k)], 6);
        t += " \\\n";
        ++i;
      } else {
        for (int k = 12 * i; k < n; ++k) t += I(list[U(k)], 6);
        t += "\n";
        break;
      }
    }
  }
  return t;
}

double vecang(const Vec3& a, const Vec3& b) {  // util.f90:142
  const double r1 = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
  const double r2 = std::sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
  double c = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / r1 / r2;
  if (c > 1) c = 1;
  else if (c < -1) c = -1;
  return std::acos(c) / pi * 180;
}
/// cellplane_spacing (PBC.f90:758) with getcellabc (428): spacing (Angstrom) of the (hkl) planes
double cellplane_spacing(const std::array<Vec3, 3>& v, int h, int k, int l) {
  auto len = [](const Vec3& x) { return std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) * b2a; };
  const double as = len(v[0]), bs = len(v[1]), cs = len(v[2]);
  const double alpha = vecang(v[1], v[2]), beta = vecang(v[0], v[2]), gamma = vecang(v[0], v[1]);
  const double arad = alpha / 180.0 * pi, brad = beta / 180.0 * pi, grad = gamma / 180.0 * pi;
  const double sina = std::sin(arad), sinb = std::sin(brad), sing = std::sin(grad);
  const double cosa = std::cos(arad), cosb = std::cos(brad), cosg = std::cos(grad);
  const double tmp1 = h * h / (as * as) * (sina * sina) + k * k / (bs * bs) * (sinb * sinb) + l * l / (cs * cs) * (sing * sing);
  const double tmp2 = 2 * k * l / bs / cs * (cosb * cosg - cosa) + 2 * h * l / as / cs * (cosg * cosa - cosb) +
                      2 * h * k / as / bs * (cosa * cosb - cosg);
  const double tmp3 = 1 - cosa * cosa - cosb * cosb - cosg * cosg + 2 * cosa * cosb * cosg;
  return 1.0 / std::sqrt((tmp1 + tmp2) / tmp3);
}

}  // namespace

void cp2k_init_kinds(Cp2kOptions& o, const Wavefunction& w) {  // 165-194
  if (!o.atmkind.empty()) return;
  if (w.natoms() == 0) throw std::invalid_argument("no atoms");
  o.kindname.clear();
  o.kindeleidx.clear();
  o.kindmag.clear();
  for (const Atom& a : w.atoms)
    if (std::find(o.kindeleidx.begin(), o.kindeleidx.end(), a.Z) == o.kindeleidx.end()) {
      o.kindeleidx.push_back(a.Z);
      o.kindname.push_back(atom_name(a));
      o.kindmag.push_back(0);
    }
  for (const Atom& a : w.atoms)
    o.atmkind.push_back(static_cast<int>(std::find(o.kindeleidx.begin(), o.kindeleidx.end(), a.Z) - o.kindeleidx.begin()) + 1);
}

void cp2k_apply(Cp2kOptions& o, const Wavefunction& w, const std::string& key, const std::string& value, std::string* note) {
  const std::string k = trim(key), v = trim(value);
  const int n = w.natoms();
  auto toggle = [](int& x) { x = x == 0 ? 1 : 0; };
  auto check_atoms = [&](const std::vector<int>& l) {
    for (int i : l)
      if (i < 1 || i > n) throw std::invalid_argument(k + ": atom index " + std::to_string(i) + " out of range");
  };
  if (k == "pbc") {  // -7 (793-819)
    std::string s = v;
    for (char& c : s)
      if (c == ',') c = ' ';
    std::istringstream in(s);
    std::string d;
    in >> d;
    if (d.empty()) d = "NONE";
    d = rtrim(d.substr(0, std::min<size_t>(4, d.size())));
    for (char& c : d) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    o.pbcdir = d;
    if (d == "NONE") {
      o.ipsolver = 4;
      add(note, "Note: Poisson solver has been automatically changed to WAVELET");
    } else if (d == "X" || d == "Y" || d == "Z" || d == "XYZ") {
      o.ipsolver = 1;
      add(note, "Note: Poisson solver has been automatically changed to PERIODIC");
    } else if (d == "XY" || d == "XZ" || d == "YZ") {
      o.ipsolver = 3;
      add(note, "Note: Poisson solver has been automatically changed to MT");
    } else {
      add(note, "Error: Your input cannot be recognized! Now set to XYZ periodicity");
      o.pbcdir = "XYZ";
      return;
    }
    determine_vacuumsize(o, w);
  } else if (k == "mdfreq") {
    o.nmdsavefreq = inum(v);
  } else if (k == "traj") {
    o.imdformat = inum(v);
  } else if (k == "charges") {  // -4 (831-861)
    o.iatomcharge = inum(v);
    if ((w.cell.dims == 0 || o.pbcdir == "NONE") && o.iatomcharge == 7) {
      add(note, "Error: REPEAT can only be used for periodic system");
      o.iatomcharge = 0;
    }
  } else if (k == "cube") {  // -3 (862-885)
    const auto x = nums(v);
    o.ioutcube = static_cast<int>(x.at(0));
    if (o.ioutcube == 6) {
      if (x.size() < 3) throw std::invalid_argument("cube=6,NHOMO,NLUMO");
      o.nhomo = static_cast<int>(x[1]);
      o.nlumo = static_cast<int>(x[2]);
    } else if (o.ioutcube == -1) {
      o.ioutcube = 6;
      o.nhomo = 1;
      o.nlumo = 1;
    }
  } else if (k == "molden") {
    toggle(o.imolden);
  } else if (k == "task") {  // -1 (892-981)
    const auto f = split(v, '|');
    o.itask = inum(f.at(0));
    if (o.itask == 9 && o.ibas <= 5) {
      o.ibas = 10;
      o.igapw = 1;
    } else if (o.itask == 4) {
      o.imdformat = 3;
    } else if (o.itask == 5) {
      o.iprintlevel = 2;
    } else if (o.itask == 11) {
      if (f.size() < 8) throw std::invalid_argument("task=11|FRAG1|CHG1|MULTI1|FRAG2|CHG2|MULTI2|TOTMULTI");
      o.frag1 = str2arr(f[1]);
      o.frag1chg = inum(f[2]);
      o.frag1multi = inum(f[3]);
      o.frag2 = str2arr(f[4]);
      o.frag2chg = inum(f[5]);
      o.frag2multi = inum(f[6]);
      o.totalmulti = inum(f[7]);
      check_atoms(o.frag1);
      check_atoms(o.frag2);
    } else if (o.itask == 13) {
      o.imoment = 1;
    }
    if (o.itask == 1) {
      o.cutoff = 350;
      o.rel_cutoff = 50;
    } else if (o.itask == 6 || o.itask == 14) {
      o.cutoff = 300;
      o.rel_cutoff = 40;
    } else {
      o.cutoff = 400;
      o.rel_cutoff = 55;
    }
    if (o.itask == 9 || o.itask == 10) determine_vacuumsize(o, w);
    if (o.itask == 15) {
      o.method = "PBEh_ADMM";
      o.pbeh_hfx = 45;
      o.ihfx = 1;
      if (f.size() < 2) throw std::invalid_argument("task=15|ATOMS");
      o.xas_atoms = str2arr(f[1]);
      if (o.xas_atoms.empty()) throw std::invalid_argument("task=15|ATOMS");
      check_atoms(o.xas_atoms);
    }
    o.ikeepcell = o.itask == 5 ? 1 : 0;
  } else if (k == "rihfx") {  // 1 -> 0
    toggle(o.irihfx);
  } else if (k == "method") {  // 1 (982-1106)
    const auto x = nums(v);
    const int s = static_cast<int>(x.at(0));
    o.iwfc = 0;
    o.ihfx = 0;
    static const std::vector<std::pair<int, const char*>> names = {
        {1, "Pade"},       {2, "PBE"},       {-2, "revPBE"},       {-3, "PBEsol"},      {3, "TPSS_LIBXC"},
        {4, "BP"},         {5, "BLYP"},      {6, "PBE0"},          {-6, "PBE0_ADMM"},   {7, "B3LYP"},
        {-7, "B3LYP_ADMM"}, {8, "HSE06"},    {-8, "HSE06_ADMM"},   {9, "BHandHLYP"},    {-9, "BHandHLYP_ADMM"},
        {10, "M06-2X"},    {-10, "M06-2X_ADMM"}};
    for (const auto& p : names)
      if (p.first == s) o.method = p.second;
    if (std::abs(s) == 80) {
      o.method = s == 80 ? "PBEh" : "PBEh_ADMM";
      if (x.size() < 2) throw std::invalid_argument("method=±80,HFX");
      o.pbeh_hfx = x[1];
    }
    if (s == 100) o.method = "FIST";
    if (s == 11) {
      o.method = "B97M-rV_LIBXC";
      o.idispcorr = 5;
    }
    if (s == 12) o.method = "MN15L_LIBXC";
    if (s == 13) o.method = "SCAN_LIBXC";
    if (s == 14) o.method = "r2SCAN_LIBXC";
    if (s == 15) o.method = "RPBE_LIBXC";
    if (s == 16) o.method = "revTPSS_LIBXC";
    if (s == 17) {
      o.method = "BEEFVDW";
      o.idispcorr = 0;
    }
    if (s == 18) o.method = "HLE17_LIBXC";
    if ((s >= 20 && s <= 29) || (s >= 60 && s <= 61)) {  // wavefunction-based correlation
      if (s == 20) o.method = "RI-MP2";
      if (s == 21) o.method = "RI-SCS-MP2";
      if (s == 22) o.method = "RI-(EXX+RPA)@PBE";
      if (s == 25) o.method = "RI-B2PLYP";
      if (s == 26) o.method = "RI-B2GP-PLYP";
      if (s == 27) o.method = "RI-DSD-BLYP";
      if (s == 28) o.method = "RI-revDSD-PBEP86_ADMM";
      if (s >= 60) {
        o.method = s == 60 ? "GW@BHandHLYP_ADMM" : "GW@MN15L";
        if (x.size() < 2) throw std::invalid_argument("method=60|61,GWTYPE");
        const int t = static_cast<int>(x[1]);
        o.niter_evgw = 1;
        o.niter_scgw0 = 1;
        if (t == 2) o.niter_evgw = 10;
        else if (t == 3) o.niter_scgw0 = 10;
      }
      o.iwfc = 1;
      if (o.ibas != 20) o.ibas = 21;
      if (contains(o.method, "GW")) o.ibas = 22;
    }
    if (s == 30) o.method = "GFN1-xTB";
    if (s == 31) o.method = "GFN0-xTB";
    if (s == 32) o.method = "GFN2-xTB";
    if (s == 40) o.method = "PM6";
    if (s == 50) o.method = "SCC-DFTB";
    if (contains(o.method, "ADMM") || s == 30 || s == 40 || s == 50)
      if (gamma_only(o)) o.idiagot = 2;
    // 1091: "if (isel2==32.or.isel==40) imixing=1" tests the main-menu selection (always 1 here) instead of isel2, so
    // the original never switches PM6 to direct mixing (which its menu says PM6 needs and then hides option 5 for
    // PM6). openMTF tests isel2 (bug of the original, P6-R ledger).
    if (s == 32 || s == 40) o.imixing = 1;
    const int as = std::abs(s);
    if (as == 6 || as == 7 || as == 8 || as == 9 || as == 10 || as == 80 || o.iwfc == 1) {
      o.ihfx = 1;
      if (o.method == "RI-(EXX+RPA)@PBE" || o.method == "GW@MN15L") o.ihfx = 0;
    }
  } else if (k == "basis") {  // 2 (1108-1132)
    const int b = inum(v);
    // The original lists the basis sets with ibas itself as loop variable (1110-1119), so on this error branch ibas is
    // left at 20 (cc-DZ); openMTF keeps the previous basis (bug of the original, P6-R ledger).
    if (o.iwfc == 1 && b != 20 && b != 21 && b != 22) {
      add(note, "Error: To perform RI calculation, you must choose 20 or 21, because they are accompanied by auxiliary basis set");
    } else {
      o.ibas = b;
      o.igapw = b >= 10 && b <= 16 ? 1 : 0;
    }
  } else if (k == "disp") {
    o.idispcorr = inum(v);
  } else if (k == "ot") {  // 4 (1141-1158)
    if (o.idiagot == 1) {
      if (!gamma_only(o)) {
        add(note, "Error: OT can only be used for Gamma point!");
        return;
      }
      if (o.ismear == 1) {
        add(note, "Error: OT cannot be used in combination with smearing!");
        return;
      }
      o.idiagot = 2;
    } else if (o.idiagot == 2) {
      o.idiagot = 1;
    }
  } else if (k == "mixing") {
    o.imixing = inum(v);
  } else if (k == "outerscf") {
    toggle(o.iouterscf);
  } else if (k == "smear") {  // 6 (1175-1185)
    if (o.ismear == 0) {
      o.ismear = 1;
      o.nadded_mos = nadded_default(w);
    } else {
      o.ismear = 0;
      o.nadded_mos = 0;
    }
  } else if (k == "smeartype") {
    const auto x = nums(v);
    if (x.size() < 2) throw std::invalid_argument("smeartype=TYPE,T");
    o.ismeartype = static_cast<int>(x[0]);
    o.t_smear = x[1];
  } else if (k == "sccs") {
    o.isccs = inum(v);
  } else if (k == "kpoints") {  // 8 (1206-1212)
    const auto x = nums(v);
    if (x.size() < 3) throw std::invalid_argument("kpoints=N1,N2,N3");
    o.kpoint = {static_cast<int>(x[0]), static_cast<int>(x[1]), static_cast<int>(x[2])};
    if (o.idiagot == 2 && !gamma_only(o)) {
      add(note, "Warning: OT can be used for Gamma point only! Now diagonalization is used instead");
      o.idiagot = 1;
    }
  } else if (k == "freeze") {  // 9 (1213-1237)
    std::vector<int> l;
    if (contains(v, "optH")) {
      for (int i = 0; i < n; ++i)
        if (w.atoms[U(i)].Z != 1) l.push_back(i + 1);
    } else {
      l = str2arr(v);
      if (static_cast<int>(l.size()) > n) throw std::invalid_argument("Error: The indices you inputted is invalid!");
    }
    o.atmcons = l;
  } else if (k == "thermostat") {
    o.ithermostat = inum(v);
  } else if (k == "optimizer") {
    o.ioptmethod = inum(v);
  } else if (k == "vibmol") {
    toggle(o.ioutvibmol);
  } else if (k == "xassoc") {
    toggle(o.ixas_soc);
  } else if (k == "cellfix") {  // read(*,"(a)") cellfix: first 4 characters of the line
    o.cellfix = rtrim(pad(value, 4));
  } else if (k == "keepcell") {
    toggle(o.ikeepcell);
  } else if (k == "gw2x") {
    toggle(o.igw2x);
  } else if (k == "barostat") {
    o.ibarostat = inum(v);
    if (o.ibarostat > 0) o.imdformat = 2;
  } else if (k == "pressure") {
    o.piso = nums(v).at(0);
    o.iprestype = 1;
  } else if (k == "ptens") {
    for (const std::string& it : split(v, '|')) {
      if (trim(it).empty()) continue;
      const auto x = nums(it);
      if (x.size() < 3) throw std::invalid_argument("ptens=I,J,VALUE|...");
      o.ptens.at(U(x[0] - 1)).at(U(x[1] - 1)) = x[2];
    }
    o.iprestype = 2;
  } else if (k == "tight") {
    toggle(o.itightopt);
  } else if (k == "raman") {
    toggle(o.iraman);
  } else if (k == "noscfinfo") {
    toggle(o.inoscfinfo);
  } else if (k == "tddft") {  // 15 (1355-1370)
    if (o.itddft == 0) {
      o.itddft = 1;
      if (!v.empty() && v != "n") {
        o.nadded_mos = inum(v);
        o.imolden = 1;
        o.idiagot = 1;
      }
    } else {
      o.itddft = 0;
    }
  } else if (k == "nstates") {
    o.nstates_td = inum(v);
  } else if (k == "triplet") {
    toggle(o.itdtriplet);
  } else if (k == "stda") {
    toggle(o.istda);
  } else if (k == "nto") {
    toggle(o.into);
  } else if (k == "stateforce") {
    o.istate_force = inum(v);
  } else if (k == "soc") {
    toggle(o.isoctddft);
  } else if (k == "netchg") {  // -9 ...
    o.netchg = inum(v);
  } else if (k == "multi") {
    o.multispin = inum(v);
  } else if (k == "nrep") {
    const auto x = nums(v);
    if (x.size() < 3) throw std::invalid_argument("nrep=N1,N2,N3");
    o.nrep = {static_cast<int>(x[0]), static_cast<int>(x[1]), static_cast<int>(x[2])};
  } else if (k == "finexc") {
    toggle(o.ifinexcgrid);
  } else if (k == "cutoff") {
    const auto x = nums(v);
    if (x.size() < 2) throw std::invalid_argument("cutoff=CUTOFF,REL_CUTOFF");
    o.cutoff = static_cast<int>(x[0]);
    o.rel_cutoff = static_cast<int>(x[1]);
  } else if (k == "moments") {
    toggle(o.imoment);
  } else if (k == "vacuum") {  // -9 -> 7 (526-560)
    const auto x = nums(v);
    auto need = [&](size_t m) {
      if (x.size() < m) throw std::invalid_argument("vacuum: " + std::to_string(m) + " value(s) needed for PBC " + o.pbcdir);
    };
    const std::string& d = o.pbcdir;
    if (d == "NONE") {
      need(1);
      o.vacsize = {x[0] / b2a, x[0] / b2a, x[0] / b2a};
    } else if (d == "X") {
      need(2);
      o.vacsize[1] = x[0] / b2a, o.vacsize[2] = x[1] / b2a;
    } else if (d == "Y") {
      need(2);
      o.vacsize[0] = x[0] / b2a, o.vacsize[2] = x[1] / b2a;
    } else if (d == "Z") {
      need(2);
      o.vacsize[0] = x[0] / b2a, o.vacsize[1] = x[1] / b2a;
    } else if (d == "XY") {
      need(1);
      o.vacsize[2] = x[0] / b2a;
    } else if (d == "XZ") {
      need(1);
      o.vacsize[1] = x[0] / b2a;
    } else if (d == "YZ") {
      need(1);
      o.vacsize[0] = x[0] / b2a;
    }
  } else if (k == "dftu") {
    toggle(o.idftplusu);
  } else if (k == "mag") {
    magnetization_menu(o, w, value, note);
  } else if (k == "printlevel") {
    o.iprintlevel = inum(v);
  } else if (k == "efield") {
    const auto x = nums(v);
    if (x.size() < 3) throw std::invalid_argument("efield=X,Y,Z");
    o.efield = {x[0], x[1], x[2]};
  } else if (k == "addedmos") {  // -9 -> 12
    o.nadded_mos = inum(v);
    if (o.nadded_mos > 0 && o.idiagot == 2) {
      add(note, "NOTE: OT is changed to diagonalization since virtual orbitals cannot be generated in the case of OT");
      o.idiagot = 1;
    }
  } else if (k == "center") {
    toggle(o.icentering);
  } else if (k == "orbene") {
    toggle(o.ioutorbene);
  } else if (k == "sbas") {
    toggle(o.ioutsbas);
  } else if (k == "ksbas") {
    toggle(o.ioutksbas);
  } else if (k == "hyperfine") {
    toggle(o.ihyperfine);
  } else if (k == "cdft") {  // -9 -> 19 (700-725)
    o.cdft.clear();
    if (v.empty() || v == "0") return;
    for (const std::string& g : split(v, '|')) {
      const auto f = split(g, '/');
      if (f.size() != 3) throw std::invalid_argument("cdft=ATOMS/TYPE/TARGET|...");
      Cp2kCdftGroup cg;
      cg.atoms = str2arr(f[0]);
      check_atoms(cg.atoms);
      cg.type = inum(f[1]);
      cg.target = nums(f[2]).at(0);
      o.cdft.push_back(cg);
    }
    if (o.idiagot == 1) {
      o.idiagot = 2;
      add(note, "Note: OT has been activated because it is needed by CDFT calculation");
    }
  } else if (k == "lrigpw") {
    toggle(o.ilrigpw);
  } else if (k == "lsscf") {
    if (o.ilsscf == 0) {
      o.ilsscf = 1;
      if (o.idiagot == 2) o.idiagot = 1;
    } else {
      o.ilsscf = 0;
    }
  } else if (k == "psolver") {
    o.ipsolver = inum(v);
    determine_vacuumsize(o, w);
  } else if (k == "dipcorr") {
    o.idipcorr = inum(v);
  } else if (k == "pdos") {
    toggle(o.iprtpdos);
  } else if (k == "gcscf") {  // -9 -> 25 (767-784)
    if (o.igcscf == 1) {
      o.igcscf = 0;
    } else {
      o.igcscf = 1;
      o.ismear = 1;
      o.ismeartype = 1;
      o.idiagot = 1;
      o.imixing = 4;
      o.icentering = 1;
      o.isccs = 2;
      o.t_smear = 300;
      o.pbcdir = "XYZ";
      o.nadded_mos = nadded_default(w);
    }
  } else if (k == "structfile") {
    toggle(o.istructfile);
  } else if (!k.empty()) {
    throw std::invalid_argument("cp2k: unknown key " + k);
  }
}

void cp2k_apply_all(Cp2kOptions& o, const Wavefunction& w, const std::string& keys, std::string* note) {
  for (const std::string& kv : split(keys, ';')) {
    const size_t e = kv.find('=');
    cp2k_apply(o, w, kv.substr(0, e), e == std::string::npos ? "" : kv.substr(e + 1), note);
  }
}

std::string cp2k_text(const Wavefunction& w, const Cp2kOptions& o0, const std::string& out_path, std::string* note) {
  Cp2kOptions o = o0;
  cp2k_init_kinds(o, w);
  const int ncenter = w.natoms();
  if (static_cast<int>(o.atmkind.size()) != ncenter) throw std::invalid_argument("cp2k: kind table does not match the atoms");
  const bool iconvtest = contains(out_path, "cutconv.inp");
  const bool ikpconvtest = !iconvtest && contains(out_path, "kpconv.inp");
  const int iprintlevel = o.iprintlevel ? *o.iprintlevel : iconvtest ? 2 : 1;
  const int ioptmethod = o.ioptmethod ? *o.ioptmethod : ncenter > 500 ? 2 : 1;
  const int netchg = o.netchg ? *o.netchg : default_netchg(w);
  const int multispin = o.multispin ? *o.multispin : default_multispin(w);
  const int ifPBC = w.cell.dims;
  const std::string& method = o.method;
  const std::string& PBCdir = o.pbcdir;
  const int itask = o.itask, ibas = o.ibas, iGAPW = o.igapw;
  const bool gamma = gamma_only(o);
  const bool xas = itask == 15 || !o.xas_atoms.empty();  // itask==15.or.allocated(XASatm)
  const bool open = openshell(o, multispin);
  const bool isolated = ifPBC == 0 || PBCdir == "NONE";
  const std::string m3 = method.substr(0, std::min<size_t>(3, method.size()));
  const bool semiemp = m3 == "GFN" || method == "PM6" || method == "SCC-DFTB";
  // PROJECT and the restart file names: the original reuses c200tmp for the input file's name when -9 -> 30 is on
  // (1465), so WFN_RESTART_FILE_NAME (1796) and the .tdwfn line (3027) name the input file instead of the project;
  // openMTF uses the project name (bug of the original, P6-R ledger).
  const std::string proj = path_stem(out_path);
  std::string kindnameXAS;
  if (!o.xas_atoms.empty()) kindnameXAS = pad(atom_name(w.atoms.at(U(o.xas_atoms[0] - 1))) + "x", 8);
  auto force_task = [&] { return itask >= 2 && itask <= 8; };
  std::string t;
  auto L = [&](const std::string& s) { t += s + "\n"; };

  L("#Generated by Multiwfn (http://sobereva.com/multiwfn)");
  L("&GLOBAL");
  L("  PROJECT " + proj);
  if (o.idiaglib == 2) L("  PREFERRED_DIAG_LIBRARY ELPA #Library for diagonalization");
  if (o.idiaglib == 3) L("  PREFERRED_DIAG_LIBRARY SL #Library for diagonalization");
  if (iprintlevel == 0) L("  PRINT_LEVEL SILENT");
  if (iprintlevel == 1) L("  PRINT_LEVEL LOW");
  if (iprintlevel == 2) L("  PRINT_LEVEL MEDIUM");
  if (iprintlevel == 3) L("  PRINT_LEVEL HIGH");
  if (itask == 1 || itask == 15) L("  RUN_TYPE ENERGY");
  if (itask == 2) L("  RUN_TYPE ENERGY_FORCE");
  if (itask == 3) L("  RUN_TYPE GEO_OPT");
  if (itask == 4) L("  RUN_TYPE CELL_OPT");
  if (itask == 5) L("  RUN_TYPE VIBRATIONAL_ANALYSIS");
  if (itask == 6) L("  RUN_TYPE MD");
  if (itask == 7) L("  RUN_TYPE GEO_OPT");
  if (itask == 8) L("  RUN_TYPE BAND");
  if (itask == 9 || itask == 10) L("  RUN_TYPE LR");
  if (itask == 11) L("  RUN_TYPE BSSE");
  if (itask == 13) L("  RUN_TYPE RT_PROPAGATION");
  if (itask == 14) L("  RUN_TYPE PINT");
  L("&END GLOBAL");
  L("");
  L("&FORCE_EVAL");
  L(method == "FIST" ? "  METHOD FIST" : "  METHOD Quickstep");

  L("  &SUBSYS");
  const bool rep = o.nrep[0] != 1 || o.nrep[1] != 1 || o.nrep[2] != 1;
  const std::string repstr = I(o.nrep[0], 3) + I(o.nrep[1], 3) + I(o.nrep[2], 3);
  if (rep || o.icentering == 1 || method == "FIST" || o.istructfile == 1) {
    L("    &TOPOLOGY");
    if (rep) L("      MULTIPLE_UNIT_CELL" + repstr);
    if (o.icentering == 1 && o.ikeepcell == 0) {
      L("      &CENTER_COORDINATES #Centering atoms in the box");
      L("      &END CENTER_COORDINATES");
    }
    if (o.istructfile == 1) {
      const std::string& fn = w.source_path;
      auto tail = [&](size_t m) { return fn.size() >= m ? fn.substr(fn.size() - m) : std::string(); };
      const std::string e3 = tail(3);
      if (e3 == "xyz" || e3 == "XYZ") L("      COORD_FILE_FORMAT XYZ #The format of the file providing coordinates");
      else if (e3 == "pdb" || e3 == "PDB") L("      COORD_FILE_FORMAT PDB #The format of the file providing coordinates");
      else if (e3 == "cif" || e3 == "CIF") L("      COORD_FILE_FORMAT CIF #The format of the file providing coordinates");
      else if (e3 == "gro" || e3 == "GRO") L("      COORD_FILE_FORMAT G96 #The format of the file providing coordinates");
      else if (tail(7) == "restart") L("      COORD_FILE_FORMAT CP2K #The format of the file providing coordinates");
      else L("      COORD_FILE_FORMAT ? #The format of the file providing coordinates");
      const size_t ip = fn.rfind('.');
      L("      COORD_FILE_NAME " + path_stem(fn) + (ip == std::string::npos ? std::string() : rtrim(fn.substr(ip))));
    }
    if (method == "FIST") {
      L("      #CONN_FILE_FORMAT PSF #Determining connectivity from topology file rather than automatic generating");
      L("      #CONN_FILE_NAME foo.psf");
      if (o.istructfile == 0) {
        L("      #COORD_FILE_FORMAT PDB #The format of the file providing coordinates");
        L("      #COORD_FILE_NAME foo.pdb");
      }
      L("      #&DUMP_PSF #Dumping the .psf file containing connectivity");
      L("      #&END DUMP_PSF");
      L("      #&DUMP_PDB #Dumping .pdb file at starting geometry");
      L("      #  CHARGE_BETA #Write atomic charges to beta field");
      L("      #&END DUMP_PDB");
    }
    L("    &END TOPOLOGY");
  }

  // ---- &CELL (1485-1550)
  Cell cell = w.cell;  // cellv1..3 of the original (init_PBC's temporary vectors for 1D/2D cells)
  init_pbc_cell(cell);
  std::array<Vec3, 3> cp = cell.v;  // cellv1/2/3_pseudo
  const Extent ext = extents(w);
  const double xdist = ext.x + 2 * o.vacsize[0], ydist = ext.y + 2 * o.vacsize[1], zdist = ext.z + 2 * o.vacsize[2];
  L("    &CELL");
  if (o.ikeepcell == 0) {
    const Vec3 X{xdist, 0, 0}, Y{0, ydist, 0}, Z{0, 0, zdist};
    if (PBCdir == "NONE") {
      if (o.ipsolver == 4) {
        const double tmp = std::max(std::max(xdist, ydist), zdist);
        cp = {Vec3{tmp, 0, 0}, Vec3{0, tmp, 0}, Vec3{0, 0, tmp}};
      } else {
        cp = {X, Y, Z};
      }
    } else if (PBCdir == "X") {
      cp[1] = Y, cp[2] = Z;
    } else if (PBCdir == "Y") {
      cp[0] = X, cp[2] = Z;
    } else if (PBCdir == "Z") {
      cp[0] = X, cp[1] = Y;
    } else if (PBCdir == "XY") {
      cp[2] = Z;
    } else if (PBCdir == "XZ") {
      cp[1] = Y;
    } else if (PBCdir == "YZ") {
      cp[0] = X;
    } else if (PBCdir == "XYZ") {
      if (ifPBC == 0) {
        cp = {X, Y, Z};
      } else if (ifPBC == 1) {
        cp[1] = Y, cp[2] = Z;
        add(note, "Note: The translation vector in your input file is assumed to correspond to X direction, the cell sizes of Y and Z are automatically determined");
      } else if (ifPBC == 2) {
        cp[2] = Z;
        add(note, "Note: The translation vectors in your input file are assumed to correspond to the directions in XY plane, the cell size of Z is automatically determined");
      }
    }
  }
  auto vec3f = [](const Vec3& v, int wd, int d) { return fmt_F(v[0] * b2a, wd, d) + fmt_F(v[1] * b2a, wd, d) + fmt_F(v[2] * b2a, wd, d); };
  L("      A" + vec3f(cp[0], 15, 8));
  L("      B" + vec3f(cp[1], 15, 8));
  L("      C" + vec3f(cp[2], 15, 8));
  if (o.ipsolver == 1) {
    L("      PERIODIC XYZ #Direction(s) of applied PBC (geometry aspect)");
    if (PBCdir != "XYZ") add(note, "Note: PERIODIC in the generated input file is changed to XYZ since current PSOLVER is PERIODIC");
  } else {
    L("      PERIODIC " + PBCdir + " #Direction(s) of applied PBC (geometry aspect)");
  }
  if (rep) L("      MULTIPLE_UNIT_CELL" + repstr);
  L("    &END CELL");

  // ---- &COORD
  if (o.istructfile == 0) {
    L("    &COORD");
    for (int i = 0; i < ncenter; ++i) {
      const Atom& a = w.atoms[U(i)];
      const bool x = xas && std::find(o.xas_atoms.begin(), o.xas_atoms.end(), i + 1) != o.xas_atoms.end();
      const std::string nm = x ? kindnameXAS : pad(o.kindname[U(o.atmkind[U(i)] - 1)], 8);
      L("      " + nm + vec3f(a.xyz_bohr, 14, 8));
    }
    L("    &END COORD");
    if (itask == 6) {
      L("#   &VELOCITY #You can set initial atomic velocities in this section");
      L("#   &END VELOCITY");
    }
  }

  // ---- &KIND (1573-1681)
  const int nkind = static_cast<int>(o.kindname.size());
  if (!semiemp && method != "FIST") {
    const int ntime = itask == 11 ? 2 : 1;
    for (int itime = 1; itime <= ntime; ++itime) {
      for (int ik = 1; ik <= nkind; ++ik) {
        if (std::count(o.atmkind.begin(), o.atmkind.end(), ik) == 0) continue;
        const std::string kn = rtrim(o.kindname[U(ik - 1)]);
        const int ie = o.kindeleidx[U(ik - 1)];
        L("    &KIND " + kn + (itime == 2 ? "_ghost" : ""));
        L("      ELEMENT " + ind2name(ie));
        const std::string q = "-q" + std::to_string(nval(ie));
        if (ibas == 19) {
          L("      BASIS_SET def2-QZVP");
          L("      BASIS_SET RI_AUX RI-5Z");
        } else if (ibas == 20) {
          L("      BASIS_SET cc-DZ");
          L("      BASIS_SET RI_AUX RI_DZ");
        } else if (ibas == 21) {
          L("      BASIS_SET cc-TZ");
          L("      BASIS_SET RI_AUX RI_TZ");
        } else if (ibas == 22) {
          L("      BASIS_SET cc-QZ");
          L("      BASIS_SET RI_AUX RI_QZ");
        } else {
          static const std::vector<std::pair<int, const char*>> basname = {
              {-1, "SZV-GTH"}, {-2, "DZVP-GTH"}, {-3, "TZVP-GTH"}, {-4, "TZV2P-GTH"}, {-5, "QZV2P-GTH"},
              {-6, "QZV3P-GTH"}, {1, "SZV-MOLOPT-SR-GTH"}, {2, "DZVP-MOLOPT-SR-GTH"}, {3, "TZVP-MOLOPT-GTH"},
              {4, "TZV2P-MOLOPT-GTH"}, {5, "TZV2PX-MOLOPT-GTH"}, {7, "ccGRB-D"}, {8, "ccGRB-T"}, {9, "ccGRB-Q"},
              {10, "6-31G*"}, {11, "6-311G**"}, {12, "Ahlrichs-def2-TZVP"}, {13, "pob-TZVP"}, {14, "pob-DZVP-rev2"},
              {15, "pob-TZVP-rev2"}, {16, "Ahlrichs-def2-QZVP"}};
          std::string bn;
          for (const auto& p : basname)
            if (p.first == ibas) bn = p.second;
          if ((ibas >= -6 && ibas <= -1) || (ibas >= 1 && ibas <= 5) || ibas == 7 || ibas == 8 || ibas == 9)
            L("      BASIS_SET " + bn + q);
          else
            L("      BASIS_SET " + bn);
        }
        if (contains(method, "ADMM")) {
          if (iGAPW == 1) L("      BASIS_SET AUX_FIT pob-DZVP-rev2");
          else L("      BASIS_SET AUX_FIT admm-dzp" + q);
        }
        if (o.ilrigpw == 1) L("      BASIS_SET LRI_AUX LRI-DZVP-MOLOPT-GTH-MEDIUM");
        if (iGAPW == 0) {
          if (method == "Pade") L("      POTENTIAL GTH-PADE");
          else if (method == "BP") L("      POTENTIAL GTH-BP");
          else if (method == "BLYP" || method == "B3LYP") L("      POTENTIAL GTH-BLYP");
          else if (contains(method, "MP2")) L("      POTENTIAL GTH-HF");
          else if (contains(method, "revDSD-PBEP86")) L("      POTENTIAL GTH-PBE0" + q);
          else L("      POTENTIAL GTH-PBE");
        } else {
          L("      POTENTIAL ALL");
        }
        if (itime == 2 && itask == 11) L("      GHOST");
        if (o.idftplusu == 1) {
          auto plusu = [&](const char* c, int l) {
            L(std::string("      ") + c + "&DFT_PLUS_U");
            L(std::string("      ") + c + (c[0] ? "  " : "  ") + "L " + std::to_string(l) +
              " #Quantum number of angular momentum the atomic orbitals to +U. 0=s, 1=p, 2=d, 3=f");
            L(std::string("      ") + c + "  U_MINUS_J [eV] 2.0 #Effective on-site Coulomb interaction parameter U(eff) = U - J");
            L(std::string("      ") + c + "&END DFT_PLUS_U");
          };
          if ((ie >= 57 && ie <= 70) || (ie >= 89 && ie <= 102)) plusu("", 3);
          else if ((ie >= 21 && ie <= 30) || (ie >= 39 && ie <= 48) || (ie >= 71 && ie <= 80)) plusu("", 2);
          else if ((ie >= 5 && ie <= 9) || (ie >= 13 && ie <= 17) || (ie >= 31 && ie <= 35) || (ie >= 49 && ie <= 53) ||
                   (ie >= 81 && ie <= 85))
            plusu("#", 1);
          else if ((ie >= 3 && ie <= 4) || (ie >= 11 && ie <= 12) || (ie >= 19 && ie <= 20) || (ie >= 37 && ie <= 38) ||
                   (ie >= 55 && ie <= 56) || (ie >= 87 && ie <= 88))
            plusu("#", 0);
        }
        if (o.kindmag[U(ik - 1)] != 0) L("      MAGNETIZATION" + fmt_F(o.kindmag[U(ik - 1)], 6, 2));
        L("    &END KIND");
      }
      if (xas) {
        L("    &KIND " + kindnameXAS + " #For atom to be excited in XAS task");
        L("      ELEMENT " + atom_name(w.atoms.at(U(o.xas_atoms[0] - 1))));
        if (o.igw2x == 1) {
          L("      BASIS_SET pcseg-3");
          if (itask == 15) L("      BASIS_SET AUX_FIT admm-3");
        } else {
          L("      BASIS_SET pcseg-2");
          if (itask == 15) L("      BASIS_SET AUX_FIT admm-2");
        }
        L("      POTENTIAL ALL");
        L("    &END KIND");
      }
    }
  }
  L("  &END SUBSYS");

  if (method == "FIST") {  // ---- &MM (1686-1745)
    L("");
    L("  #Ref: https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/MM/FORCEFIELD.html");
    for (const char* s :
         {"  &MM", "    &FORCEFIELD", "      &SPLINE",
          "        #EMAX_SPLINE 5.0 #Maximum value of the potential up to which splines will be constructed, in Hartree",
          "        #RCUT_NB 12.0 #Cutoff radius for nonbonded interactions, overrides that specified in potential definitions and is global for all potentials",
          "      &END SPLINE", "      IGNORE_MISSING_CRITICAL_PARAMS F", "      #PARM_FILE_NAME sobereva.prm", "      #PARMTYPE CHM",
          "      #&CHARGE", "      #  ATOM X", "      #  CHARGE 0.0", "      #&END CHARGE", "      #&BOND", "      #  ATOMS X X",
          "      #  KIND HARMONIC", "      #  R0 [angstrom] 0.0", "      #  K [angstrom^-2kcalmol] 0.0", "      #&END BOND",
          "      #&BEND", "      #  ATOMS X X X", "      #  KIND HARMONIC", "      #  THETA0 [deg] 0.0",
          "      #  K [rad^-2kcalmol] 0.0", "      #&END BEND", "      #&NONBONDED", "      #  &LENNARD-JONES",
          "      #    ATOMS X X", "      #    EPSILON [kcalmol]  0.0", "      #    SIGMA   [angstrom] 0.0",
          "      #    RCUT    [angstrom] 12.0", "      #  &END LENNARD-JONES", "      #&END NONBONDED", "    &END FORCEFIELD",
          "    #&PRINT", "    #  &FF_INFO #Print employed forcefield parameters, missing non-critical parameters, atomic charges, etc.",
          "    #    SPLINE_INFO F", "    #  &END FF_INFO", "    #&END PRINT", "    &POISSON", "      &EWALD"})
      L(s);
    if (PBCdir == "NONE") {
      L("        EWALD_TYPE NONE");
    } else {
      L("        EWALD_TYPE SPME");
      const long long g1 = static_cast<long long>(std::ceil(cp[0][0] * o.nrep[0] * b2a));
      const long long g2 = static_cast<long long>(std::ceil(cp[1][1] * o.nrep[1] * b2a));
      const long long g3 = static_cast<long long>(std::ceil(cp[2][2] * o.nrep[2] * b2a));
      L("        GMAX" + I(g1, 4) + I(g2, 4) + I(g3, 4) + " #Number of grid points for Ewald/SPME in each direction");
    }
    L("      &END EWALD");
    L("    &END POISSON");
    L("  &END MM");
  } else {
    // ---- &DFT (1749-1835)
    L("");
    L("  &DFT");
    if (!semiemp) {
      if (ibas < 0) L("    BASIS_SET_FILE_NAME  GTH_BASIS_SETS");
      else if (ibas <= 5) L("    BASIS_SET_FILE_NAME  BASIS_MOLOPT");
      else if (ibas == 7 || ibas == 8 || ibas == 9) L("    BASIS_SET_FILE_NAME  BASIS_ccGRB_UZH");
      else if (ibas == 10 || ibas == 11 || ibas == 12 || ibas == 16) L("    BASIS_SET_FILE_NAME  EMSL_BASIS_SETS");
      else if (ibas == 13 || ibas == 14 || ibas == 15 || (contains(method, "ADMM") && iGAPW == 1)) L("    BASIS_SET_FILE_NAME  BASIS_pob");
      else if (ibas == 19) L("    BASIS_SET_FILE_NAME  BASIS_def2_QZVP_RI_ALL");
      else if (ibas == 20 || ibas == 21 || ibas == 22) L("    BASIS_SET_FILE_NAME  BASIS_RI_cc-TZ");
      if (contains(method, "ADMM") && iGAPW == 0) L("    BASIS_SET_FILE_NAME  BASIS_ADMM_UZH");
      if (o.ilrigpw == 1) L("    BASIS_SET_FILE_NAME  BASIS_LRIGPW_AUXMOLOPT");
      if (xas) {
        L("    BASIS_SET_FILE_NAME  pcseg");
        L("    BASIS_SET_FILE_NAME  pcseg-admm");
        if (itask == 15) L("    AUTO_BASIS RI_XAS MEDIUM #Generate auxiliary basis set for XAS");
      }
      if (contains(method, "MP2")) L("    POTENTIAL_FILE_NAME  HF_POTENTIALS");
      else if (contains(method, "revDSD-PBEP86")) L("    POTENTIAL_FILE_NAME  POTENTIAL_UZH");
      else L("    POTENTIAL_FILE_NAME  POTENTIAL");
      if (o.irihfx == 1) L("    AUTO_BASIS RI_HFX MEDIUM");
    }
    if (o.irihfx == 1) L("    SORT_BASIS EXP");
    const std::string wext = gamma ? ".wfn" : ".kp";
    L(std::string(o.ihfx == 1 ? "    " : "#   ") + "WFN_RESTART_FILE_NAME " + proj + "-RESTART" + wext);
    L("    CHARGE" + I(netchg, 5) + " #Net charge");
    L("    MULTIPLICITY" + I(multispin, 5) + " #Spin multiplicity");
    if (open) L("    UKS");
    if (o.efield[0] != 0 || o.efield[1] != 0 || o.efield[2] != 0) {
      const double mag = std::sqrt(o.efield[0] * o.efield[0] + o.efield[1] * o.efield[1] + o.efield[2] * o.efield[2]);
      const std::string sec = isolated ? "EFIELD" : "PERIODIC_EFIELD";
      L("    &" + sec);
      L("      INTENSITY" + fmt_F(mag, 12, 6));
      L("      POLARISATION" + fmt_F(o.efield[0] / mag, 12, 6) + fmt_F(o.efield[1] / mag, 12, 6) + fmt_F(o.efield[2] / mag, 12, 6));
      L("    &END " + sec);
    }
    if (ikpconvtest) {
      L("    &KPOINTS");
      L("      SCHEME MONKHORST-PACK kp_test");
      L("    &END KPOINTS");
    } else if (!gamma) {
      L("    &KPOINTS");
      L("      SCHEME MONKHORST-PACK" + I(o.kpoint[0], 3) + I(o.kpoint[1], 3) + I(o.kpoint[2], 3));
      L("    &END KPOINTS");
    }
    if (o.idftplusu == 1) L("    PLUS_U_METHOD MULLIKEN #The method used in DFT+U. Can also be Lowdin");
    if (o.itddft == 1 && force_task()) {
      L("    &EXCITED_STATES");
      L("      STATE" + I(itask == 2 ? o.istate_force : -o.istate_force, 5) +
        " #For which excited state the force will be evaluated. Negative value indicates state following");
      L("    &END EXCITED_STATES");
    }

    // ---- &QS (1837-1968)
    L("    &QS");
    if (o.ilsscf == 1) L("      LS_SCF #Use linear scaling self consistent field method");
    double eps_scf, eps_def;
    if (itask == 1 && o.itddft == 0) {
      eps_scf = 5e-6, eps_def = 1e-11;
      if (o.iwfc == 1) eps_scf = 1e-6, eps_def = 1e-12;
    } else if (itask == 5 || itask == 9 || itask == 10 || ((itask == 2 || itask == 3 || itask == 4 || itask == 7) && o.itightopt == 1)) {
      eps_scf = 1e-7, eps_def = 1e-14;
    } else if (itask == 6 || itask == 14) {
      eps_scf = 1e-5, eps_def = 1e-10;
    } else {
      eps_scf = 1e-6, eps_def = 1e-12;
    }
    L("      EPS_DEFAULT" + fmt_1PE(eps_def, 8, 1, 2) + " #Set all EPS_xxx to values such that the energy will be correct up to this value");
    if (o.irihfx == 1) {
      L("      EPS_PGF_ORB 1E-5");
    } else if (o.ihfx == 1 || method == "RI-(EXX+RPA)@PBE" || contains(method, "GW")) {
      L("      EPS_PGF_ORB 1E-7 #If warning \"Kohn Sham matrix not 100% occupied\" occurs and meantime calculation is obviously problematic, decrease it");
    }
    if (itask >= 3 && itask <= 8) {
      L("      EXTRAPOLATION ASPC #Extrapolation method of wavefunction during geometry change. ASPC is default, GEXT_PROJ, PS, etc. can also be used");
      L("      EXTRAPOLATION_ORDER 3 #Order of ASPC, GEXT_PROJ, and PS extrapolations. 3 is default");
    }
    if (method == "GFN1-xTB") {
      L("      METHOD xTB");
      L("      &xTB");
      if (PBCdir != "NONE") L("        DO_EWALD T");
      L("        CHECK_ATOMIC_CHARGES F #xTB calculation often crashes without setting this to false");
      L("      &END xTB");
    } else if (method == "GFN2-xTB") {
      for (const char* s : {"      METHOD xTB", "      &xTB", "        GFN_TYPE TBLITE", "        &TBLITE", "          METHOD GFN2",
                            "        &END TBLITE", "      &END xTB"})
        L(s);
    } else if (method == "GFN0-xTB") {
      for (const char* s : {"      METHOD xTB", "      &xTB", "        GFN_TYPE 0", "      &END xTB"}) L(s);
    } else if (method == "PM6") {
      L("      METHOD PM6");
      if (ifPBC > 0) {
        L("      &SE");
        L("        PERIODIC EWALD");
        L("      &END SE");
      }
    } else if (method == "SCC-DFTB") {
      L("      METHOD DFTB");
      L("      &DFTB");
      L("        SELF_CONSISTENT  T");
      L("        DISPERSION       T");
      if (PBCdir != "NONE") L("        DO_EWALD         T");
      for (const char* s : {"        &PARAMETER", "          PARAM_FILE_PATH  DFTB/scc", "          PARAM_FILE_NAME  scc_parameter",
                            "          UFF_FORCE_FIELD  uff_table", "        &END PARAMETER", "      &END DFTB"})
        L(s);
    } else if (iGAPW == 1 || xas) {
      L("      METHOD GAPW");
    } else if (o.ilrigpw == 1) {
      L("      METHOD LRIGPW");
      L("      &LRIGPW");
      L("        LRI_OVERLAP_MATRIX AUTOSELECT #Choose automatically for each pair whether to calculate the inverse or pseudoinverse");
      L("      &END LRIGPW");
    }
    const int ncdft = static_cast<int>(o.cdft.size());
    if (ncdft > 0) {
      L("      &CDFT #Set parameters of constrained DFT");
      L("        TYPE_OF_CONSTRAINT Hirshfeld #Type of weighting function for constraint");
      L("        ATOMIC_CHARGES F #Print atomic CDFT charges during iterations");
      std::string s = "        STRENGTH";
      for (int g = 0; g < ncdft; ++g) s += " 0";
      L(s + " #Initial Lagrangian multipliers");
      s = "        TARGET";
      for (const auto& g : o.cdft) s += fmt_F(g.target, 10, 3);
      L(s + " #Constraint target values");
      for (int g = 0; g < ncdft; ++g) {
        const auto& cg = o.cdft[U(g)];
        L("        &ATOM_GROUP #CDFT group" + I(g + 1, 3));
        L("          #Indices of the atoms involved in the constraint");
        t += cp2k_list(cg.atoms, "          ", "ATOMS");
        L("          #Coefficients of the atoms involved in the constraint");
        s = "          COEFF";
        for (size_t i = 0; i < cg.atoms.size(); ++i) s += " 1";
        L(s);
        if (cg.type == 1) L("          CONSTRAINT_TYPE ALPHA #Type of constraint");
        if (cg.type == 2) L("          CONSTRAINT_TYPE BETA #Type of constraint");
        if (cg.type == 3) L("          CONSTRAINT_TYPE CHARGE #Type of constraint");
        if (cg.type == 4) L("          CONSTRAINT_TYPE MAGNETIZATION #Type of constraint");
        L("        &END ATOM_GROUP");
      }
      for (const char* x : {"        #&DUMMY_ATOMS #No constraint applied but calculate charges", "        #  ATOMS ...",
                            "        #&END DUMMY_ATOMS", "        &OUTER_SCF #Method of optimizing Lagrangian multiplier",
                            "          TYPE CDFT_CONSTRAINT #Kind of outer SCF is CDFT",
                            "          EPS_SCF 1E-3 #Convergence threshold Lagrangian multiplier"})
        L(x);
      L(ncdft == 1 ? "          OPTIMIZER SECANT" : "          OPTIMIZER NEWTON_LS #Newton's method with backtracking line search");
      for (const char* x : {"          #STEP_SIZE 0.1 #Initial step size used in optimizer", "        &END OUTER_SCF",
                            "        &HIRSHFELD_CONSTRAINT",
                            "          SHAPE_FUNCTION DENSITY #Use atomic density expanded by multiple Gaussians for Hirshfeld partitioning",
                            "        &END HIRSHFELD_CONSTRAINT", "      &END CDFT"})
        L(x);
    }
    L("    &END QS");

    // ---- &POISSON (1970-2010)
    L("    &POISSON");
    if (method == "PM6") {
      if (PBCdir != "NONE") {
        L("      &EWALD");
        L("        &MULTIPOLES");
        L("          MAX_MULTIPOLE_EXPANSION QUADRUPOLE");
        L("        &END MULTIPOLES");
        L("        EWALD_TYPE EWALD");
        long long g[3];
        for (int c = 0; c < 3; ++c) {
          g[c] = std::llround(cp[U(c)][U(c)] * o.nrep[U(c)] * b2a);
          if (g[c] % 2 == 0) g[c] += 1;
        }
        L("        GMAX" + I(g[0], 4) + I(g[1], 4) + I(g[2], 4));
        L("      &END EWALD");
      }
    } else if (method == "SCC-DFTB") {
      if (PBCdir != "NONE") {
        L("      &EWALD");
        L("        EWALD_TYPE SPME");
        long long g[3];
        for (int c = 0; c < 3; ++c) g[c] = 2 * std::llround(cp[U(c)][U(c)] * o.nrep[U(c)] * b2a);
        L("        GMAX" + I(g[0], 4) + I(g[1], 4) + I(g[2], 4));
        L("      &END EWALD");
      }
    } else {
      L(o.ipsolver == 1 ? std::string("      PERIODIC XYZ #Direction(s) of PBC for calculating electrostatics")
                        : "      PERIODIC " + PBCdir + " #Direction(s) of PBC for calculating electrostatics");
      if (o.ipsolver == 1) L("      PSOLVER PERIODIC #The way to solve Poisson equation");
      if (o.ipsolver == 2) L("      PSOLVER ANALYTIC #The way to solve Poisson equation");
      if (o.ipsolver == 3) L("      PSOLVER MT #The way to solve Poisson equation");
      if (o.ipsolver == 4) L("      PSOLVER WAVELET #The way to solve Poisson equation");
    }
    L("    &END POISSON");

    if (contains(method, "ADMM")) {  // (2012-2039)
      L("    &AUXILIARY_DENSITY_MATRIX_METHOD");
      if (o.irihfx == 1) {
        L("      ADMM_TYPE ADMMS #Best choice for RI-HFX with ADMM");
      } else {
        L("      METHOD BASIS_PROJECTION #Method used for wavefunction fitting");
        if (o.itddft == 1) L("      ADMM_PURIFICATION_METHOD NONE #NONE is the only choice for TDDFT with ADMM");
        else if (itask == 15) L("      ADMM_PURIFICATION_METHOD NONE");
        else if (o.idiagot == 1) L("      ADMM_PURIFICATION_METHOD NONE");
        else L("      ADMM_PURIFICATION_METHOD MO_DIAG");
      }
      if (o.itddft == 1 && contains(method, "_ADMM")) {
        L("      EXCH_SCALING_MODEL NONE");
        L(method == "B3LYP_ADMM" || method == "BHandHLYP_ADMM" ? "      EXCH_CORRECTION_FUNC BECKE88X" : "      EXCH_CORRECTION_FUNC PBEX");
      }
      L("    &END AUXILIARY_DENSITY_MATRIX_METHOD");
    }

    // trunc_rad (2202-2216): spacing of the planes of the cell actually used, in Angstrom
    std::array<Vec3, 3> cr = cp;
    for (int c = 0; c < 3; ++c)
      for (auto& x : cr[U(c)]) x = x * o.nrep[U(c)];
    const double d1 = cellplane_spacing(cr, 0, 0, 1), d2 = cellplane_spacing(cr, 0, 1, 0), d3 = cellplane_spacing(cr, 1, 0, 0);
    const double trunc_rad = std::min(std::min(d1, d2), d3) / 2.01;
    const double trunc_rad_kp = std::min(std::min(d1 * o.kpoint[0], d2 * o.kpoint[1]), d3 * o.kpoint[2]) / 2.01;
    auto cutoff_line = [&](const std::string& ind, double r, const char* cmt) {
      if (r > 6) L(ind + "CUTOFF_RADIUS 6.0 #Cutoff radius (Angstrom) for " + cmt);
      else L(ind + "CUTOFF_RADIUS" + fmt_F(r, 8, 4) + " #Cutoff radius (Angstrom) for " + cmt);
    };

    if (!(method == "PM6" || m3 == "GFN" || method == "SCC-DFTB")) {
      // ---- &XC (2041-2458)
      L("    &XC");
      auto xcf = [&](std::initializer_list<const char*> body) {
        L("      &XC_FUNCTIONAL");
        for (const char* s : body) L(s);
        L("      &END XC_FUNCTIONAL");
      };
      if (contains(method, "LIBXC")) {
        L("      &XC_FUNCTIONAL");
        auto pair = [&](const char* x, const char* c) {
          L(std::string("        &") + x);
          L(std::string("        &END ") + x);
          if (c) {
            L(std::string("        &") + c);
            L(std::string("        &END ") + c);
          }
        };
        if (method == "B97M-rV_LIBXC") pair("MGGA_XC_B97M_V", nullptr);
        else if (method == "MN15L_LIBXC") pair("MGGA_X_MN15_L", "MGGA_C_MN15_L");
        else if (method == "SCAN_LIBXC") pair("MGGA_X_SCAN", "MGGA_C_SCAN");
        else if (method == "r2SCAN_LIBXC") pair("MGGA_X_R2SCAN", "MGGA_C_R2SCAN");
        else if (method == "RPBE_LIBXC") pair("GGA_X_RPBE", "GGA_C_PBE");
        else if (method == "TPSS_LIBXC") pair("MGGA_X_TPSS", "MGGA_C_TPSS");
        else if (method == "revTPSS_LIBXC") pair("MGGA_X_REVTPSS", "MGGA_C_REVTPSS");
        else if (method == "HLE17_LIBXC") pair("MGGA_XC_HLE17", nullptr);
        L("      &END XC_FUNCTIONAL");
      } else if (contains(method, "PBE0")) {
        xcf({"        &PBE", "          SCALE_X 0.75", "          SCALE_C 1.0", "        &END PBE"});
      } else if (contains(method, "PBEh")) {
        L("      &XC_FUNCTIONAL");
        L("        &PBE");
        L("          SCALE_X" + fmt_F((100 - o.pbeh_hfx) / 100, 10, 5));
        L("        &END PBE");
        L("      &END XC_FUNCTIONAL");
      } else if (contains(method, "B3LYP")) {
        xcf({"        &LYP", "          SCALE_C 0.81", "        &END", "        &BECKE88", "          SCALE_X 0.72", "        &END",
             "        &VWN", "          FUNCTIONAL_TYPE VWN3 #Gaussian's B3LYP definition", "          SCALE_C 0.19", "        &END",
             "        &XALPHA", "          SCALE_X 0.08", "        &END"});
      } else if (contains(method, "BHandHLYP")) {
        xcf({"        &HYB_GGA_XC_BHANDHLYP", "        &END HYB_GGA_XC_BHANDHLYP"});
      } else if (contains(method, "GW@MN15L")) {
        xcf({"        &MGGA_X_MN15_L", "        &END MGGA_X_MN15_L", "        &MGGA_C_MN15_L", "        &END MGGA_C_MN15_L"});
      } else if (contains(method, "M06-2X")) {
        xcf({"        &HYB_MGGA_X_M06_2X", "        &END HYB_MGGA_X_M06_2X", "        &MGGA_C_M06_2X", "        &END MGGA_C_M06_2X"});
      } else if (method == "revPBE" || method == "PBEsol") {
        L("      &XC_FUNCTIONAL");
        L("        &PBE");
        if (method == "revPBE") L("          PARAMETRIZATION REVPBE");
        if (method == "PBEsol") L("          PARAMETRIZATION PBESOL");
        L("        &END PBE");
        L("      &END XC_FUNCTIONAL");
      } else if (contains(method, "HSE")) {
        xcf({"        &XWPBE", "          SCALE_X -0.25", "          SCALE_X0 1.0", "          OMEGA 0.11", "        &END XWPBE",
             "        &PBE", "          SCALE_X 0.0", "          SCALE_C 1.0", "        &END PBE"});
      } else if (contains(method, "MP2")) {
        L("      &XC_FUNCTIONAL NONE");
        L("      &END XC_FUNCTIONAL");
      } else if (method == "RI-(EXX+RPA)@PBE") {
        L("      &XC_FUNCTIONAL PBE");
        L("      &END XC_FUNCTIONAL");
      } else if (contains(method, "B2PLYP")) {
        xcf({"        &LYP", "          SCALE_C  0.73", "        &END", "        &BECKE88", "          SCALE_X  0.47", "        &END"});
      } else if (contains(method, "B2GP-PLYP")) {
        xcf({"        &LYP", "          SCALE_C  0.64", "        &END", "        &BECKE88", "          SCALE_X  0.35", "        &END"});
      } else if (contains(method, "DSD-BLYP")) {
        xcf({"        &LYP", "          SCALE_C  0.69", "        &END", "        &BECKE88", "          SCALE_X  0.31", "        &END"});
      } else if (contains(method, "revDSD-PBEP86")) {
        xcf({"        &GGA_X_PBE", "          SCALE 0.31", "        &END", "        &P86C", "          SCALE_C 0.4296", "        &END"});
      } else {
        L("      &XC_FUNCTIONAL " + method);
        L("      &END XC_FUNCTIONAL");
      }

      if (o.ihfx == 1) {  // (2218-2299)
        L("      &HF");
        if (contains(method, "PBE0") || contains(method, "HSE")) L("        FRACTION 0.25 #HF composition");
        if (contains(method, "B3LYP")) L("        FRACTION 0.2 #HF composition");
        if (contains(method, "BHandHLYP")) L("        FRACTION 0.5 #HF composition");
        if (contains(method, "PBEh")) L("        FRACTION" + fmt_F(o.pbeh_hfx / 100, 10, 5) + " #HF composition");
        if (contains(method, "M06-2X")) L("        FRACTION 0.54 #HF composition");
        if (contains(method, "MP2")) L("        FRACTION 1.0 #HF composition");
        if (contains(method, "B2PLYP")) L("        FRACTION 0.53 #HF composition");
        if (contains(method, "B2GP-PLYP")) L("        FRACTION 0.65 #HF composition");
        if (contains(method, "DSD-BLYP")) L("        FRACTION 0.69 #HF composition");
        if (contains(method, "revDSD-PBEP86")) L("        FRACTION 0.69 #HF composition");
        L("        &SCREENING");
        L(o.iwfc == 1 ? "          EPS_SCHWARZ 1E-7 #The larger the value, the lower the cost and lower the accuracy"
                      : "          EPS_SCHWARZ 1E-6 #The larger the value, the lower the cost and lower the accuracy");
        if (o.irihfx == 0)
          L("          SCREEN_ON_INITIAL_P T #Screening ERI based on initial density matrix, need to provide wavefunction restart file");
        L("        &END SCREENING");
        if (PBCdir != "NONE") {
          L("        &INTERACTION_POTENTIAL");
          if (contains(method, "HSE")) {
            L("          POTENTIAL_TYPE SHORTRANGE");
            L("          OMEGA 0.11");
          } else {
            L("          POTENTIAL_TYPE TRUNCATED");
          }
          cutoff_line("          ", gamma ? trunc_rad : trunc_rad_kp, "1/r Coulomb operator");
          L("        &END INTERACTION_POTENTIAL");
        } else if (contains(method, "HSE")) {
          L("        &INTERACTION_POTENTIAL");
          L("          POTENTIAL_TYPE SHORTRANGE");
          L("          OMEGA 0.11");
          L("        &END INTERACTION_POTENTIAL");
        }
        if (o.irihfx == 0) {
          L("        &MEMORY");
          L("          MAX_MEMORY 3000 #Memory(MB) per MPI process for calculating HF exchange");
          L("          EPS_STORAGE_SCALING 0.1");
          L("        &END MEMORY");
          L("      &END HF");
        } else {
          L("        &RI #Activate and set RI-HFX");
          L("          KP_NGROUPS 1 #Number of MPI subgroup. Larger leads to evidently faster calculation but takes more memory. Total MPI ranks must be divisible by this");
          if (gamma && !isolated) {
            L("          RI_METRIC TRUNCATED #Type of RI metric operator");
            L("          CUTOFF_RADIUS 1.5 #Cutoff radius (in Angstrom) for truncated RI Coulomb operator");
          } else {
            L("          RI_METRIC HFX #Default, using same Coulomb operator as &INTERACTION_POTENTIAL for RI metric");
          }
          L("          KP_USE_DELTA_P T #Using incremental Fock, set to F if SCF is difficult to converge");
          L("          EPS_PGF_ORB 1E-5 #Set precision of integral tensors, the default 1E-5 is usually fine enough");
          L("          &PRINT");
          L("            KP_RI_MEMORY_ESTIMATE T #Show rough upper amount of memory per MPI rank before SCF");
          L("            KP_RI_PROGRESS_BAR T #Monitor progress of SCF iteration");
          L("          &END PRINT");
          L("        &END RI");
          L("      &END HF");
        }
      }

      if (o.iwfc == 1) {  // (2301-2386)
        L("      &WF_CORRELATION");
        if (method == "RI-(EXX+RPA)@PBE" || contains(method, "GW")) {
          L("        &RI_RPA");
          if (contains(method, "GW")) {
            L(isolated ? "          QUADRATURE_POINTS  60  #Number of quadrature points for the numerical integration in the GW"
                       : "          QUADRATURE_POINTS  100  #Number of quadrature points for the numerical integration in the GW");
          } else {
            L("          QUADRATURE_POINTS  10  #Number of quadrature points for the numerical integration in the RI-RPA method");
            L("          MINIMAX  #Use Minimax quadrature scheme for performing the numerical integration");
          }
          for (const char* s : {"          &HF", "            FRACTION 1.0", "            &SCREENING", "              EPS_SCHWARZ 1E-7",
                                "              SCREEN_ON_INITIAL_P F", "            &END SCREENING"})
            L(s);
          if (ifPBC != 0) {
            L("            &INTERACTION_POTENTIAL");
            L("              POTENTIAL_TYPE TRUNCATED");
            cutoff_line("              ", trunc_rad, "truncated 1/r Coulomb operator");
            L("            &END INTERACTION_POTENTIAL");
          }
          L("          &END HF");
          if (contains(method, "GW")) {
            L("          &GW");
            L("            CORR_MOS_OCC   5  #Number of occupied MOs whose energies are to be corrected");
            L("            CORR_MOS_VIRT  5  #Number of virtual MOs whose energies are to be corrected");
            L("            EV_GW_ITER" + I(o.niter_evgw, 3) + "  #Maximum number of iterations for eigenvalue self-consistency of evGW");
            L("            SC_GW0_ITER" + I(o.niter_scgw0, 3) + "   #Maximum number of iterations for GW0 self-consistency of scGW0");
            L("            UPDATE_XC_ENERGY F  #If total energy will be corrected using exact exchange and the RPA correlation energy");
            L(isolated ? "            RI_SIGMA_X T  #If exchange self-energy will be calculated approximatively with RI"
                       : "            RI_SIGMA_X F  #If exchange self-energy will be calculated approximatively with RI");
            if (PBCdir == "XYZ") L("            PERIODIC_CORRECTION F  #If periodic correction scheme will be used");
            if (o.kpoint[0] > 1 || o.kpoint[1] > 1 || o.kpoint[2] > 1)
              L("            KPOINTS_SELF_ENERGY" + I(o.kpoint[0], 3) + I(o.kpoint[1], 3) + I(o.kpoint[2], 3) + "  #Number of k-points for self-energy");
            L("          &END GW");
          }
          L("        &END RI_RPA");
        } else {
          L("        &RI_MP2");
          L("        &END RI_MP2");
          if (contains(method, "SCS-MP2")) {
            L("        SCALE_S 1.2");
            L("        SCALE_T 0.3333333");
          } else if (contains(method, "B2PLYP")) {
            L("        SCALE_S 0.27");
            L("        SCALE_T 0.27");
          } else if (contains(method, "B2GP-PLYP")) {
            L("        SCALE_S 0.36");
            L("        SCALE_T 0.36");
          } else if (contains(method, "DSD-BLYP")) {
            L("        SCALE_S 0.46");
            L("        SCALE_T 0.37");
          } else if (contains(method, "revDSD-PBEP86")) {
            L("        SCALE_S 0.5785");
            L("        SCALE_T 0.0799");
          }
        }
        for (const char* s : {"        &INTEGRALS", "          &WFC_GPW", "            CUTOFF      300", "            REL_CUTOFF  50",
                              "            EPS_FILTER  1E-12", "            EPS_GRID    1E-8", "          &END WFC_GPW", "        &END INTEGRALS",
                              "        MEMORY    3000 #Maximum allowed total memory usage (MB) during wavefunction-based correlation",
                              "        GROUP_SIZE  1 #Default. Also known as NUMBER_PROC", "      &END WF_CORRELATION"})
          L(s);
      }

      if (o.idispcorr > 0 || method == "BEEFVDW") {  // (2388-2452)
        L("      &VDW_POTENTIAL");
        const int id = o.idispcorr;
        if (id == 1 || id == 2 || id == 3) {
          L("        POTENTIAL_TYPE PAIR_POTENTIAL");
          L("        &PAIR_POTENTIAL");
          if (id != 3) L("          PARAMETER_FILE_NAME dftd3.dat");
          if (id == 1) L("          TYPE DFTD3");
          if (id == 2) L("          TYPE DFTD3(BJ)");
          if (id == 3) L("          TYPE DFTD4");
          if (method == "BP") L("          REFERENCE_FUNCTIONAL BP86");
          else if (method == "MN15L_LIBXC") L("          REFERENCE_FUNCTIONAL MN15L");
          else if (method == "SCAN_LIBXC") L("          REFERENCE_FUNCTIONAL SCAN");
          else if (method == "RPBE_LIBXC") L("          REFERENCE_FUNCTIONAL RPBE");
          else if (method == "TPSS_LIBXC") L("          REFERENCE_FUNCTIONAL TPSS");
          else if (method == "revTPSS_LIBXC") L("          REFERENCE_FUNCTIONAL revTPSS");
          else if (method == "HLE17_LIBXC") L("          REFERENCE_FUNCTIONAL HLE17");
          else if (method == "r2SCAN_LIBXC") L("          REFERENCE_FUNCTIONAL r2scan");
          else if (contains(method, "B2PLYP")) L("          REFERENCE_FUNCTIONAL B2PLYP");
          else if (contains(method, "B2GP-PLYP")) L("          REFERENCE_FUNCTIONAL B2GPPLYP");
          else if (contains(method, "DSD-BLYP")) L("          REFERENCE_FUNCTIONAL DSD-BLYP");
          else if (contains(method, "revDSD-PBEP86")) L("          D3BJ_SCALING 0.4377,0,0,5.5 #s6,a1,s8,a2");
          else {
            std::string c = method;
            const size_t ip = c.find("_ADMM");
            if (ip != std::string::npos) c.erase(ip, 5);
            L("          REFERENCE_FUNCTIONAL " + c);
          }
          if (id != 3) L("          #CALCULATE_C9_TERM T #Calculate C9-related three-body term, more accurate for large system");
          L("        &END PAIR_POTENTIAL");
        } else if (id == 5 || method == "BEEFVDW") {
          L("        POTENTIAL_TYPE NON_LOCAL");
          L("        &NON_LOCAL");
          if (id == 5) {
            L("          TYPE RVV10");
            if (method == "B97M-rV_LIBXC") {
              L("          PARAMETERS 6.0 0.01");
            } else {
              L("    #The default rVV10 b and C parameters are given below. They should be replaced by proper values for current XC functional");
              L("          PARAMETERS 6.3 9.3E-3");
            }
            L("          KERNEL_FILE_NAME rVV10_kernel_table.dat");
          } else if (method == "BEEFVDW") {
            L("          TYPE LMKLL");
            L("          KERNEL_FILE_NAME vdW_kernel_table.dat");
          }
          L("        &END NON_LOCAL");
        }
        L("      &END VDW_POTENTIAL");
      }
      if (o.ifinexcgrid == 1) {
        L("      &XC_GRID");
        L("        USE_FINER_GRID T #Use finer grid for calculating XC");
        L("      &END XC_GRID");
      }
      L("    &END XC");
    }

    // ---- &MGRID (2461-2475)
    if (!semiemp) {
      L("    &MGRID");
      if (iconvtest) {
        L("      CUTOFF LT_cutoff");
        L("      REL_CUTOFF LT_rel_cutoff");
      } else {
        L("      CUTOFF" + I(o.cutoff, 5));
        L("      REL_CUTOFF" + I(o.rel_cutoff, 4));
      }
      if (ibas == 3 || ibas == 4 || ibas == 5) L("      NGRIDS 5 #The number of multigrids to use. 5 is optimal for MOLOPT-GTH basis sets");
      L("    &END MGRID");
    }

    // ---- &SCF or &LS_SCF (2477-2633)
    const std::string epsscf = fmt_1PE(eps_scf, 8, 1, 2);
    if (o.ilsscf == 1) {
      for (const char* s : {"    &LS_SCF", "      PURIFICATION_METHOD TRS4  #Scheme used to purify Kohn-Sham matrix into density matrix",
                            "      #DYNAMIC_THRESHOLD T  #Should the threshold for the purification be chosen dynamically",
                            "      EPS_FILTER 1E-7  #Threshold used to determine sparsity and thus speed and accuracy",
                            "      EPS_SCF    5E-6  #Target accuracy for SCF convergence in terms of change of total energy per electron",
                            "      MAX_SCF 40  #Maximum number of SCF iteration to be performed",
                            "      S_PRECONDITIONER ATOMIC  #Preconditions S with some appropriate form. The default ATOMIC is suitable for most cases",
                            "      #MIXING_FRACTION 0.45  #Fraction of mixing new density matrix. A value smaller than the default 0.45 may stablize SCF convergence",
                            "      #MU -0.15  #Chemical potential in a.u., does not need to set if using TRS4", "    &END LS_SCF"})
        L(s);
    } else {
      L("    &SCF");
      if (method != "GFN0-xTB") {
        if (iconvtest) L("      MAX_SCF 1");
        else if (o.idiagot == 1) L("      MAX_SCF 128");
        else {
          if (o.iouterscf == 0) L("      MAX_SCF 200 #Should be set to a small value (e.g. 20) if enabling outer SCF");
          if (o.iouterscf == 1) L("      MAX_SCF 25 #Maximum number of steps of inner SCF");
        }
        if (o.imixing == 1) {
          L("      MAX_DIIS 7 #Maximum number of DIIS vectors to be used");
          L("      EPS_DIIS 0.3 #Threshold on the convergence to start using DIAG/DIIS");
        }
        if (o.iouterscf == 0) L("      EPS_SCF" + epsscf + " #Convergence threshold of density matrix during SCF");
        else if (o.iouterscf == 1) L("      EPS_SCF" + epsscf + " #Convergence threshold of density matrix of inner SCF");
        L(std::string(o.ihfx == 1 ? "      " : "#     ") + "SCF_GUESS RESTART #Use wavefunction from WFN_RESTART_FILE_NAME file as initial guess");
        L("#     IGNORE_CONVERGENCE_FAILURE #Continue calculation even if SCF not converged");
        if (o.idiagot == 1) {
          L("      &DIAGONALIZATION");
          L("        ALGORITHM STANDARD #Algorithm for diagonalization");
          L("      &END DIAGONALIZATION");
        } else if (o.idiagot == 2) {
          L("      &OT");
          if (semiemp) L("        PRECONDITIONER FULL_SINGLE_INVERSE");
          else if (ncenter < 300 || iGAPW == 1 || itask == 15)
            L("        PRECONDITIONER FULL_ALL #Usually best but expensive for large system. Cheaper: FULL_SINGLE_INVERSE and FULL_KINETIC");
          else
            L("        PRECONDITIONER FULL_KINETIC #FULL_SINGLE_INVERSE is also worth to try. FULL_ALL is better but quite expensive for large system");
          L("        MINIMIZER DIIS #CG is worth to consider in difficult cases");
          L("        LINESEARCH 2PNT #1D line search algorithm for CG. 2PNT is default. 3PNT is more expensive but may be better. GOLD is best but very expensive");
          if (ncdft > 0 || ibas == 13 || ibas == 14 || ibas == 15) L("        ALGORITHM IRAC #Algorithm of OT. Can be STRICT (default) or IRAC");
          else L("        ALGORITHM STRICT #Algorithm of OT. Can be STRICT (default) or IRAC");
          L("      &END OT");
          if (o.iouterscf == 0) {
            L("      #Uncomment following lines can enable outer SCF, important for difficult convergence case");
            L("      #&OUTER_SCF");
            L("      #  MAX_SCF 20 #Maximum number of steps of outer SCF");
            L("      #  EPS_SCF" + epsscf + " #Convergence threshold of outer SCF");
            L("      #&END OUTER_SCF");
          } else if (o.iouterscf == 1) {
            L("      &OUTER_SCF");
            L("        MAX_SCF 20 #Maximum number of steps of outer SCF");
            L("        EPS_SCF" + epsscf + " #Convergence threshold of outer SCF");
            L("      &END OUTER_SCF");
          }
        }
      }
      if (o.idiagot == 1) {
        if (method != "GFN0-xTB") {
          L("      &MIXING #How to mix old and new density matrices");
          if (o.imixing == 1) {
            L("        METHOD DIRECT_P_MIXING");
            L(method == "GFN2-xTB" ? "        ALPHA 0.2 #Default. Mixing 20% of new density matrix with the old one"
                                   : "        ALPHA 0.4 #Default. Mixing 40% of new density matrix with the old one");
          } else if (o.imixing == 2) {
            L("        METHOD BROYDEN_MIXING");
            L("        ALPHA 0.4 #Default. Mixing 40% of new density matrix with the old one");
            L("        NBROYDEN 8 #Default is 4. Number of previous steps stored for the actual mixing scheme");
          } else if (o.imixing == 3) {
            L("        METHOD PULAY_MIXING");
            L("        NPULAY 8 #Default is 4. Number of previous steps stored for the actual mixing scheme");
          } else if (o.imixing == 4) {
            L("        METHOD NEW_PULAY_MIXING");
            L("        NPULAY 8 #Default is 4. Number of previous steps stored for the actual mixing scheme");
            L("        QK 3.0 # in Bohr^-1. Control parameter in the denominator of the Kerker preconditioner");
            L("        QKAPPA 0.25 # in Bohr^-1. Control parameter in the numerator and the denominator of the Pulay metric and the Kerker preconditioner");
            L("        QM 0.75 # in Bohr^-1. Control parameter in the numerator of the Pulay metric");
          } else if (o.imixing == 5) {
            L("        METHOD KERKER_MIXING");
          }
          L("      &END MIXING");
        }
        if (o.ismear == 1) {
          L("      &SMEAR");
          if (o.ismeartype == 1) L("        METHOD FERMI_DIRAC");
          if (o.ismeartype == 2) L("        METHOD GAUSSIAN");
          if (o.ismeartype == 3) L("        METHOD METHFESSEL_PAXTON");
          if (o.ismeartype == 4) L("        METHOD MARZARI_VANDERBILT");
          if (o.ismeartype == 1) L("        ELECTRONIC_TEMPERATURE" + fmt_F(o.t_smear, 8, 1) + " #Electronic temperature of Fermi-Dirac smearing in K");
          else L("        SIGMA [eV]" + fmt_F(o.t_smear * 8.6173e-5, 8, 4) + " #Smearing width sigma");
          L("      &END SMEAR");
        }
        if (o.nadded_mos != 0) {
          if (open) L("      ADDED_MOS" + I(o.nadded_mos, 6) + I(o.nadded_mos, 6) + " #Number of virtual MOs to solve for alpha and beta spins");
          else L("      ADDED_MOS" + I(o.nadded_mos, 6) + " #Number of virtual MOs to solve");
        }
      }
      if (o.igcscf == 1) {
        L("      &GCE #Grand canonical SCF");
        L("        MIXING_COEF 0.3 #Proportion of target work function mixed with the work function of previous SCF");
        L("        TARGET_WORKFUNCTION [eV] 4.5 #Target work function");
        L("      &END GCE");
      }
      L("      &PRINT");
      if (itask == 5 || itask == 6 || itask == 14) {
        L("        &RESTART OFF #Do not generate wfn file to suppress meaningless I/O cost");
        L("        &END RESTART");
      } else {
        L("        &RESTART #Note: Use \"&RESTART OFF\" can prevent generating .wfn file");
        L("          BACKUP_COPIES 0 #Maximum number of backup copies of wfn file. 0 means never");
        L("        &END RESTART");
      }
      if (itask == 6 && o.inoscfinfo == 1) {
        L("        &PROGRAM_RUN_INFO");
        L("          &EACH");
        L("            MD 0 #Frequency of printing SCF process during MD. 0 means never");
        L("          &END EACH");
        L("        &END PROGRAM_RUN_INFO");
      }
      L("      &END PRINT");
      L("    &END SCF");
    }

    // ---- FORCE_EVAL/DFT/PRINT (2635-2803)
    if (o.imolden == 1 || o.ioutsbas == 1 || o.ioutksbas == 1 || o.ioutcube > 0 || o.iatomcharge > 0 || itask == 5 || o.imoment == 1 ||
        o.ihyperfine == 1 || o.ioutorbene == 1 || o.isccs != 0 || o.idftplusu == 1 || o.iprtpdos == 1) {
      L("    &PRINT");
      if (o.ioutsbas == 1) {
        L("      &S_CSR_WRITE #Exporting .csr file containing overlap matrix");
        L("        REAL_SPACE T #Print the overlap matrix in real-space instead of k-space");
        L("        UPPER_TRIANGULAR T #Print the matrix in upper triangular form");
        L("        THRESHOLD 0 #Threshold on the absolute value of the elements to be printed out");
        L("      &END S_CSR_WRITE");
      }
      if (o.ioutksbas == 1) {
        L("      &KS_CSR_WRITE #Exporting .csr file containing Kohn-Sham matrix");
        L("        REAL_SPACE T #Print the Kohn-Sham matrix in real-space instead of k-space");
        L("        UPPER_TRIANGULAR T #Print the matrix in upper triangular form");
        L("        THRESHOLD 0 #Threshold on the absolute value of the elements to be printed out");
        L("      &END KS_CSR_WRITE");
      }
      if (o.ioutorbene == 1) {
        L("      &MO");
        L("        ENERGIES T #Print orbital energies");
        L("        OCCUPATION_NUMBERS T #Print orbital occupation numbers");
        L("        COEFFICIENTS F #Print orbital coefficients");
        L("        #MO_INDEX_RANGE" + I(1, 6) + I(std::llround(std::max(w.n_alpha(), w.n_beta())), 6));
        L("        &EACH");
        L("          QS_SCF 0");
        L("        &END EACH");
        L("      &END MO");
      }
      if (o.imolden == 1) {
        if (gamma) {
          L("      &MO_MOLDEN #Exporting .molden file containing wavefunction information");
          L("        NDIGITS 9 #Output orbital coefficients if absolute value is larger than 1E-9");
          if (!isolated) L("        WRITE_CELL T #Write cell information");
          L("        WRITE_PSEUDO T #Write number of valence electrons of atoms");
          L("      &END MO_MOLDEN");
        } else {
          L("      &MO_KP");
          L("        NDIGITS 9");
          L("        UNIT ANGSTROM");
          L("      &END MO_KP");
        }
      }
      if (o.idftplusu == 1) {
        for (const char* s : {"      #Uncomment following lines can print occupation for which +U is applied when PRINT_LEVEL is medium",
                              "      #&PLUS_U", "      #  &EACH", "      #    QS_SCF 1", "      #  &END EACH", "      #&END PLUS_U"})
          L(s);
      }
      auto cube = [&](const char* nm) {
        L(std::string("      &") + nm);
        L("        STRIDE 1 #Stride of exported cube file");
        L(std::string("      &END ") + nm);
      };
      if (o.ioutcube == 1) cube("E_DENSITY_CUBE");
      else if (o.ioutcube == 2) cube("ELF_CUBE");
      else if (o.ioutcube == 3) cube("V_XC_CUBE");
      else if (o.ioutcube == 4) cube("V_HARTREE_CUBE");
      else if (o.ioutcube == 5) cube("EFIELD_CUBE");
      else if (o.ioutcube == 6) {
        L("      &MO_CUBES");
        L("        STRIDE 1 #Stride of exported cube file");
        L("        NHOMO" + I(o.nhomo, 6));
        L("        NLUMO" + I(o.nlumo, 6));
        L("      &END MO_CUBES");
      } else if (o.ioutcube == 7) {
        cube("E_DENSITY_CUBE");
        cube("V_HARTREE_CUBE");
      }
      if (o.iatomcharge == 1) {
        L("      &MULLIKEN");
        L("        PRINT_ALL F #If T, then printing full net AO and overlap population matrix");
        L("      &END MULLIKEN");
      } else if (o.iatomcharge == 2) {
        L("      &LOWDIN");
        L("        PRINT_ALL F #If T, then printing full net AO and overlap population matrix");
        L("      &END LOWDIN");
      } else if (o.iatomcharge == 3 || o.iatomcharge == 4) {
        L("      &HIRSHFELD");
        L("        SHAPE_FUNCTION DENSITY");
        if (o.iatomcharge == 4) L("        SELF_CONSISTENT T");
        L("      &END HIRSHFELD");
      } else if (o.iatomcharge == 5) {
        L("      &VORONOI");
        L("        VORONOI_RADII Covalent");
        L("      &END VORONOI");
      }
      if (o.ihyperfine == 1) {
        L("      &HYPERFINE_COUPLING_TENSOR");
        L("      &END HYPERFINE_COUPLING_TENSOR");
      }
      if ((itask == 5 && gamma) || o.imoment == 1) {
        L("      &MOMENTS");
        if (isolated) {
          L("        PERIODIC F #Use Berry phase formula (T) or simple operator (F), the latter normally applies to isolated systems");
          L("        MAGNETIC F #If also printing magnetic moments. Can only be used for isolated systems");
          L("        REFERENCE COM #Reference point for calculating electric moment. COM=center of mass");
          L("        MAX_MOMENT 1 #Maximum order of moments to be calculated. 1/2/3: Dipole/Quadrupole/Octapole moments. Up to 5");
        } else {
          L("        PERIODIC T #Use Berry phase formula (T) or simple operator (F), the latter normally applies to isolated systems");
        }
        if (itask == 13) {
          L("        FILENAME electric");
          L("        COMMON_ITERATION_LEVELS 5");
        }
        L("      &END MOMENTS");
      }
      if (o.isccs != 0) {
        for (const char* s : {"      @IF 1 #Printing SCCS information in each SCF iteration", "      &SCCS", "        &EACH",
                              "          QS_SCF 1", "        &END EACH",
                              "        &POLARISATION_CHARGE_DENSITY #Output cube file of polarization charge density", "          &EACH",
                              "            QS_SCF 0", "          &END EACH", "          STRIDE 2", "        &END POLARISATION_CHARGE_DENSITY",
                              "        &DIELECTRIC_FUNCTION #Output cube file of dielectric function", "          &EACH",
                              "            QS_SCF 0", "          &END EACH", "          STRIDE 2", "        &END DIELECTRIC_FUNCTION",
                              "      &END SCCS", "      @ENDIF"})
          L(s);
      }
      if (o.iprtpdos == 1) {
        for (const char* s : {"      &DOS", "        NLUMO 20 #Number of unoccupied orbitals to include in (P)DOS",
                              "        DELTA_E 0.0005 #Grid spacing of broadended curve (Hartree)", "        &CURVE #Output (P)DOS curve files",
                              "          ENERGY_UNIT eV #Unit of the (P)DOS energy axis",
                              "          ENERGY_ZERO AUTO #Reference energy of (P)DOS, can be explicitly set as ABSOLUTE, FERMI, HOCO",
                              "          &BROADEN", "            WIDTH [eV] 0.1 #FWHM of broadened peak", "          &END BROADEN",
                              "        &END CURVE", "        &PDOS", "          COMPONENTS T #Decompose DOS as contributions from individual angular moments",
                              "        &END PDOS", "      &END DOS"})
          L(s);
      }
      L("    &END PRINT");
    }
    if (o.isccs != 0) {  // (2804-2834)
      for (const char* s : {"    &SCCS", "      ALPHA [mN/m] 57.2", "      BETA [GPa] -0.5", "      GAMMA [mN/m] 0.0",
                            "      DIELECTRIC_CONSTANT 78.36", "      EPS_SCF 0.2 #SCCS is activated only if SCF iteration is converged to this threshold"})
        L(s);
      L(o.igcscf == 0 ? "      EPS_SCCS 1E-6 #Requested accuracy for convergence of polarization charge density iteration"
                      : "      EPS_SCCS 1E-8 #Requested accuracy for convergence of polarization charge density iteration");
      L("      MAX_ITER 150 #Maximum number of polarization charge density iterations");
      L("      DERIVATIVE_METHOD CD5 #Method for calculation of numerical derivatives. Can be FFT, CD3, CD5, CD7");
      if (o.isccs == 1) {
        for (const char* s : {"      METHOD ANDREUSSI", "      &ANDREUSSI", "        RHO_MIN 0.0001841", "        RHO_MAX 0.0013604", "      &END ANDREUSSI"})
          L(s);
      } else if (o.isccs == 2) {
        for (const char* s : {"      METHOD SAA_ANDREUSSI", "      &SAA_ANDREUSSI", "        RHO_MIN 0.0001841", "        RHO_MAX 0.0013604",
                              "        R_SOLV 2.6", "        F0 0.65", "      &END SAA_ANDREUSSI"})
          L(s);
      }
      L("    &END SCCS");
    }
    if (o.idipcorr > 0) {
      L("    SURFACE_DIPOLE_CORRECTION T");
      if (o.idipcorr == 1) L("    SURF_DIP_DIR X");
      if (o.idipcorr == 2) L("    SURF_DIP_DIR Y");
      if (o.idipcorr == 3) L("    SURF_DIP_DIR Z");
    }
    if (itask == 13) {
      for (const char* s : {"    &REAL_TIME_PROPAGATION",
                            "      INITIAL_WFN SCF_WFN #Initial wavefunction used for propagation is obtained by SCF. Can also be RESTART_WFN and RT_RESTART",
                            "      EPS_ITER 1E-7 #Convergence criterion for the self consistent propagator loop. This is default value",
                            "      MAX_ITER 50 #Maximal number of iterations for the self consistent propagator loop",
                            "      APPLY_DELTA_PULSE #Applying a delta kick to the initial wavefunction",
                            "      DELTA_PULSE_DIRECTION 0 0 1 #Direction of the applied electric field", "      &PRINT", "        &RESTART",
                            "          BACKUP_COPIES 0 #Never generate backed up .rtpwfn files", "        &END RESTART", "      &END PRINT",
                            "    &END REAL_TIME_PROPAGATION"})
        L(s);
    }
    if (itask == 15) {  // (2855-2908)
      L("    &XAS_TDP");
      L("      GRID " + kindnameXAS + " 150 200");
      L("      ENERGY_RANGE 30 #The energy range in eV for which excitations are considered");
      L("      &DONOR_STATES");
      L("        DEFINE_EXCITED BY_INDEX");
      t += cp2k_list(o.xas_atoms, "        ", "ATOM_LIST");
      std::string s = "        STATE_TYPES";
      for (size_t i = 0; i < o.xas_atoms.size(); ++i) s += " 1S";
      L(s + " #Types of orbitals that are excited");
      if (o.igw2x == 1) {
        L("        LOCALIZE #Perform orbital localization before searching potential donor states");
        L("        N_SEARCH 1");
      } else {
        L("        N_SEARCH -1 #-1 means searching donor orbitals from all occupied orbitals from low to high energy");
        L("        #LOCALIZE #Perform orbital localization before searching potential donor states");
      }
      L("      &END DONOR_STATES");
      L("      &KERNEL");
      L("        RI_REGION 2.0");
      L("        &XC_FUNCTIONAL PBE");
      L("          &PBE");
      L("            SCALE_X" + fmt_F((100 - o.pbeh_hfx) / 100, 10, 5));
      L("          &END PBE");
      L("        &END XC_FUNCTIONAL");
      L("        &EXACT_EXCHANGE");
      L("          FRACTION " + fmt_F(o.pbeh_hfx / 100, 10, 5) + " #HF composition");
      if (PBCdir != "NONE") {
        L("          POTENTIAL_TYPE TRUNCATED");
        cutoff_line("          ", trunc_rad, "truncated 1/r Coulomb operator");
      }
      L("        &END EXACT_EXCHANGE");
      L("      &END KERNEL");
      if (o.ixas_soc == 1) {
        if (open) {
          L("      EXCITATIONS OS_SPIN_CONS #Spin-conserving excitations on top of open-shell ground state");
          L("      EXCITATIONS OS_SPIN_FLIP #Spin-flip excitation on top of open-shell ground state");
        } else {
          L("      EXCITATIONS RCS_SINGLET #Calculate singlet excitation on top of restricted closed-shell ground state");
          L("      EXCITATIONS RCS_TRIPLET #Calculate triplet excitation on top of restricted closed-shell ground state");
        }
        L("      SOC #Consider spin-orbit coupling");
      }
      if (o.igw2x == 1) {
        L("      &GW2X #Enable GW2X correction");
        L("      &END GW2X");
      }
    }
    if (o.igcscf == 1) {  // (2910-2917)
      L("    &PLANAR_COUNTER_CHARGE #Parameters of planar counter charge density with Gaussian distribution");
      // 2912 uses the loaded cellv3(3) (init_PBC's temporary unit vector for 1D/2D systems, zero for isolated ones), not
      // the cell written above; openMTF uses the written cell (bug of the original, P6-R ledger). Identical for 3D cells
      // written as loaded.
      const double tmpval = (cp[2][2] / 2) * b2a - ext.z / 2 * b2a - 5;
      L("      DIST_EDGE " + fmt_F(tmpval, 6, 1) + " #Distance (Angstrom) between center of the Gaussian and the cell boundary");
      L("      GAU_C 0.2 #Spread (Angstrom) of the Gaussian distribution");
      L("      PARALLEL_PLANE XY #Plane that the counter charge density is parallel to");
      L("    &END PLANAR_COUNTER_CHARGE");
    }
    L("  &END DFT");
  }

  // ---- FORCE_EVAL/PRINT, PROPERTIES, BSSE (2924-3227)
  if (itask == 2 || itask == 4 || o.inoscfinfo == 1 || method == "FIST") {
    L("  &PRINT");
    if (itask == 2) {
      L("    &FORCES ON #Print atomic forces");
      L("    &END FORCES");
    }
    if (itask == 4) {
      L("    &STRESS_TENSOR ON #Print stress tensor");
      L("    &END STRESS_TENSOR");
    }
    if (o.inoscfinfo == 1 || method == "FIST") {
      L("    &PROGRAM_RUN_INFO");
      L("      &EACH");
      L("        MD 0 #Frequency of printing evaluated energies during MD. 0 means never");
      L("      &END EACH");
      L("    &END PROGRAM_RUN_INFO");
    }
    L("  &END PRINT");
  }
  if (itask == 4 || o.ibarostat > 0) L("  STRESS_TENSOR ANALYTICAL #Compute full stress tensor analytically");
  const bool linres = (itask == 5 && o.iraman == 1) || itask == 9 || itask == 10;
  if (linres || o.itddft == 1) {
    L("  &PROPERTIES");
    if (linres) {
      L("    &LINRES #Activate linear response calculation");
      if (itask == 5) {
        L("      PRECONDITIONER FULL_ALL #Preconditioner for conjugate gradient minimization");
        L("      EPS 1E-6 #Target accuracy for the convergence of the conjugate gradient");
      } else if (itask == 9) {
        L("      PRECONDITIONER FULL_KINETIC #Preconditioner for conjugate gradient minimization");
        L("      EPS 1E-8 #Target accuracy for the convergence of the conjugate gradient");
        L("      MAX_ITER 400 #Maximum number of conjugate gradient iterations to be performed");
      } else if (itask == 10) {
        L("      PRECONDITIONER FULL_ALL #Preconditioner for conjugate gradient minimization");
        L("      EPS 1E-7 #Target accuracy for the convergence of the conjugate gradient");
        L("      MAX_ITER 100 #Maximum number of conjugate gradient iterations to be performed");
      }
      if (itask == 9) {
        for (const char* s : {"      &CURRENT",
                              "        GAUGE R_AND_STEP_FUNCTION #The gauge used to compute induced current: ATOM, R, R_AND_STEP_FUNCTION",
                              "        ORBITAL_CENTER ATOM #Orbital center: WANNIER, ATOM, BOX, COMMON",
                              "        CHI_PBC T #Calculate the succeptibility correction to the shift with PBC", "      &END CURRENT",
                              "      &LOCALIZE", "\t      MAX_ITER 20000 #Maximum number of iterations used for localization methods",
                              "\t      EPS_LOCALIZATION 1E-5 #Convergence criterion of orbital localization", "      &END LOCALIZE",
                              "      &NMR", "      #  NICS T #Calculate NICS",
                              "      #  NICS_FILE_NAME filepath #Path of the file containing NICS points coordinates", "      &END NMR"})
          L(s);
      } else if (itask == 5 || itask == 10) {
        L("      &POLAR");
        if (itask == 5) L("        DO_RAMAN T #Compute the electric-dipole--electric-dipole polarizability");
        L(isolated ? "        PERIODIC_DIPOLE_OPERATOR F #Type of dipole operator: Berry phase(T) or Local(F)"
                   : "        PERIODIC_DIPOLE_OPERATOR T #Type of dipole operator: Berry phase(T) or Local(F)");
        L("      &END POLAR");
      }
      L("    &END LINRES");
    }
    if (o.itddft == 1) {  // (2991-3157)
      L("    &TDDFPT #TDDFT calculation with Tamm-Dancoff approximation");
      L("      NSTATES" + I(o.nstates_td, 5) + " #Number of excited states to solve");
      if (o.istda == 1) {
        L("      KERNEL STDA #Using sTDA approximation");
        L("      &STDA");
        L(isolated ? "        DO_EWALD F #Use Ewald type method for periodic Coulomb interaction"
                   : "        DO_EWALD T #Use Ewald type method for periodic Coulomb interaction");
        if (contains(method, "PBE0")) L("        FRACTION 0.25 #Fraction of TB Hartree-Fock exchange to use in the kernel");
        else if (contains(method, "BHandHLYP")) L("        FRACTION 0.5 #Fraction of TB Hartree-Fock exchange to use in the kernel");
        else if (contains(method, "PBEh"))
          L("        FRACTION" + fmt_F(o.pbeh_hfx / 100, 10, 5) + " #Fraction of TB Hartree-Fock exchange to use in the kernel");
        else if (contains(method, "M06-2X")) L("        FRACTION 0.54 #Fraction of TB Hartree-Fock exchange to use in the kernel");
        else L("        FRACTION 0.2 #Fraction of TB Hartree-Fock exchange to use in the kernel");
        L("      &END STDA");
      }
      L(o.itdtriplet == 1 || o.isoctddft == 1 ? "      RKS_TRIPLETS T #If calculating triplet rather than singlet excited states"
                                               : "      RKS_TRIPLETS F #If calculating triplet rather than singlet excited states");
      L(force_task() ? "      CONVERGENCE [eV] 1E-6 #Convergence criterion of all excitation energies"
                     : "      CONVERGENCE [eV] 1E-4 #Convergence criterion of all excitation energies");
      L("      MIN_AMPLITUDE 0.01 #The smallest excitation amplitude to print");
      L("#     RESTART T #If restarting TDDFT calculation. If true, WFN_RESTART_FILE_NAME should be set to previous .tdwfn file");
      L("#     WFN_RESTART_FILE_NAME " + proj + "-RESTART.tdwfn");
      if (contains(method, "_ADMM") && force_task()) L("      ADMM_KERNEL_CORRECTION_SYMMETRIC T");
      if (PBCdir == "NONE") {
        L("      &DIPOLE_MOMENTS");
        L("        DIPOLE_FORM LENGTH");
        L("      &END DIPOLE_MOMENTS");
      }
      if (o.isoctddft == 1) {
        L("      &SOC #Consider SOC effect in TDDFT calculation");
        L("      &END SOC");
      }
      L("      &PRINT");
      L("        #&DETAILED_ENERGY #Print excitation energies at every Davidson iteration");
      L("        #&END DETAILED_ENERGY");
      if (o.isoctddft == 1) {
        L("        &SOC_PRINT");
        L("          SPLITTING #Print SOC-splitting");
        L("          SOME #Print SOC-matrix elements");
        L("        &END SOC_PRINT");
      }
      if (o.into == 1) {
        L("        &NTO_ANALYSIS #Do NTO analysis for all excited states");
        L("        &END NTO_ANALYSIS");
        L("        &MOS_MOLDEN #Output .molden file containing NTO of the \"NSTATES\"th state");
        L("          NDIGITS 9");
        L("          FILENAME NTO #Filename of NTO .molden file");
        L("        &END MOS_MOLDEN");
      }
      L("      &END PRINT");
      L("    &END TDDFPT");
    }
    L("  &END PROPERTIES");
  }
  if (itask == 11) {  // (3160-3199)
    L("");
    L("  &BSSE");
    L("    &FRAGMENT");
    t += cp2k_list(o.frag1, "      ", "LIST");
    L("    &END FRAGMENT");
    L("    &FRAGMENT");
    t += cp2k_list(o.frag2, "      ", "LIST");
    L("    &END FRAGMENT");
    auto conf = [&](const char* title, const char* glb, const char* sub, int chg, int mul) {
      L(std::string("    &CONFIGURATION # ") + title);
      L(std::string("      GLB_CONF ") + glb);
      L(std::string("      SUB_CONF ") + sub);
      L("      CHARGE" + I(chg, 3));
      L("      MULTIPLICITY " + I(mul, 3));
      L("    &END CONFIGURATION");
    };
    conf("real(A)+real(B)", "1 1", "1 1", o.frag1chg + o.frag2chg, o.totalmulti);
    conf("real(A)", "1 0", "1 0", o.frag1chg, o.frag1multi);
    conf("real(B)", "0 1", "0 1", o.frag2chg, o.frag2multi);
    conf("real(A)+ghost(B)", "1 1", "1 0", o.frag1chg, o.frag1multi);
    conf("ghost(A)+real(B)", "1 1", "0 1", o.frag2chg, o.frag2multi);
    L("  &END BSSE");
  }
  if (o.iatomcharge == 6 || o.iatomcharge == 7) {  // (3200-3226)
    L("");
    L("  &PROPERTIES");
    L("    &RESP");
    if (o.iatomcharge == 7) L("      USE_REPEAT_METHOD T");
    L("      &SPHERE_SAMPLING");
    L("        AUTO_VDW_RADII_TABLE CAMBRIDGE #vdW radii type. This is default. Can also be UFF");
    L("        AUTO_RMIN_SCALE 1.0 #Scaled factor of vdW radii determining the inner boundary of sampling");
    L("        AUTO_RMAX_SCALE 2.0 #Scaled factor of vdW radii determining the outer boundary of sampling");
    L("      &END SPHERE_SAMPLING");
    if (ifPBC > 0) {
      for (const char* s : {"      #Uncomment following lines can use slab sampling of fitting points",
                            "      #&SLAB_SAMPLING #The fitting points will sampled above a slab", "      #  RANGE 2.0 4.0", "      #  LENGTH 3.0",
                            "      #  ATOM_LIST 1..32 #List of considered atoms",
                            "      #  SURF_DIRECTION Z #What above the surface means. Can also be e.g. -Z, X, Z...", "      #&END SLAB_SAMPLING"})
        L(s);
    }
    for (const char* s : {"      &PRINT", "        &COORD_FIT_POINTS", "        &END COORD_FIT_POINTS", "        &RESP_CHARGES_TO_FILE",
                          "        &END RESP_CHARGES_TO_FILE", "      &END PRINT", "    &END RESP", "  &END PROPERTIES"})
      L(s);
  }
  L("&END FORCE_EVAL");

  // ---- &MOTION (3229-3546)
  if ((itask >= 3 && itask <= 8) || itask == 13 || itask == 14) {
    L("");
    L("&MOTION");
    auto line_search = [&](const char* ind, bool cmt) {
      L(std::string(ind) + "&CG");
      L(std::string(ind) + "  &LINE_SEARCH");
      L(std::string(ind) + (cmt ? "    TYPE 2PNT #Two-point extrapolation, cheap while acceptable. Can also be FIT, GOLD" : "    TYPE 2PNT"));
      L(std::string(ind) + "  &END LINE_SEARCH");
      L(std::string(ind) + "&END CG");
    };
    auto bfgs = [&] {
      L("    OPTIMIZER BFGS #Can also be CG (more robust for difficult cases) or LBFGS");
      L("    &BFGS");
      L("      TRUST_RADIUS 0.2 #Trust radius (maximum stepsize) in Angstrom");
      L("#     RESTART_HESSIAN T #If read initial Hessian, uncomment this line and specify the file in the next line");
      L("#     RESTART_FILE_NAME to_be_specified");
      L("    &END BFGS");
    };
    const char* maxforce = o.itightopt == 1 ? "MAX_FORCE 1E-4 #Maximum force" : "MAX_FORCE 4.5E-4 #Maximum force";
    if (itask == 3 || itask == 7) {
      L("  &GEO_OPT");
      if (itask == 3) {
        L("    TYPE MINIMIZATION #Search for minimum");
        L("    KEEP_SPACE_GROUP F #If T, then space group will be detected and preserved");
        if (ioptmethod == 1) {
          bfgs();
        } else if (ioptmethod == 2) {
          L("    OPTIMIZER LBFGS #Can also be CG (more robust for difficult cases) or BFGS");
          L("    &LBFGS");
          L("      TRUST_RADIUS 0.2 #Trust radius (maximum stepsize) in Angstrom");
          L("      MAX_H_RANK 5 #Larger values (e.g. 30) will accelerate convergence behaviour at the cost of a larger memory consumption");
          L("    &END LBFGS");
        } else if (ioptmethod == 3) {
          L("    OPTIMIZER CG #Can also be BFGS or LBFGS");
          line_search("    ", true);
        }
      } else {
        L("    TYPE TRANSITION_STATE #Optimizing TS using dimer algorithm");
        L("    OPTIMIZER CG");
        line_search("    ", false);
        L("    &TRANSITION_STATE");
        L("      &DIMER");
        L("        ANGLE_TOLERANCE [deg] 5.0 #Tolerance angle for line search performed to optimize dimer orientation");
        L("        &ROT_OPT #How to optimize dimer rotation");
        L("          OPTIMIZER CG");
        L("          MAX_ITER 200 #Maximum number of optimization steps");
        L("          MAX_DR 3E-3 #Maximum geometry change");
        L("          RMS_DR 1.5E-3 #RMS geometry change");
        L(std::string("          ") + maxforce);
        L("          RMS_FORCE 3E-4 #RMS force");
        line_search("          ", false);
        L("        &END ROT_OPT");
        L("      &END DIMER");
        L("    &END TRANSITION_STATE");
      }
      L(method == "FIST" ? "    MAX_ITER 3000 #Maximum number of geometry optimization" : "    MAX_ITER 500 #Maximum number of geometry optimization");
      L("    MAX_DR 3E-3 #Maximum geometry change");
      L("    RMS_DR 1.5E-3 #RMS geometry change");
      L(std::string("    ") + maxforce);
      L("    RMS_FORCE 3E-4 #RMS force");
      L("  &END GEO_OPT");
    } else if (itask == 4) {
      L("  &CELL_OPT");
      L("    MAX_ITER 400 #Maximum number of geometry optimization");
      if (o.iprestype == 1) {
        L("    EXTERNAL_PRESSURE" + fmt_1PE(o.piso, 13, 5, 2) + " #External pressure for cell optimization (bar)");
      } else if (o.iprestype == 2) {
        std::string s = "    EXTERNAL_PRESSURE";
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) s += fmt_1PE(o.ptens[U(i)][U(j)], 13, 5, 2);
        L(s + " #External pressure for cell optimization (bar)");
      }
      L("    CONSTRAINT " + rtrim(o.cellfix) + " #Constraint of cell length, can be: NONE, X, Y, Z, XY, XZ, YZ");
      L("    KEEP_ANGLES F #If T, then cell angles will be kepted");
      L("    KEEP_SYMMETRY F #If T, then cell symmetry specified by &CELL / SYMMETRY will be kepted");
      L("    KEEP_SPACE_GROUP F #If T, then space group will be detected and preserved");
      L("    #The following thresholds of optimization convergence are the default ones");
      L("    MAX_DR 3E-3 #Maximum geometry change");
      L("    RMS_DR 1.5E-3 #RMS geometry change");
      L(std::string("    ") + maxforce);
      L("    RMS_FORCE 3E-4 #RMS force");
      if (o.itightopt == 0) L("    PRESSURE_TOLERANCE 100 #Pressure tolerance (w.r.t EXTERNAL_PRESSURE)");
      else if (o.itightopt == 1) L("    PRESSURE_TOLERANCE 50 #Pressure tolerance (w.r.t EXTERNAL_PRESSURE)");
      if (ioptmethod == 1) {
        bfgs();
      } else if (ioptmethod == 2) {
        L("    OPTIMIZER LBFGS #Can also be CG (more robust for difficult cases) or BFGS");
      } else if (ioptmethod == 3) {
        L("    OPTIMIZER CG #Can also be BFGS or LBFGS");
        line_search("    ", true);
      }
      L("  &END CELL_OPT");
    } else if (itask == 8) {
      L("  &BAND");
      L("    K_SPRING 0.05 #Spring constant");
      L("    BAND_TYPE CI-NEB #The type of BAND calculation");
      L("    NUMBER_OF_REPLICA 10 #The number of replica to use in the BAND");
      L("    NPROC_REP 1 #The number of processors to be used per replica");
      if (ifPBC == 0) {
        L("    ALIGN_FRAMES T #Enables the alignment of the frames at the beginning of the BAND calculation");
        L("    ROTATE_FRAMES T #Compute at each BAND step the RMSD and rotate the frames in order to minimize it");
      } else {
        L("    ALIGN_FRAMES F #Enables the alignment of the frames at the beginning of the BAND calculation");
        L("    ROTATE_FRAMES F #Compute at each BAND step the RMSD and rotate the frames in order to minimize it");
      }
      for (const char* s :
           {"    &CI_NEB", "      NSTEPS_IT  5 #The number of steps of IT-NEB to perform before switching on CI-NEB", "    &END",
            "    &OPTIMIZE_BAND", "      OPTIMIZE_END_POINTS F #If also optimizing the end points of the band",
            "      &DIIS #Parameters of optimizing band via DIIS method", "        MAX_STEPS 300 #Maximum number of optimization steps",
            "        MAX_STEPSIZE 2.0 #Maximum stepsize used for the line search, may be reduced to stabilize line search for difficult initial geometries",
            "      &END DIIS", "    &END OPTIMIZE_BAND", "    &PROGRAM_RUN_INFO #Print basic information during running the BAND task",
            "      INITIAL_CONFIGURATION_INFO F #If printing details of constructing initial configurations",
            "      PLOT_REL_ENERGY F #If plotting relative energy variation along path at each step", "    &END PROGRAM_RUN_INFO",
            "    &CONVERGENCE_INFO #Print convergence criteria during the BAND run in [proj]-BAND**.out files", "    &END CONVERGENCE_INFO",
            "    &CONVERGENCE_CONTROL #Setup parameters to control the convergence criteria for BAND", "      MAX_DR 2E-4",
            "      MAX_FORCE 4.5E-4", "      RMS_DR 1E-4", "      RMS_FORCE 3E-4", "    &END CONVERGENCE_CONTROL",
            "    #Specify coordinates of reactant and product structures, and possibly one or more intermediate structure(s) between them",
            "    &REPLICA", "      COORD_FILE_NAME reactant.xyz", "    &END", "    &REPLICA", "      COORD_FILE_NAME intermediate.xyz", "    &END",
            "    &REPLICA", "      COORD_FILE_NAME product.xyz", "    &END", "  &END BAND"})
        L(s);
    } else if (itask == 6 || itask == 13) {
      L("  &MD");
      const int th = o.ithermostat, ba = o.ibarostat;
      if (th == 0 && ba == 0) L("    ENSEMBLE NVE");
      else if (th > 1 && ba == 0) L("    ENSEMBLE NVT");
      else if (th == 0) {
        if (ba == 1) L("    ENSEMBLE NPE_F");
        if (ba == 2) L("    ENSEMBLE NPE_I");
      } else if (th > 1) {
        if (ba == 1) L("    ENSEMBLE NPT_F");
        if (ba == 2) L("    ENSEMBLE NPT_I");
      }
      if (itask == 6) {
        L("    STEPS 200 #Number of steps to run");
        L("    TIMESTEP 1.0 #Step size in fs. Decrease it properly for high temperature simulation");
      } else {
        L("    STEPS 20000 #Number of steps to run");
        L("    TIMESTEP 0.025 #Step size in fs");
      }
      L("    TEMPERATURE 298.15 #Initial and maintained temperature (K)");
      L("#   COMVEL_TOL 0 #Uncomment this can remove translation motion of center-of-mass every step");
      if (isolated) {
        L("#   ANGVEL_TOL 0 #Uncomment this can remove overall rotation every step");
        L("    ANGVEL_ZERO T #Eliminate overall rotation component from initial velocity");
      }
      if (th > 0) {
        L("    &THERMOSTAT");
        if (th == 1) {
          L("      TYPE AD_LANGEVIN");
        } else if (th == 2) {
          L("      TYPE CSVR");
          L("      &CSVR");
          L("        TIMECON 200 #Time constant in fs. Smaller/larger results in stronger/weaker temperature coupling");
          L("      &END CSVR");
        } else if (th == 3) {
          L("      TYPE GLE");
        } else if (th == 4) {
          L("      TYPE NOSE");
        }
        L("    &END THERMOSTAT");
      }
      if (ba != 0) {
        L("    &BAROSTAT");
        L("      PRESSURE 1.01325 #Initial and maintained pressure (bar)");
        L("      TIMECON 1000 #Barostat time constant (fs)");
        if (ba == 1) L("      VIRIAL XYZ #Relax the cell along which cartesian axes");
        L("    &END BAROSTAT");
      }
      if (itask == 6) {
        L("    &PRINT");
        L("      &PROGRAM_RUN_INFO");
        L("        &EACH");
        L("          MD" + I(1, 6) + " #Output frequency of MD information, 0 means never");
        L("        &END EACH");
        L("      &END PROGRAM_RUN_INFO");
        L("    &END PRINT");
      }
      L("  &END MD");
    } else if (itask == 14) {
      for (const char* s : {"  &PINT", "    PROPAGATOR PIMD #Type of propagator: PIMD, CMD, RPMD", "    DT 0.5 #Stepsize in fs",
                            "    P 8 #Number of beads", "    NUM_STEPS 1000 #Number of dynamics steps", "    TEMP 298.15 #Simulation temperature (K)",
                            "    T_TOL 50.0 #Threshold for the oscillations of the temperature excedeed which the temperature is rescaled. 0 means no rescaling",
                            "    TRANSFORMATION NORMAL #Coordinate transformation method: NORMAL or STAGE",
                            "    HARM_INT NUMERIC #Integrator scheme for integrating the harmonic bead springs: EXACT or NUMERIC",
                            "    NRESPA 1 #Number of RESPA steps for the bead for each MD step", "    &NOSE #Use Nose-Hoover chain thermostat",
                            "      NNOS 3 #Nose-Hoover chain length", "    &END NOSE", "  &END PINT"})
        L(s);
    }
    if (!o.atmcons.empty()) {
      L("  &CONSTRAINT");
      L("    &FIXED_ATOMS #Set atoms to be fixed");
      L("      COMPONENTS_TO_FIX XYZ #Which fractional components will be fixed, can be X, Y, Z, XY, XZ, YZ, XYZ");
      t += cp2k_list(o.atmcons, "      ", "LIST");
      L("    &END FIXED_ATOMS");
      L("  &END CONSTRAINT");
    }
    L("  &PRINT");
    auto fmtline = [&] {
      if (o.imdformat == 1) L("      FORMAT xyz");
      if (o.imdformat == 2) L("      FORMAT dcd");
      if (o.imdformat == -2) L("      FORMAT DCD_ALIGNED_CELL");
      if (o.imdformat == 3) L("      FORMAT pdb");
    };
    if (itask == 3 || itask == 4 || itask == 7) {
      L("    &TRAJECTORY");
      fmtline();
      L("    &END TRAJECTORY");
    } else if (itask == 6 || itask == 14) {
      const std::string lab = itask == 6 ? "MD" : "PINT";
      L("    &TRAJECTORY");
      L("      &EACH");
      L("        " + lab + I(o.nmdsavefreq, 4) + " #Output frequency of coordinates, 0 means never");
      L("      &END EACH");
      fmtline();
      L("    &END TRAJECTORY");
      L("    &VELOCITIES");
      L("      &EACH");
      L("        " + lab + I(0, 6) + " #Output frequency of velocities, 0 means never");
      L("      &END EACH");
      L("    &END VELOCITIES");
      L("    &FORCES");
      L("      &EACH");
      L("        " + lab + I(0, 6) + " #Output frequency of forces, 0 means never");
      L("      &END EACH");
      L("    &END FORCES");
    }
    L("    &RESTART");
    L("      BACKUP_COPIES 0 #Maximum number of backing up restart file, 0 means never");
    if (itask == 6 || itask == 14) {
      L("      &EACH");
      L(itask == 6 ? "        MD  1 #Frequency of updating last restart file, 0 means never"
                   : "        PINT  1 #Frequency of updating last restart file, 0 means never");
      L("      &END EACH");
    }
    L("    &END RESTART");
    if (itask == 4 || itask == 6 || itask == 14) {
      L("    &RESTART_HISTORY OFF ");
      L("    &END RESTART_HISTORY");
    }
    L("  &END PRINT");
    L("&END MOTION");
  }
  if (itask == 5) {  // (3547-3571)
    L("&VIBRATIONAL_ANALYSIS");
    L("  DX 0.01 #Step size of finite difference. This is default (Bohr)");
    L("  NPROC_REP 1 #Number of processors to be used per replica. This is default");
    L("  TC_PRESSURE 101325 #1 atm. Pressure for calculate thermodynamic data (Pa)");
    L("  TC_TEMPERATURE 298.15 #Temperature for calculate thermodynamic data (K)");
    L("  THERMOCHEMISTRY #Print thermochemistry information (only valid for isolated systems)");
    L(gamma && o.itddft == 0 ? "  INTENSITIES T #Calculate IR/Raman intensities" : "  INTENSITIES F #Calculate IR/Raman intensities");
    L(isolated ? "  FULLY_PERIODIC F #If T, avoiding to project out rotation component from Hessian matrix"
               : "  FULLY_PERIODIC T #Avoiding to project out rotation component from Hessian matrix");
    if (o.ioutvibmol == 1) {
      L("  &PRINT");
      L("    &MOLDEN_VIB #Output .mol (Molden file) for visualizing vibrational modes");
      L("    &END MOLDEN_VIB");
      L("  &END PRINT");
    }
    L("&END VIBRATIONAL_ANALYSIS");
  }
  return t;
}

}  // namespace openmtf
