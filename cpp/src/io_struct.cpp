// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Structure-only input files (fileIO.f90): readchg, readpdb_pqr, readxyz, readgro, readgjf, readmop, readPOSCAR,
// readmol, readmol2, readcif, followed by guessnelec and init_PBC as readinfile does. The atom name of the original
// is character*2: list-directed reads keep the first two characters of a token, and elename2idx normalizes the case
// (upper, lower) before matching.
//
// Deviations (bugs of the original, fixed by user decision 2026-12-05): unknown elements in .pdb/.pqr/.xyz/.gro are
// "assumed to be carbon" by the original's message but get index 12 (Mg); here they get 6 (C).
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "fortran_io.hpp"
#include "linalg3.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/io.hpp"
#include "pbc.hpp"

namespace openmtf {

namespace {

using namespace detail;

constexpr double b2a = kBohrToAngstrom;

/// Messages already name the file.
ParseError perr(const std::string& m) { return ParseError("structure file", 0, m); }

constexpr int kUnknownElement = 6;  // original: 12 (Mg) while saying "assume it is carbon"; fixed

std::vector<std::string> read_lines(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw perr(path + ": cannot open");
  std::vector<std::string> v;
  std::string s;
  while (std::getline(in, s)) {
    if (!s.empty() && s.back() == '\r') s.pop_back();
    v.push_back(s);
  }
  return v;
}

bool blank(const std::string& s) { return s.find_first_not_of(' ') == std::string::npos; }

std::string upper(std::string s) {
  for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return s;
}

std::string pad(std::string s, size_t n) {
  s.resize(n, ' ');
  return s;
}

std::string adjustl(const std::string& s) {
  const size_t p = s.find_first_not_of(' ');
  if (p == std::string::npos) return std::string(s.size(), ' ');
  return s.substr(p) + std::string(p, ' ');
}

/// List-directed tokens (whitespace/comma separated; quotes stripped as Fortran does for character items).
std::vector<std::string> toks(const std::string& s) {
  std::vector<std::string> r;
  for (auto t : tokens(s)) {
    std::string x(t);
    if (x.size() >= 2 && (x.front() == '\'' || x.front() == '"') && x.back() == x.front()) x = x.substr(1, x.size() - 2);
    r.push_back(x);
  }
  return r;
}

double real_tok(const std::string& t, const std::string& what) {
  double v;
  if (!parse_fortran_real(t, v)) throw perr("cannot read " + what + " from \"" + t + "\"");
  return v;
}

bool int_tok(const std::string& t, long& v) {  // list-directed integer: no decimal point or exponent
  if (t.find_first_of(".eEdD") != std::string::npos) return false;
  return parse_fortran_int(t, v);
}

/// character*2 item of a list-directed read
std::string name2(const std::string& tok) { return pad(tok.substr(0, std::min<size_t>(2, tok.size())), 2); }

/// elename2idx: case-normalized two-character comparison with the element table (1..nelesupp); 0 if none.
int elename2idx(std::string& name) {
  name = pad(name, 2);
  name[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(name[0])));
  name[1] = static_cast<char>(std::tolower(static_cast<unsigned char>(name[1])));
  return element_index(name);
}

std::string ind2name(int z) { return pad(std::string(element_symbol(z)), 2); }
std::string ind2name_up(int z) { return upper(ind2name(z)); }

/// pdb/gro rule: element from an atom name (upper case, adjustl'ed): two-letter match, then "C, N11, Li" or
/// "1H5*" style one-letter match.
int element_from_atom_name(const std::string& tmpname_up) {
  const std::string n = pad(tmpname_up, 2);
  for (int j = 1; j <= kNumElements; ++j)
    if (ind2name_up(j) == n.substr(0, 2)) return j;
  for (int j = 1; j <= kNumElements; ++j) {
    const std::string e = ind2name_up(j);
    if (e == std::string(1, n[0]) + " " || (static_cast<unsigned char>(n[0]) <= 57 && e == std::string(1, n[1]) + " "))
      return j;
  }
  return -1;
}

Atom make_atom(int z, double charge, const Vec3& xyz_bohr) {
  Atom a;
  a.Z = z;
  a.symbol = std::string(element_symbol(z));
  a.nuclear_charge = charge;
  a.xyz_bohr = xyz_bohr;
  return a;
}

/// guessnelec: nelec = sum of atomic charges, alpha gets the odd electron.
void guessnelec(Wavefunction& w) {
  double nelec = 0;
  for (const auto& a : w.atoms) nelec += a.nuclear_charge;
  const long n = std::lround(nelec);
  double na, nb;
  if (n % 2 == 0) {
    na = static_cast<double>(n / 2);
    nb = na;
  } else {
    nb = static_cast<double>((n - 1) / 2);
    na = nb + 1;
  }
  w.declared_electrons = std::array<double, 2>{na, nb};
}

/// gjf/mop: nelec = sum(index) - loadcharge, naelec = (nint(nelec)+loadmulti-1)/2, nbelec = nelec - naelec.
void nelec_from_charge_multi(Wavefunction& w) {
  double nelec = 0;
  for (const auto& a : w.atoms) nelec += a.Z;
  nelec -= *w.load_charge;
  const long na = (std::lround(nelec) + *w.load_multi - 1) / 2;
  w.declared_electrons = std::array<double, 2>{static_cast<double>(na), nelec - static_cast<double>(na)};
}

Wavefunction base(const std::string& path, const char* fmt) {
  Wavefunction w;
  w.source_path = path;
  w.format = fmt;
  return w;
}

// ---------------------------------------------------------------- readchg
Wavefunction read_chg(const std::string& path) {
  Wavefunction w = base(path, "chg");
  for (const auto& l : read_lines(path)) {
    if (blank(l)) break;  // totlinenum(10,1): lines up to the first blank one
    const auto t = toks(l);
    if (t.size() < 5) throw perr(path + ": bad .chg line: " + l);
    std::string nm = name2(t[0]);
    const int z = elename2idx(nm);
    Atom a = make_atom(z, real_tok(t[4], "charge"), {real_tok(t[1], "x") / b2a, real_tok(t[2], "y") / b2a, real_tok(t[3], "z") / b2a});
    a.symbol = z == 0 ? std::string(element_symbol(0)) : a.symbol;
    w.atoms.push_back(a);
  }
  return w;  // the original does not call guessnelec here
}

// ---------------------------------------------------------------- readpdb_pqr
Wavefunction read_pdb_pqr(const std::string& path, bool pqr) {
  Wavefunction w = base(path, pqr ? "pqr" : "pdb");
  const auto lines = read_lines(path);
  for (const auto& l : lines) {
    const std::string test = pad(l.substr(0, std::min<size_t>(6, l.size())), 6);
    if (test.substr(0, 3) == "END") break;
    if (test != "HETATM" && test != "ATOM  ") continue;
    const std::string L = pad(l, 80);
    // (12x,a4,1x,a3,2x,i4,4x,3f8.3,22x,a2)
    const std::string tmpname = L.substr(12, 4), resname = L.substr(17, 3);
    long resid = 0;
    if (!blank(L.substr(22, 4)) && !parse_fortran_int(L.substr(22, 4), resid)) throw perr(path + ": bad residue index: " + l);
    double xyz[3];
    for (int k = 0; k < 3; ++k) {
      if (!parse_fortran_real(L.substr(30 + 8 * static_cast<size_t>(k), 8), xyz[k])) throw perr(path + ": bad coordinate: " + l);
    }
    const std::string element = adjustl(L.substr(76, 2) + " ");
    int z = -1;
    for (int j = 0; j <= kNumElements && z < 0; ++j)
      if (ind2name_up(j) == element.substr(0, 2) || ind2name(j) == element.substr(0, 2)) z = j;
    if (z < 0) z = element_from_atom_name(upper(adjustl(tmpname)));
    if (z < 0) {
      w.warnings.push_back("Found unknown element \"" + tmpname + "\" , assume it is carbon");
      z = kUnknownElement;
    }
    double charge = z;
    if (pqr) {
      const auto t = toks(L.substr(54, 22));
      if (t.empty()) throw perr(path + ": missing pqr charge: " + l);
      charge = real_tok(t[0], "charge");
    }
    Atom a = make_atom(z, charge, {xyz[0] / b2a, xyz[1] / b2a, xyz[2] / b2a});
    a.resname = pad(resname, 4);
    a.resid = static_cast<int>(resid);
    w.atoms.push_back(a);
  }
  for (const auto& l : lines)
    if (l.find("CRYST1  ") != std::string::npos) {  // (6x,3f9.3,3f7.2)
      const std::string L = pad(l, 80);
      double v[6];
      for (int k = 0; k < 3; ++k) parse_fortran_real(L.substr(6 + 9 * static_cast<size_t>(k), 9), v[k]);
      for (int k = 0; k < 3; ++k) parse_fortran_real(L.substr(33 + 7 * static_cast<size_t>(k), 7), v[3 + k]);
      w.cell = abc2cellv(v[0] / b2a, v[1] / b2a, v[2] / b2a, v[3], v[4], v[5]);
      break;
    }
  guessnelec(w);
  return w;
}

// ---------------------------------------------------------------- readxyz
Wavefunction read_xyz(const std::string& path) {
  Wavefunction w = base(path, "xyz");
  const auto lines = read_lines(path);
  if (lines.size() < 2) throw perr(path + ": too short for .xyz");
  long n = 0;
  {
    const auto t = toks(lines[0]);
    if (t.empty() || !parse_fortran_int(t[0], n) || n < 0) throw perr(path + ": bad atom count");
  }
  const std::string title = lines[1];
  w.title = title;
  auto after = [&](const std::string& key) -> std::vector<std::string> {
    const size_t p = title.find(key);
    if (p == std::string::npos) return {};
    return toks(title.substr(p + key.size()));
  };
  if (const auto t = after("spinmulti"); !t.empty()) {
    long m;
    if (!parse_fortran_int(t[0], m)) throw perr(path + ": bad spinmulti in title line");
    w.load_multi = static_cast<int>(m);
  }
  if (title.find("charge ") != std::string::npos) {
    const auto t = toks(title.substr(title.find("charge ") + 6));
    long c;
    w.load_charge = (!t.empty() && int_tok(t[0], c)) ? static_cast<int>(c) : -99;
  }
  for (int k = 0; k < 3; ++k) {
    const auto t = after("Tv_" + std::to_string(k + 1) + ":");
    if (t.empty()) continue;
    if (t.size() < 3) throw perr(path + ": bad Tv in title line");
    for (int c = 0; c < 3; ++c) w.cell.v[static_cast<size_t>(k)][static_cast<size_t>(c)] = real_tok(t[static_cast<size_t>(c)], "Tv") / b2a;
    w.cell.dims = k + 1;
  }
  if (const size_t p = title.find("attice="); p != std::string::npos) {  // extended xyz: Lattice="..."
    std::string c = title;
    size_t q = c.find('"');
    if (q != std::string::npos) std::fill(c.begin(), c.begin() + static_cast<long>(q) + 1, ' ');
    q = c.find('"');
    if (q != std::string::npos) std::fill(c.begin() + static_cast<long>(q), c.end(), ' ');
    const auto t = toks(c);
    if (t.size() < 9) throw perr(path + ": bad Lattice= in title line");
    for (int k = 0; k < 9; ++k) w.cell.v[static_cast<size_t>(k / 3)][static_cast<size_t>(k % 3)] = real_tok(t[static_cast<size_t>(k)], "Lattice") / b2a;
    w.cell.dims = 3;
    (void)p;
  }
  // element names from a .pdb file with the same path, if present
  std::vector<std::string> pdb_atoms;
  bool have_pdb = false;
  {
    const size_t dot = path.rfind('.');
    const std::string pdbpath = path.substr(0, dot) + ".pdb";
    std::ifstream f(pdbpath);
    if (f) {
      have_pdb = true;
      w.warnings.push_back("Found " + pdbpath + ", element names in this file will be used instead if given");
      std::string s;
      bool started = false;
      while (std::getline(f, s)) {
        if (!started) {
          const std::string t6 = pad(s.substr(0, std::min<size_t>(6, s.size())), 6);
          if (t6 != "HETATM" && t6 != "ATOM  ") continue;
          started = true;
        }
        if (s.find("HETATM") == std::string::npos && s.find("ATOM") == std::string::npos) continue;
        pdb_atoms.push_back(pad(s, 80).substr(76, 2));
      }
    }
  }
  if (lines.size() < static_cast<size_t>(2 + n)) throw perr(path + ": fewer atom lines than declared");
  for (long i = 0; i < n; ++i) {
    const auto t = toks(lines[static_cast<size_t>(2 + i)]);
    if (t.size() < 4) throw perr(path + ": bad atom line: " + lines[static_cast<size_t>(2 + i)]);
    std::string nm = name2(t[0]);
    if (have_pdb) {
      if (static_cast<size_t>(i) >= pdb_atoms.size()) throw perr(path + ": companion .pdb has fewer atoms");
      if (!blank(pdb_atoms[static_cast<size_t>(i)])) nm = name2(adjustl(pdb_atoms[static_cast<size_t>(i)]));
    }
    int z = elename2idx(nm);
    if (z == 0) {  // first letter of the name, e.g. OW, HW
      z = -1;
      for (int j = 1; j <= kNumElements; ++j) {
        const std::string e = ind2name(j);
        if (e[1] == ' ' && nm[0] == e[0]) {
          z = j;
          break;
        }
      }
      if (z < 0) {
        w.warnings.push_back("Found unknown element \"" + nm + "\", assume it is carbon");
        z = kUnknownElement;
      }
    }
    w.atoms.push_back(make_atom(z, z, {real_tok(t[1], "x") / b2a, real_tok(t[2], "y") / b2a, real_tok(t[3], "z") / b2a}));
  }
  guessnelec(w);
  return w;
}

// ---------------------------------------------------------------- readgro
Wavefunction read_gro(const std::string& path) {
  Wavefunction w = base(path, "gro");
  const auto lines = read_lines(path);
  if (lines.size() < 3) throw perr(path + ": too short for .gro");
  long n = 0;
  {
    const auto t = toks(lines[1]);
    if (t.empty() || !parse_fortran_int(t[0], n)) throw perr(path + ": bad atom count");
  }
  if (lines.size() < static_cast<size_t>(3 + n)) throw perr(path + ": fewer atom lines than declared");
  for (long i = 0; i < n; ++i) {
    const std::string L = pad(lines[static_cast<size_t>(2 + i)], 80);  // (i5,2a5,i5,3f8.3)
    long resid = 0;
    if (!blank(L.substr(0, 5))) parse_fortran_int(L.substr(0, 5), resid);
    const std::string resname = L.substr(5, 5), tmpname = L.substr(10, 5);
    double xyz[3];
    for (int k = 0; k < 3; ++k)
      if (!parse_fortran_real(L.substr(20 + 8 * static_cast<size_t>(k), 8), xyz[k])) throw perr(path + ": bad coordinate");
    const std::string tmpname_up = upper(adjustl(tmpname)), resname_up = upper(adjustl(resname));
    int z = -1;
    if (tmpname_up == resname_up)  // ions such as NA, CL
      for (int j = 1; j <= kNumElements && z < 0; ++j)
        if (pad(ind2name_up(j), 5) == tmpname_up) z = j;
    if (z < 0) z = element_from_atom_name(tmpname_up);
    if (z < 0) {
      w.warnings.push_back("Element of \"" + tmpname + "\" cannot be recognized, assume it is carbon");
      z = kUnknownElement;
    }
    Atom a = make_atom(z, z, {xyz[0] * 10 / b2a, xyz[1] * 10 / b2a, xyz[2] * 10 / b2a});
    a.resname = resname.substr(0, 4);
    a.resid = static_cast<int>(resid);
    w.atoms.push_back(a);
  }
  const auto t = toks(lines[static_cast<size_t>(2 + n)]);
  std::array<Vec3, 3>& v = w.cell.v;
  v = {};
  if (t.size() >= 9) {  // v1(x) v2(y) v3(z) v1(y) v1(z) v2(x) v2(z) v3(x) v3(y)
    const int map[9][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 0}, {1, 2}, {2, 0}, {2, 1}};
    for (int k = 0; k < 9; ++k) v[static_cast<size_t>(map[k][0])][static_cast<size_t>(map[k][1])] = real_tok(t[static_cast<size_t>(k)], "box");
  } else if (t.size() >= 3) {
    for (int k = 0; k < 3; ++k) v[static_cast<size_t>(k)][static_cast<size_t>(k)] = real_tok(t[static_cast<size_t>(k)], "box");
  } else {
    throw perr(path + ": bad box line");
  }
  for (auto& c : v)
    for (auto& x : c) x = x * 10 / b2a;
  w.cell.dims = 3;
  guessnelec(w);
  return w;
}

// ---------------------------------------------------------------- readgjf
bool has_tv(const std::string& s) {
  return s.find("Tv") != std::string::npos || s.find("TV") != std::string::npos || s.find("tv") != std::string::npos;
}

Wavefunction read_gjf(const std::string& path) {
  Wavefunction w = base(path, "gjf");
  const auto lines = read_lines(path);
  size_t i = 0;
  int nblank = 0;
  while (nblank < 2) {
    if (i >= lines.size()) throw perr(path + ": charge/multiplicity line not found");
    if (blank(lines[i])) ++nblank;
    ++i;
  }
  {
    const auto t = toks(lines.at(i));
    long c, m;
    if (t.size() < 2 || !parse_fortran_int(t[0], c) || !parse_fortran_int(t[1], m)) throw perr(path + ": bad charge/multiplicity line");
    w.load_charge = static_cast<int>(c);
    w.load_multi = static_cast<int>(m);
  }
  ++i;
  for (; i < lines.size(); ++i) {
    std::string l = lines[i];
    if (blank(l) || has_tv(l)) break;
    const size_t b = l.find('('), e = l.find(')');
    if (b != std::string::npos && e != std::string::npos && e > b) std::fill(l.begin() + static_cast<long>(b), l.begin() + static_cast<long>(e) + 1, ' ');
    const auto t = toks(l);
    if (t.size() < 2)
      throw perr(path + ": Unable to load atom information. The input file is too complicated or Z-matrix is used");
    double xyz[3];
    size_t k0 = 1;
    if (t[1].find('.') == std::string::npos) k0 = 2;  // freeze flag after the name
    if (t.size() < k0 + 3) throw perr(path + ": Unable to load atom information: " + lines[i]);
    for (int k = 0; k < 3; ++k) xyz[k] = real_tok(t[k0 + static_cast<size_t>(k)], "coordinate");
    std::string nm = name2(t[0]);
    int z;
    if (nm[0] >= '0' && nm[0] <= '9') {
      long v;
      if (!parse_fortran_int(nm, v)) throw perr(path + ": bad element index " + nm);
      z = static_cast<int>(v);
    } else {
      nm[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(nm[0])));
      nm[1] = static_cast<char>(std::tolower(static_cast<unsigned char>(nm[1])));
      z = nm == "X " ? 0 : elename2idx(nm);
    }
    w.atoms.push_back(make_atom(z, z, {xyz[0] / b2a, xyz[1] / b2a, xyz[2] / b2a}));
  }
  // translation vectors right after the atoms
  for (int k = 0; k < 3 && i < lines.size() && has_tv(lines[i]); ++k, ++i) {
    const auto t = toks(lines[i]);
    if (t.size() < 4) throw perr(path + ": bad Tv line");
    for (int c = 0; c < 3; ++c) w.cell.v[static_cast<size_t>(k)][static_cast<size_t>(c)] = real_tok(t[1 + static_cast<size_t>(c)], "Tv") / b2a;
    w.cell.dims = k + 1;
  }
  nelec_from_charge_multi(w);
  return w;
}

// ---------------------------------------------------------------- readmop
Wavefunction read_mop(const std::string& path) {
  Wavefunction w = base(path, "mop");
  const auto lines = read_lines(path);
  if (lines.empty()) throw perr(path + ": empty");
  const std::string& kw = lines[0];
  w.load_charge = 0;
  for (const char* key : {"charge", "CHARGE"}) {
    const size_t p = kw.find(key);
    if (p == std::string::npos) continue;
    const auto t = toks(p + 7 < kw.size() ? kw.substr(p + 7) : "");
    long c;
    if (t.empty() || !parse_fortran_int(t[0], c)) throw perr(path + ": bad CHARGE keyword");
    w.load_charge = static_cast<int>(c);
    break;
  }
  w.load_multi = 1;
  const char* mult[][2] = {{"doublet", "DOUBLET"}, {"triplet", "TRIPLET"}, {"quartet", "QUARTET"}, {"quintet", "QUINTET"}, {"sextet", "SEXTET"}};
  for (int k = 0; k < 5; ++k)
    if (kw.find(mult[k][0]) != std::string::npos || kw.find(mult[k][1]) != std::string::npos) w.load_multi = k + 2;
  for (size_t i = 3; i < lines.size() && !blank(lines[i]); ++i) {
    const auto t = toks(lines[i]);
    double xyz[3];
    long dummy;
    if (t.size() >= 7 && int_tok(t[2], dummy) && int_tok(t[4], dummy) && int_tok(t[6], dummy) &&
        parse_fortran_real(t[1], xyz[0]) && parse_fortran_real(t[3], xyz[1]) && parse_fortran_real(t[5], xyz[2])) {
    } else if (t.size() >= 4 && parse_fortran_real(t[1], xyz[0]) && parse_fortran_real(t[2], xyz[1]) &&
               parse_fortran_real(t[3], xyz[2])) {
    } else {
      throw perr(path + ": Unable to successfully load atom information. The input file may be too non-standard");
    }
    std::string nm = name2(t[0]);
    const int z = elename2idx(nm);
    w.atoms.push_back(make_atom(z, z, {xyz[0] / b2a, xyz[1] / b2a, xyz[2] / b2a}));
  }
  nelec_from_charge_multi(w);
  return w;
}

// ---------------------------------------------------------------- readPOSCAR
Wavefunction read_poscar(const std::string& path) {
  Wavefunction w = base(path, "POSCAR");
  const auto lines = read_lines(path);
  size_t i = 0;
  auto line = [&]() -> const std::string& {
    if (i >= lines.size()) throw perr(path + ": unexpected end of POSCAR");
    return lines[i++];
  };
  w.title = line();
  const double sclfac = real_tok(toks(line()).at(0), "scaling factor");
  for (int k = 0; k < 3; ++k) {
    const auto t = toks(line());
    if (t.size() < 3) throw perr(path + ": bad cell vector");
    for (int c = 0; c < 3; ++c) w.cell.v[static_cast<size_t>(k)][static_cast<size_t>(c)] = real_tok(t[static_cast<size_t>(c)], "cell") * sclfac / b2a;
  }
  w.cell.dims = 3;
  std::vector<std::string> types;
  std::vector<long> counts;
  {
    const auto t = toks(line());
    long tmp;
    if (t.empty()) throw perr(path + ": bad element line");
    if (parse_fortran_int(t[0], tmp))
      throw Unsupported(path + ": element names are not given in the POSCAR (the original asks for them interactively)");
    for (const auto& x : t) types.push_back(name2(x));
    for (const auto& x : toks(line())) {
      long c;
      if (!parse_fortran_int(x, c)) break;
      counts.push_back(c);
    }
    if (counts.size() < types.size()) throw perr(path + ": fewer atom counts than element names");
  }
  std::string ctest = toks(line()).at(0).substr(0, 1);
  if (ctest == "s" || ctest == "S") ctest = toks(line()).at(0).substr(0, 1);
  const bool cart = ctest == "k" || ctest == "K" || ctest == "c" || ctest == "C";
  for (size_t ty = 0; ty < types.size(); ++ty) {
    std::string nm = types[ty];
    const int z = elename2idx(nm);
    for (long n = 0; n < counts[ty]; ++n) {
      const auto t = toks(line());
      if (t.size() < 3) throw perr(path + ": bad coordinate line");
      const Vec3 v{real_tok(t[0], "x"), real_tok(t[1], "y"), real_tok(t[2], "z")};
      Vec3 r = cart ? Vec3{v[0] / b2a * sclfac, v[1] / b2a * sclfac, v[2] / b2a * sclfac} : fract2cart(w.cell, v);
      w.atoms.push_back(make_atom(z, z, r));
    }
  }
  guessnelec(w);
  return w;
}

// ---------------------------------------------------------------- readmol / readmol2
Wavefunction read_mol(const std::string& path) {
  Wavefunction w = base(path, "mol");
  const auto lines = read_lines(path);
  for (size_t i = 0; i < std::min<size_t>(100, lines.size()); ++i)
    if (lines[i].find("[Molden Format]") != std::string::npos)
      throw Unsupported(path + ": .mol file in Molden format (the original treats it as plain text)");
  if (lines.size() < 4) throw perr(path + ": too short for .mol");
  w.title = lines[0];
  const std::string c = pad(lines[3], 6);  // (2i3)
  long n = 0, nb = 0;
  if (!parse_fortran_int(c.substr(0, 3), n) || !parse_fortran_int(c.substr(3, 3), nb)) throw perr(path + ": bad counts line");
  for (long i = 0; i < n; ++i) {
    const auto t = toks(lines.at(static_cast<size_t>(4 + i)));
    if (t.size() < 4) throw perr(path + ": bad atom line");
    std::string nm = name2(t[3]);
    const int z = elename2idx(nm);
    w.atoms.push_back(make_atom(z, z, {real_tok(t[0], "x") / b2a, real_tok(t[1], "y") / b2a, real_tok(t[2], "z") / b2a}));
  }
  w.connectivity.assign(static_cast<size_t>(n), std::vector<int>(static_cast<size_t>(n), 0));
  for (long b = 0; b < nb; ++b) {  // (3i3)
    const std::string L = pad(lines.at(static_cast<size_t>(4 + n + b)), 9);
    long i1, j1, o;
    if (!parse_fortran_int(L.substr(0, 3), i1) || !parse_fortran_int(L.substr(3, 3), j1) || !parse_fortran_int(L.substr(6, 3), o))
      throw perr(path + ": bad bond line");
    w.connectivity.at(static_cast<size_t>(i1 - 1)).at(static_cast<size_t>(j1 - 1)) = static_cast<int>(o);
    w.connectivity.at(static_cast<size_t>(j1 - 1)).at(static_cast<size_t>(i1 - 1)) = static_cast<int>(o);
  }
  guessnelec(w);
  return w;
}

size_t find_label(const std::vector<std::string>& lines, const std::string& label, size_t from = 0) {
  for (size_t i = from; i < lines.size(); ++i)
    if (lines[i].substr(0, 200).find(label) != std::string::npos) return i;
  return std::string::npos;
}

Wavefunction read_mol2(const std::string& path) {
  Wavefunction w = base(path, "mol2");
  const auto lines = read_lines(path);
  size_t p = find_label(lines, "@<TRIPOS>MOLECULE");
  if (p == std::string::npos) throw perr(path + ": @<TRIPOS>MOLECULE not found");
  w.title = lines.at(p + 1);
  long n = 0, nb = 0;
  {
    const auto t = toks(lines.at(p + 2));
    if (t.size() < 2 || !parse_fortran_int(t[0], n) || !parse_fortran_int(t[1], nb)) throw perr(path + ": bad counts line");
  }
  p = find_label(lines, "@<TRIPOS>ATOM");
  if (p == std::string::npos) throw perr(path + ": @<TRIPOS>ATOM not found");
  for (long i = 0; i < n; ++i) {
    const auto t = toks(lines.at(p + 1 + static_cast<size_t>(i)));
    if (t.size() < 6) throw perr(path + ": bad atom line");
    std::string nm = name2(t[5]);
    const size_t dot = nm.find('.');
    if (dot != std::string::npos) nm = pad(nm.substr(0, dot), 2);
    const int z = elename2idx(nm);
    w.atoms.push_back(make_atom(z, z, {real_tok(t[2], "x") / b2a, real_tok(t[3], "y") / b2a, real_tok(t[4], "z") / b2a}));
  }
  w.connectivity.assign(static_cast<size_t>(n), std::vector<int>(static_cast<size_t>(n), 0));
  p = find_label(lines, "@<TRIPOS>BOND");
  if (nb > 0 && p == std::string::npos) throw perr(path + ": @<TRIPOS>BOND not found");
  for (long b = 0; b < nb; ++b) {
    const auto t = toks(lines.at(p + 1 + static_cast<size_t>(b)));
    long i1, j1, o = 0;
    if (t.size() < 4 || !parse_fortran_int(t[1], i1) || !parse_fortran_int(t[2], j1)) throw perr(path + ": bad bond line");
    const std::string& ty = t[3];
    if (ty == "ar" || ty == "Ar") o = 4;
    else if (ty == "am") o = 1;
    else if (ty == "un" || ty == "nc" || ty == "du") o = 0;
    else if (!parse_fortran_int(ty, o)) throw perr(path + ": bad bond type " + ty);
    w.connectivity.at(static_cast<size_t>(i1 - 1)).at(static_cast<size_t>(j1 - 1)) = static_cast<int>(o);
    w.connectivity.at(static_cast<size_t>(j1 - 1)).at(static_cast<size_t>(i1 - 1)) = static_cast<int>(o);
  }
  p = find_label(lines, "@<TRIPOS>CRYSIN");
  if (p != std::string::npos) {
    const auto t = toks(lines.at(p + 1));
    if (t.size() < 6) throw perr(path + ": bad CRYSIN line");
    w.cell = abc2cellv(real_tok(t[0], "a") / b2a, real_tok(t[1], "b") / b2a, real_tok(t[2], "c") / b2a, real_tok(t[3], "alpha"),
                       real_tok(t[4], "beta"), real_tok(t[5], "gamma"));
  }
  guessnelec(w);
  return w;
}

// ---------------------------------------------------------------- readcif
void remove_parentheses(std::string& s) {
  while (true) {
    const size_t a = s.find('(');
    if (a == std::string::npos) return;
    const size_t b = s.find(')');
    if (b == std::string::npos || b < a) {  // Fortran str(itmp:jtmp) with jtmp<itmp is empty: loops forever; stop here
      s.erase(a);
      return;
    }
    std::fill(s.begin() + static_cast<long>(a), s.begin() + static_cast<long>(b) + 1, ' ');
  }
}

/// Linear formula in fractional x, y, z as written in cif symmetry operations (+ - * / numbers parentheses).
class SymopFormula {
 public:
  explicit SymopFormula(std::string s) : s_(std::move(s)) {}
  double eval(const Vec3& v) {
    v_ = v;
    p_ = 0;
    const double r = expr();
    skip();
    if (p_ != s_.size()) throw perr("cannot parse symmetry operation \"" + s_ + "\"");
    return r;
  }

 private:
  std::string s_;
  size_t p_ = 0;
  Vec3 v_{};
  void skip() {
    while (p_ < s_.size() && s_[p_] == ' ') ++p_;
  }
  double expr() {
    double r = term();
    while (true) {
      skip();
      if (p_ < s_.size() && (s_[p_] == '+' || s_[p_] == '-')) {
        const char op = s_[p_++];
        const double t = term();
        r = op == '+' ? r + t : r - t;
      } else {
        return r;
      }
    }
  }
  double term() {
    double r = unary();
    while (true) {
      skip();
      if (p_ < s_.size() && (s_[p_] == '*' || s_[p_] == '/')) {
        const char op = s_[p_++];
        const double t = unary();
        r = op == '*' ? r * t : r / t;
      } else {
        return r;
      }
    }
  }
  double unary() {
    skip();
    if (p_ < s_.size() && s_[p_] == '-') {
      ++p_;
      return -unary();
    }
    if (p_ < s_.size() && s_[p_] == '+') {
      ++p_;
      return unary();
    }
    return primary();
  }
  double primary() {
    skip();
    if (p_ >= s_.size()) throw perr("cannot parse symmetry operation \"" + s_ + "\"");
    const char c = s_[p_];
    if (c == '(') {
      ++p_;
      const double r = expr();
      skip();
      if (p_ >= s_.size() || s_[p_] != ')') throw perr("cannot parse symmetry operation \"" + s_ + "\"");
      ++p_;
      return r;
    }
    if (c == 'x' || c == 'y' || c == 'z') {
      ++p_;
      return v_[static_cast<size_t>(c - 'x')];
    }
    size_t q = p_;
    while (q < s_.size() && (std::isdigit(static_cast<unsigned char>(s_[q])) || s_[q] == '.')) ++q;
    if (q == p_) throw perr("cannot parse symmetry operation \"" + s_ + "\"");
    const double r = std::stod(s_.substr(p_, q - p_));
    p_ = q;
    return r;
  }
};

Wavefunction read_cif(const std::string& path) {
  Wavefunction w = base(path, "cif");
  const auto lines = read_lines(path);
  double cellp[6];
  const char* keys[6] = {"_cell_length_a", "_cell_length_b", "_cell_length_c", "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"};
  for (int k = 0; k < 6; ++k) {
    const size_t p = find_label(lines, keys[k]);
    if (p == std::string::npos) throw perr(path + ": Unable to find " + std::string(keys[k]) + " field!");
    std::string l = lines[p];
    remove_parentheses(l);
    const auto t = toks(l);
    if (t.size() < 2) throw perr(path + ": bad " + std::string(keys[k]) + " line");
    cellp[k] = real_tok(t[1], keys[k]);
  }
  w.cell = abc2cellv(cellp[0] / b2a, cellp[1] / b2a, cellp[2] / b2a, cellp[3], cellp[4], cellp[5]);
  PbcFlags all{1, 1, 1};

  // unique atoms
  size_t p = find_label(lines, "_atom_site_label");
  if (p == std::string::npos) throw perr(path + ": Unable to find _atom_site_label field!");
  auto first_tok = [&](size_t& i) -> std::string {  // list-directed read of one token: skips blank records
    while (i < lines.size()) {
      const auto t = toks(lines[i]);
      ++i;
      if (!t.empty()) return t[0];
    }
    throw perr(path + ": unexpected end of file");
  };
  size_t i = p;
  size_t data0;
  while (true) {
    const size_t here = i;
    const std::string t = first_tok(i);
    if (t[0] != '_') {
      data0 = i - 1;
      (void)here;
      break;
    }
  }
  int nuniq = 0;
  for (size_t j = data0; j < lines.size(); ++j) {
    const std::string& l = lines[j];
    const std::string c80 = l.substr(0, 80);
    if (blank(c80) || c80.find('#') != std::string::npos || c80.find("loop_") != std::string::npos ||
        std::count(c80.begin(), c80.end(), '_') >= 3)
      break;
    ++nuniq;
  }
  // header labels: from "loop_" before _atom_site_label
  size_t lp = p;
  while (lp > 0 && lines[lp].find("loop_") == std::string::npos) --lp;
  int nlab = 0, ilab = -1, ifx = -1, ify = -1, ifz = -1, iocc = -1;
  i = lp + 1;
  size_t after_labels = i;
  while (true) {
    const size_t rec = i;
    const std::string t = first_tok(i);
    if (t[0] != '_') {
      after_labels = rec;
      while (after_labels < lines.size() && toks(lines[after_labels]).empty()) ++after_labels;
      break;
    }
    ++nlab;
    if (t.find("_atom_site_label") != std::string::npos) ilab = nlab;
    if (t.find("_atom_site_type_symbol") != std::string::npos) ilab = nlab;
    if (t.find("_atom_site_fract_x") != std::string::npos) ifx = nlab;
    if (t.find("_atom_site_fract_y") != std::string::npos) ify = nlab;
    if (t.find("_atom_site_fract_z") != std::string::npos) ifz = nlab;
    if (t.find("_atom_site_occupancy") != std::string::npos) iocc = nlab;
  }
  if (ilab < 0 || ifx < 0 || ify < 0 || ifz < 0) throw perr(path + ": atom site label or fractional coordinates missing");
  struct Uniq {
    int z;
    Vec3 f;
  };
  std::vector<Uniq> uniq;
  bool partial = false;
  {
    std::vector<std::string> stream;  // list-directed read of nlab items per atom, spanning records
    size_t r = after_labels;
    for (int a = 0; a < nuniq; ++a) {
      std::vector<std::string> items;
      while (static_cast<int>(items.size()) < nlab) {
        if (r >= lines.size()) throw perr(path + ": unexpected end of atom site loop");
        for (const auto& t : toks(lines[r])) items.push_back(t);
        ++r;
      }
      std::string lab = items[static_cast<size_t>(ilab - 1)].substr(0, 30);
      remove_parentheses(lab);
      std::string c80 = lab;
      for (size_t k = 0; k < c80.size(); ++k)
        if (c80[k] >= '0' && c80[k] <= '9') {
          c80.erase(k);
          break;
        }
      if (const size_t m = c80.find('-'); m != std::string::npos) c80.erase(m);
      if (const size_t m = c80.find('+'); m != std::string::npos) c80.erase(m);
      std::string nm = name2(c80);
      const int z = elename2idx(nm);
      Vec3 f;
      const int idx[3] = {ifx, ify, ifz};
      for (int k = 0; k < 3; ++k) {
        std::string s = items[static_cast<size_t>(idx[k] - 1)].substr(0, 30);
        remove_parentheses(s);
        f[static_cast<size_t>(k)] = real_tok(toks(s).at(0), "fractional coordinate");
      }
      if (iocc > 0) {
        std::string s = items[static_cast<size_t>(iocc - 1)].substr(0, 30);
        remove_parentheses(s);
        double o;
        const auto t = toks(s);
        if (!t.empty() && parse_fortran_real(t[0], o) && o != 1) partial = true;
      }
      uniq.push_back({z, f});
    }
  }
  if (partial)
    w.warnings.push_back("At least one atom has occupancy smaller than 1! All atoms will be loaded regardless of their occupancies");

  std::vector<Uniq> dup = uniq;
  size_t ps = find_label(lines, "_symmetry_equiv_pos_as_xyz");
  if (ps == std::string::npos) ps = find_label(lines, "_space_group_symop_operation_xyz");
  if (ps != std::string::npos) {
    size_t q = ps;
    while (q > 0 && lines[q].find("loop_") == std::string::npos) --q;
    int nl = 0;
    i = q + 1;
    size_t ops0 = i;
    while (true) {
      const size_t rec = i;
      const std::string t = first_tok(i);
      if (t.find('_') == std::string::npos) {
        ops0 = rec;
        while (ops0 < lines.size() && toks(lines[ops0]).empty()) ++ops0;
        break;
      }
      ++nl;
    }
    std::vector<std::string> ops;
    for (size_t j = ops0; j < lines.size(); ++j) {
      std::string c = lines[j].substr(0, 80);
      if (blank(c) || c.find('#') != std::string::npos || c.find('_') != std::string::npos) break;
      for (char& ch : c) {
        if (ch == '\'') ch = ' ';
        if (ch == 'X') ch = 'x';
        if (ch == 'Y') ch = 'y';
        if (ch == 'Z') ch = 'z';
      }
      c = adjustl(c);
      if (nl != 1) {
        const size_t sp = c.find(' ');
        c = adjustl(c.substr(sp + 1));
      }
      while (!c.empty() && c.back() == ' ') c.pop_back();
      ops.push_back(c);
    }
    for (const std::string& op : ops) {
      const size_t c1 = op.find(','), c2 = op.rfind(',');
      if (c1 == std::string::npos || c2 == c1) throw perr(path + ": bad symmetry operation \"" + op + "\"");
      std::string part[3] = {op.substr(0, c1), op.substr(c1 + 1, c2 - c1 - 1), op.substr(c2 + 1)};
      SymopFormula* f[3];
      std::vector<SymopFormula> fs;
      for (auto& s : part) {  // "1/2x" -> "1/2*x"
        for (size_t k = 1; k < s.size(); ++k)
          if ((s[k] == 'x' || s[k] == 'y' || s[k] == 'z') && std::isdigit(static_cast<unsigned char>(s[k - 1]))) s.insert(k++, "*");
        fs.emplace_back(s);
      }
      for (int k = 0; k < 3; ++k) f[k] = &fs[static_cast<size_t>(k)];
      for (const Uniq& u : uniq) {
        const Vec3 v2{f[0]->eval(u.f), f[1]->eval(u.f), f[2]->eval(u.f)};
        const Vec3 c2 = move_to_cell(w.cell, all, fract2cart(w.cell, v2));
        bool found = false;
        for (const Uniq& d : dup) {
          const Vec3 c1 = move_to_cell(w.cell, all, fract2cart(w.cell, d.f));
          if (nearest_dist(w.cell, all, c1, c2) < 0.05) {
            found = true;
            break;
          }
        }
        if (!found) dup.push_back({u.z, v2});
      }
    }
  } else {
    w.warnings.push_back("Symmetry operations are not explicitly given in the .cif file, therefore symmetry operations will not be taken into account");
  }
  for (const Uniq& d : dup) {
    // final wrap uses the current ifdoPBC flags: all 1 (settings.ini default and forced above)
    w.atoms.push_back(make_atom(d.z, d.z, move_to_cell(w.cell, all, fract2cart(w.cell, d.f))));
  }
  guessnelec(w);
  return w;
}

// ---------------------------------------------------------------- text files of other programs
/// loclabel with maxline (-1 = whole file) from line `from`; returns the line index or npos
size_t loclab(const std::vector<std::string>& L, const std::string& lab, size_t from = 0, long maxline = -1) {
  for (size_t i = from; i < L.size(); ++i) {
    if (maxline >= 0 && static_cast<long>(i - from) >= maxline) break;
    if ((L[i].substr(0, std::min<size_t>(200, L[i].size())) + std::string(200, ' ')).substr(0, 200).find(lab) != std::string::npos) return i;  // character*200
  }
  return std::string::npos;
}

/// loadGauout (fileIO.f90:229) with iloadGaugeom=1: final geometry (input orientation, else standard), electrons,
/// charge and multiplicity
Wavefunction read_gaussian_out(const std::string& path) {
  Wavefunction w = base(path, "gauout");
  const auto L = read_lines(path);
  for (const char* lab : {"Input orientation:", "Standard orientation:"}) {
    size_t last = std::string::npos;
    for (size_t p = loclab(L, lab); p != std::string::npos; p = loclab(L, lab, p + 1)) last = p;
    if (last == std::string::npos) {
      w.warnings.push_back(std::string("Unable to load geometry in ") + (lab[0] == 'I' ? "input" : "standard") + " orientation");
      continue;
    }
    for (size_t i = last + 5; i < L.size() && L[i].find("----") == std::string::npos; ++i) {
      const auto t = toks(L[i]);
      if (t.size() < 6) throw perr(path + ": bad orientation line");
      const int z = static_cast<int>(real_tok(t[1], "atomic number"));
      w.atoms.push_back(make_atom(z, z, {real_tok(t[3], "x") / b2a, real_tok(t[4], "y") / b2a, real_tok(t[5], "z") / b2a}));
    }
    break;
  }
  const size_t e = loclab(L, " alpha electrons");
  if (e != std::string::npos) {
    const std::string l = L[e].substr(0, std::min<size_t>(80, L[e].size()));
    const auto t1 = toks(l);
    const auto t2 = toks(l.size() > 23 ? l.substr(23) : "");
    const double na = real_tok(t1.at(0), "alpha electrons"), nb = real_tok(t2.at(0), "beta electrons");
    w.declared_electrons = std::array<double, 2>{na, nb};
  }
  const size_t m = loclab(L, " Multiplicity =");
  if (m != std::string::npos) {
    const std::string l = L[m].substr(0, std::min<size_t>(80, L[m].size()));
    w.load_charge = static_cast<int>(real_tok(toks(l.substr(l.find('=') + 1)).at(0), "charge"));
    w.load_multi = static_cast<int>(real_tok(toks(l.substr(l.rfind('=') + 1)).at(0), "multiplicity"));
  }
  return w;
}

/// loadORCAout (fileIO.f90:314) with iloadORCAgeom=1: final "CARTESIAN COORDINATES (ANGSTROEM)" block
Wavefunction read_orca_out(const std::string& path) {
  Wavefunction w = base(path, "orcaout");
  const auto L = read_lines(path);
  size_t last = std::string::npos;
  for (size_t p = loclab(L, "CARTESIAN COORDINATES (ANGSTROEM)"); p != std::string::npos; p = loclab(L, "CARTESIAN COORDINATES (ANGSTROEM)", p + 1)) last = p;
  if (last == std::string::npos) {
    w.warnings.push_back("Failed to load geometry from this file, \"CARTESIAN COORDINATES (ANGSTROEM)\" field cannot be located");
    return w;
  }
  for (size_t i = last + 2; i < L.size() && !blank(L[i]); ++i) {
    const auto t = toks(L[i]);
    std::string nm = name2(t.at(0));
    const int z = elename2idx(nm);
    w.atoms.push_back(make_atom(z, z, {real_tok(t.at(1), "x") / b2a, real_tok(t.at(2), "y") / b2a, real_tok(t.at(3), "z") / b2a}));
  }
  return w;
}

/// readORCAinp (fileIO.f90:1734). Ghost atoms ("X:" lines) are skipped; the original also skips them while counting
/// but then leaves the corresponding atom slots unfilled (bug, fixed here).
Wavefunction read_orca_inp(const std::string& path) {
  Wavefunction w = base(path, "orcainp");
  const auto L = read_lines(path);
  const size_t s = loclab(L, "* xyz ");
  if (s == std::string::npos) throw perr(path + ": \"* xyz \" not found");
  const auto h = toks(L[s]);
  w.load_charge = static_cast<int>(real_tok(h.at(2), "charge"));
  w.load_multi = static_cast<int>(real_tok(h.at(3), "multiplicity"));
  for (size_t i = s + 1; i < L.size(); ++i) {
    std::string l = L[i].substr(0, std::min<size_t>(200, L[i].size()));
    if (l.find('*') != std::string::npos || l.find("end") != std::string::npos) break;
    if (l.find(':') != std::string::npos) continue;
    const size_t b = l.find('('), e = l.find(')');
    if (b != std::string::npos && e != std::string::npos && e > b) l.replace(b, e - b + 1, e - b + 1, ' ');
    const auto t = toks(l);
    if (t.size() < 4) throw perr(path + ": Unable to successfully load atom information. The input file may be too complicated");
    std::string nm = name2(t[0]);
    const int z = upper(nm.substr(0, 2)) == "DA" ? 0 : elename2idx(nm);
    w.atoms.push_back(make_atom(z, z, {real_tok(t[1], "x") / b2a, real_tok(t[2], "y") / b2a, real_tok(t[3], "z") / b2a}));
  }
  nelec_from_charge_multi(w);
  return w;
}

/// readcp2k (fileIO.f90:1874): &CELL (A/B/C or ABC + ALPHA_BETA_GAMMA) and &COORD (Angstrom or SCALED)
Wavefunction read_cp2k_inp(const std::string& path) {
  Wavefunction w = base(path, "cp2k");
  const auto L = read_lines(path);
  const size_t sub = loclab(L, "&SUBSYS");
  size_t p = sub == std::string::npos ? loclab(L, "&CELL") : loclab(L, "&CELL ", sub);
  if (p == std::string::npos) throw perr(path + ": &CELL not found");
  Cell c;
  for (++p; p < L.size(); ++p) {
    std::string l = L[p].substr(0, std::min<size_t>(200, L[p].size()));
    if (l.find("&CELL_REF") != std::string::npos) {
      while (++p < L.size() && L[p].find("&END") == std::string::npos) {
      }
      ++p;  // read(10,*) after the &END of &CELL_REF
      continue;
    }
    if (l.find("&END") != std::string::npos) break;
    const size_t a = l.find('['), b = l.find(']');
    if (a != std::string::npos) l.replace(a, b - a + 1, b - a + 1, ' ');
    const std::string tl = l.substr(0, l.find_last_not_of(' ') + 1);
    auto vec = [&](int k) {
      const auto t = toks(l);
      for (int d = 0; d < 3; ++d) c.v[static_cast<size_t>(k)][static_cast<size_t>(d)] = real_tok(t.at(static_cast<size_t>(d + 1)), "cell") / b2a;
    };
    if (tl.find("A ") != std::string::npos) vec(0);
    if (tl.find("B ") != std::string::npos) vec(1);
    if (tl.find("C ") != std::string::npos && l.find("PERIODIC") == std::string::npos) vec(2);
    if (l.find("ABC") != std::string::npos) {
      const auto t = toks(l);
      double al = 90, be = 90, ga = 90;
      const size_t g = loclab(L, "ALPHA_BETA_GAMMA");
      if (g != std::string::npos) {
        const auto u = toks(L[g]);
        al = real_tok(u.at(1), "alpha"), be = real_tok(u.at(2), "beta"), ga = real_tok(u.at(3), "gamma");
      }
      c = abc2cellv(real_tok(t.at(1), "a") / b2a, real_tok(t.at(2), "b") / b2a, real_tok(t.at(3), "c") / b2a, al, be, ga);
      break;
    }
  }
  c.dims = 3;
  w.cell = c;
  const size_t co = sub == std::string::npos ? loclab(L, "&COORD") : loclab(L, "&COORD", sub);
  if (co == std::string::npos) throw perr(path + ": Error: Unable to find &COORD field, this file cannot be loaded!");
  bool scaled = false;
  size_t i = co + 1;
  for (; i < L.size(); ++i) {
    const std::string l = L[i].substr(0, std::min<size_t>(200, L[i].size()));
    if (l.find("&END") != std::string::npos) break;
    if ((l.find("scaled") != std::string::npos || l.find("SCALED") != std::string::npos) && l.find('f') == std::string::npos && l.find('F') == std::string::npos) {
      scaled = true;
      continue;
    }
    const auto t = toks(l);
    double x[3];
    if (t.size() < 4 || !parse_fortran_real(t[1], x[0]) || !parse_fortran_real(t[2], x[1]) || !parse_fortran_real(t[3], x[2])) continue;
    std::string nm = t[0];
    if (nm.find('_') != std::string::npos) nm = nm.substr(0, nm.find('_'));
    std::string clean;
    for (char ch : nm)
      if (!(ch >= '0' && ch <= '9')) clean += ch; else clean += ' ';
    nm = name2(clean);
    const int z = elename2idx(nm);
    w.atoms.push_back(make_atom(z, z, {x[0], x[1], x[2]}));
  }
  for (++i; i < L.size(); ++i) {  // SCALED after the coordinates
    const std::string& l = L[i];
    if (l.find('&') != std::string::npos) break;
    if ((l.find("scaled") != std::string::npos || l.find("SCALED") != std::string::npos) && l.find('f') == std::string::npos && l.find('F') == std::string::npos) {
      scaled = true;
      break;
    }
  }
  for (Atom& a : w.atoms) {
    if (scaled) a.xyz_bohr = fract2cart(w.cell, a.xyz_bohr);
    else a.xyz_bohr = {a.xyz_bohr[0] / b2a, a.xyz_bohr[1] / b2a, a.xyz_bohr[2] / b2a};
  }
  guessnelec(w);
  return w;
}

/// readQEinp (fileIO.f90:2010): ibrav=0 only
Wavefunction read_qe_inp(const std::string& path) {
  Wavefunction w = base(path, "qe");
  const auto L = read_lines(path);
  size_t s = loclab(L, "&SYSTEM");
  if (s == std::string::npos) s = loclab(L, "&system");
  if (s == std::string::npos) throw perr(path + ": Error: &system field cannot be found!");
  double alat = 0;
  long nat = 0;
  auto after_eq = [&](const std::string& l) { return real_tok(toks(l.substr(l.find('=') + 1)).at(0), "value"); };
  for (size_t i = s + 1; i < L.size(); ++i) {
    const std::string& l = L[i];
    if (l.find('/') != std::string::npos) break;
    const size_t e = l.find('=');
    if (e == std::string::npos) continue;
    const auto k = toks(l.substr(0, e));
    if (k.empty()) continue;
    if (k[0] == "ibrav" && static_cast<long>(after_eq(l)) != 0) throw Unsupported(path + ": Error: Only ibrav=0 is supported!");
    if (k[0] == "nat") nat = static_cast<long>(after_eq(l));
    if (k[0] == "celldm(1)") alat = after_eq(l);
    if (k[0] == "a" || k[0] == "A") alat = after_eq(l) / b2a;
  }
  size_t c = loclab(L, "CELL_PARAMETERS");
  if (c == std::string::npos) c = loclab(L, "cell_parameters");
  if (c == std::string::npos) throw perr(path + ": Error: CELL_PARAMETERS card cannot be found!");
  const std::string& ch = L[c];
  const bool ang = ch.find("angstrom") != std::string::npos || ch.find("Angstrom") != std::string::npos, al = ch.find("alat") != std::string::npos;
  for (int k = 0; k < 3; ++k) {
    const auto t = toks(L.at(c + 1 + static_cast<size_t>(k)));
    for (int d = 0; d < 3; ++d) {
      double v = real_tok(t.at(static_cast<size_t>(d)), "cell");
      if (ang) v /= b2a;
      else if (al) v *= alat;
      w.cell.v[static_cast<size_t>(k)][static_cast<size_t>(d)] = v;
    }
  }
  w.cell.dims = 3;
  size_t a = loclab(L, "ATOMIC_POSITIONS");
  if (a == std::string::npos) a = loclab(L, "atomic_positions");
  if (a == std::string::npos) throw perr(path + ": Error: ATOMIC_POSITIONS card cannot be found!");
  const std::string& ah = L[a];
  const bool aang = ah.find("angstrom") != std::string::npos || ah.find("Angstrom") != std::string::npos, aal = ah.find("alat") != std::string::npos;
  for (long i = 0; i < nat; ++i) {
    const auto t = toks(L.at(a + 1 + static_cast<size_t>(i)));
    std::string nm = name2(t.at(0));
    const int z = elename2idx(nm);
    double x[3];
    for (int d = 0; d < 3; ++d) {
      x[d] = real_tok(t.at(static_cast<size_t>(d + 1)), "coordinate");
      if (aang) x[d] /= b2a;
      else if (aal) x[d] *= alat;
    }
    w.atoms.push_back(make_atom(z, z, {x[0], x[1], x[2]}));
  }
  guessnelec(w);
  return w;
}

/// readTurbomole (fileIO.f90:1479): $coord (Bohr) and $periodic/$lattice
Wavefunction read_turbomole(const std::string& path) {
  Wavefunction w = base(path, "turbomole");
  const auto L = read_lines(path);
  const size_t c = loclab(L, "$coord");
  for (size_t i = c + 1; i < L.size(); ++i) {
    const auto t = toks(L[i]);
    if (t.empty() || t[0].find('$') != std::string::npos) break;
    if (t.size() < 4) break;
    std::string nm = name2(t[3]);
    const int z = elename2idx(nm);
    w.atoms.push_back(make_atom(z, z, {real_tok(t[0], "x"), real_tok(t[1], "y"), real_tok(t[2], "z")}));
  }
  const size_t p = loclab(L, "$periodic");
  if (p != std::string::npos) {
    w.cell.dims = static_cast<int>(real_tok(toks(L[p]).at(1), "$periodic"));
    const size_t lt = loclab(L, "$lattice");
    if (lt == std::string::npos) throw perr(path + ": Error: Unable to find \"$lattice\"");
    auto row = [&](size_t r, int n, int k) {
      const auto t = toks(L.at(lt + 1 + r));
      for (int d = 0; d < n; ++d) w.cell.v[static_cast<size_t>(k)][static_cast<size_t>(d)] = real_tok(t.at(static_cast<size_t>(d)), "lattice");
    };
    if (w.cell.dims == 1) row(0, 1, 0);
    else if (w.cell.dims == 2) row(0, 2, 0), row(1, 2, 1);
    else if (w.cell.dims == 3) row(0, 3, 0), row(1, 3, 1), row(2, 3, 2);
  }
  guessnelec(w);
  return w;
}

}  // namespace

Wavefunction read_structure_file(const std::string& path, const std::string& ext) {
  Wavefunction w;
  if (ext == "chg") w = read_chg(path);
  else if (ext == "pqr") w = read_pdb_pqr(path, true);
  else if (ext == "pdb") w = read_pdb_pqr(path, false);
  else if (ext == "xyz") w = read_xyz(path);
  else if (ext == "gro") w = read_gro(path);
  else if (ext == "gjf") w = read_gjf(path);
  else if (ext == "mop") w = read_mop(path);
  else if (ext == "POSCAR") w = read_poscar(path);
  else if (ext == "mol") w = read_mol(path);
  else if (ext == "mol2") w = read_mol2(path);
  else if (ext == "cif") w = read_cif(path);
  else if (ext == "gauout") w = read_gaussian_out(path);
  else if (ext == "orcaout") w = read_orca_out(path);
  else if (ext == "orcainp") w = read_orca_inp(path);
  else if (ext == "cp2k") w = read_cp2k_inp(path);
  else if (ext == "qe") w = read_qe_inp(path);
  else if (ext == "turbomole") w = read_turbomole(path);
  else throw Unsupported(path + ": unknown structure file type " + ext);
  init_pbc_cell(w.cell);
  return w;
}

}  // namespace openmtf
