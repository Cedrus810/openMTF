// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
//
// Main menu 10: DOS.f90 (subroutine DOS). The curves are summed in the original's order. Corrected bugs of the
// original (docs/plans/P5_spectroscopy_excitation.md, "M3"):
//  - pseudo-Voigt: only the TDOS and the 2D LDOS weighted the Lorentzian part by 1-w; PDOS/OPDOS/LDOS/COHP did not.
//  - level files in eV with widths (type 4): the widths were divided by 27.2114 although the unit stays eV.
//  - degeneracies of beta orbitals were detected with the alpha energies.
//  - PES: line heights took the strength of the i-th orbital instead of the i-th occupied one, the strengths were
//    rescaled by the DOS unit, and the range check ignored the shift.
#include "openmtf/dos.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "fortran_fmt.hpp"
#include "gtf_integrals.hpp"
#include "openmtf/command_spec.hpp"
#include "openmtf/density.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/io.hpp"
#include "openmtf/orbloc.hpp"
#include "pbc.hpp"

namespace openmtf {
namespace {

constexpr double kAu2Ev = 27.2113838;
constexpr double kPi = 3.141592653589793;
constexpr int kMaxFragments = 10;
constexpr int kLdosLineEnergies = 200;

size_t U(int i) {
  return static_cast<size_t>(i);
}
std::string F(double x, int w, int d) {
  return detail::fmt_F(x, w, d);
}
std::string unit_text(DosUnit u) {
  return u == DosUnit::Ev ? " eV  " : " a.u.";
}

/// The working arrays of the original for the plotted set of levels.
struct Levels {
  int n = 0;       ///< imoend
  int offset = 0;  ///< first orbital of the set (nbasis for beta only)
  DosUnit unit = DosUnit::Hartree;
  std::vector<double> ene, occ, str, fwhm;  ///< size n
  std::vector<char> present;                ///< the orbital's own energy is not exactly zero
  double lo = 0, hi = 0, scale = 0, homo_shift = 0;
  double fwhm_max() const {
    return *std::max_element(fwhm.begin(), fwhm.end());
  }
  std::optional<double> homo() const {
    std::optional<double> h;
    for (int i = 0; i < n; ++i)
      if (occ[U(i)] > 0 && (!h || ene[U(i)] > *h))
        h = ene[U(i)];
    return h;
  }
  /// Orbitals too far outside the range are not evaluated.
  bool outside(int i, double fmax) const {
    return ene[U(i)] < lo - 3 * fmax || ene[U(i)] > hi + 3 * fmax;
  }
};

bool unrestricted(const Wavefunction& w) {
  return w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::UnrestrictedMC;
}

const std::vector<double>& energies(const DosInput& in) {
  return in.wfn ? in.wfn->energy : in.energy;
}
const std::vector<double>& occupations(const DosInput& in) {
  return in.wfn ? in.wfn->occ : in.occ;
}

void check_input(const DosInput& in) {
  if (in.wfn && !in.wfn->basis)
    throw std::invalid_argument(
        "This function is only available for input file containing basis function information (i.e. "
        ".mwfn/.fch/.molden/.gms) and plain text file with energy levels");
  const auto& e = energies(in);
  if (e.empty() || occupations(in).size() != e.size())
    throw std::invalid_argument("DOS: no energy levels");
  if (std::all_of(e.begin(), e.end(), [](double x) { return x == 0; }))
    throw std::invalid_argument("All orbitals have zero energy! In this case DOS cannot be plotted!");
}

/// getHOMOidx (sub.f90:4686), 0-based index of the (alpha) HOMO.
int homo_index(const Wavefunction& w) {
  int k = -1;
  if (w.kind == WfnKind::UnrestrictedSD) {
    for (int i = 0; i < w.nmo(); ++i)
      if (std::lround(w.occ[U(i)]) != 0 && w.spin[U(i)] == Spin::Alpha && (k < 0 || w.energy[U(i)] >= w.energy[U(k)]))
        k = i;
  } else {
    const long o = w.kind == WfnKind::RestrictedSD ? 2 : 1;
    for (int i = w.nmo() - 1; i >= 0 && k < 0; --i)
      if (std::lround(w.occ[U(i)]) == o)
        k = i;
  }
  if (k < 0)
    throw std::invalid_argument("COHP: cannot determine the HOMO of this wavefunction");
  return k;
}

Levels make_levels(const DosInput& in, const DosOptions& opt, bool cohp) {
  check_input(in);
  if (opt.npoints < 2)
    throw std::invalid_argument("DOS: at least 2 curve points are needed");
  if (opt.gaussian_weight < 0 || opt.gaussian_weight > 1)
    throw std::invalid_argument("DOS: the Gaussian weight must be in [0,1]");
  if (opt.fwhm && *opt.fwhm <= 0)
    throw std::invalid_argument("DOS: FWHM must be positive");
  const auto& e0 = energies(in);
  const bool u = in.wfn && unrestricted(*in.wfn), pbc = in.wfn && in.wfn->cell.dims > 0;
  if (!u && (opt.spin == DosSpin::Beta || opt.spin == DosSpin::Both))
    throw std::invalid_argument("DOS: a spin can only be chosen for unrestricted wavefunctions");
  const int nmo = static_cast<int>(e0.size()), half = u ? in.wfn->basis->nbasis() : nmo;
  if (u && nmo != 2 * half)
    throw std::invalid_argument("DOS: numbers of alpha and beta orbitals differ from the basis size");
  Levels s;
  s.n = opt.spin == DosSpin::Both ? nmo : half;
  s.offset = opt.spin == DosSpin::Beta ? half : 0;
  for (int i = 0; i < s.n; ++i) {
    const size_t k = U(i + s.offset);
    s.ene.push_back(e0[k]);
    s.occ.push_back(occupations(in)[k]);
    s.present.push_back(e0[k] != 0);
    s.str.push_back(in.strength.empty() ? 1.0 : in.strength[k]);
    s.fwhm.push_back(in.fwhm.empty() ? 0.05 : in.fwhm[k]);
  }
  s.lo = -0.8, s.hi = 0.2, s.scale = 0.1;
  auto mul = [](std::vector<double>& v, double f) {
    for (double& x : v)
      x = x * f;
  };
  auto div = [](std::vector<double>& v, double f) {
    for (double& x : v)
      x = x / f;
  };
  if (in.ev) {
    s.unit = DosUnit::Ev;
    mul(s.ene, kAu2Ev);
    s.lo = s.lo * kAu2Ev, s.hi = s.hi * kAu2Ev, s.scale = s.scale * kAu2Ev;
  } else if (pbc) {
    s.unit = DosUnit::Ev;
    std::fill(s.fwhm.begin(), s.fwhm.end(), 0.5);
    mul(s.ene, kAu2Ev);
    div(s.str, kAu2Ev);
    s.scale = s.scale * kAu2Ev;
    double h = -1e99, l = 0;  // scanned over the default set, whatever spin is plotted
    bool found = false;
    for (int i = 0; i < half && !found; ++i) {
      const double e = e0[U(i)] * kAu2Ev;
      if (occupations(in)[U(i)] > 0)
        h = std::max(h, e);
      else
        l = e, found = true;
    }
    s.lo = h - 8, s.hi = (found ? l : h) + 5;
  }
  if (cohp) {
    if (opt.unit && *opt.unit != DosUnit::Ev)
      throw std::invalid_argument("COHP is only available in eV");
    if (s.unit == DosUnit::Hartree)
      mul(s.ene, kAu2Ev);
    if (pbc)
      mul(s.str, kAu2Ev);
    s.unit = DosUnit::Ev;
    std::fill(s.fwhm.begin(), s.fwhm.end(), 0.5);
    s.scale = 1;
    const int k = homo_index(*in.wfn);
    s.lo = e0[U(k)] * kAu2Ev - 10;
    s.hi = e0[U(std::min(k + 1, nmo - 1))] * kAu2Ev + 3;
  } else if (opt.unit && *opt.unit != s.unit) {  // option 8
    if (*opt.unit == DosUnit::Ev) {
      mul(s.ene, kAu2Ev), mul(s.fwhm, kAu2Ev), div(s.str, kAu2Ev);
      s.lo = s.lo * kAu2Ev, s.hi = s.hi * kAu2Ev, s.scale = s.scale * kAu2Ev;
    } else {
      div(s.ene, kAu2Ev), div(s.fwhm, kAu2Ev), mul(s.str, kAu2Ev);
      s.lo = s.lo / kAu2Ev, s.hi = s.hi / kAu2Ev, s.scale = s.scale / kAu2Ev;
    }
    s.unit = *opt.unit;
  }
  if (opt.fwhm)
    std::fill(s.fwhm.begin(), s.fwhm.end(), *opt.fwhm);
  if (opt.scale)
    s.scale = *opt.scale;
  for (const auto& o : opt.overrides)
    for (int k : o.orbitals) {
      if (k < 1 || k > s.n)
        throw std::invalid_argument("DOS: orbital index out of range: " + std::to_string(k));
      using W = DosOverride::What;
      if (o.what == W::Fwhm && o.value <= 0)
        throw std::invalid_argument("DOS: FWHM must be positive");
      (o.what == W::Energy       ? s.ene
       : o.what == W::Occupation ? s.occ
       : o.what == W::Strength   ? s.str
                                 : s.fwhm)[U(k - 1)] = o.value;
    }
  double shift = opt.shift;
  if (opt.shift_homo) {
    const auto h = s.homo();
    if (!h)
      throw std::invalid_argument("DOS: no occupied orbital to shift to");
    shift = -*h;
  }
  for (double& x : s.ene)
    x = x + shift;
  s.lo = s.lo + shift, s.hi = s.hi + shift;
  if (opt.xlow)
    s.lo = *opt.xlow;
  if (opt.xhigh)
    s.hi = *opt.xhigh;
  if (!(s.hi > s.lo))
    throw std::invalid_argument("DOS: the upper energy limit must be larger than the lower one");
  return s;
}

/// Lorentzian and/or Gaussian contribution of every level, handed to add(level, point, value) level by level. For
/// the pseudo-Voigt function end_lorentz() runs between both parts (the curves are then multiplied by 1-w).
template <class Add, class EndLorentz>
void broaden(const Levels& s, const DosOptions& opt, const Eigen::VectorXd& x, bool skip_absent, Add add,
             EndLorentz end_lorentz) {
  const bool pv = opt.broadening == BroadeningFunction::PseudoVoigt;
  if (opt.broadening != BroadeningFunction::Gaussian)
    for (int i = 0; i < s.n; ++i) {
      if (skip_absent && !s.present[U(i)])
        continue;
      const double e = s.ene[U(i)], f = s.fwhm[U(i)], pre = s.str[U(i)] * 0.5 / kPi * f;
      for (Eigen::Index p = 0; p < x.size(); ++p)
        add(i, p, pre / ((x[p] - e) * (x[p] - e) + 0.25 * (f * f)));
    }
  if (pv)
    end_lorentz(1 - opt.gaussian_weight);
  if (opt.broadening != BroadeningFunction::Lorentzian)
    for (int i = 0; i < s.n; ++i) {
      if (skip_absent && !s.present[U(i)])
        continue;
      const double e = s.ene[U(i)], c = s.fwhm[U(i)] / 2.0 / std::sqrt(2 * std::log(2.0)),
                   a = s.str[U(i)] / (c * std::sqrt(2.0 * kPi));
      for (Eigen::Index p = 0; p < x.size(); ++p) {
        double t = a * std::exp(-((x[p] - e) * (x[p] - e)) / (2 * (c * c)));
        if (pv)
          t = opt.gaussian_weight * t;
        add(i, p, t);
      }
    }
}

Eigen::VectorXd energy_axis(double lo, double hi, int n) {
  const double step = (hi - lo) / (n - 1);
  Eigen::VectorXd x(n);
  for (int i = 0; i < n; ++i)
    x[i] = lo + i * step;
  return x;
}

DosResult start_result(const Levels& s, const DosOptions& opt) {
  DosResult r;
  r.unit = s.unit, r.xlow = s.lo, r.xhigh = s.hi, r.scale = s.scale;
  r.homo = s.homo();
  r.energy = s.ene, r.occ = s.occ, r.strength = s.str, r.fwhm = s.fwhm;
  r.x = energy_axis(s.lo, s.hi, opt.npoints);
  r.line_x = Eigen::VectorXd::Zero(3 * s.n);
  for (int i = 0; i < s.n; ++i)
    if (s.present[U(i)])
      r.line_x.segment(3 * i, 3).setConstant(s.ene[U(i)]);
  std::string t = detail::fmt_I(s.n, 6) + detail::fmt_I(s.unit == DosUnit::Ev ? 4 : 2, 6) + "\n";
  for (int i = 0; i < s.n; ++i)
    t += F(s.ene[U(i)], 18, 6) + F(s.occ[U(i)], 12, 6) + F(s.str[U(i)], 12, 6) + F(s.fwhm[U(i)], 12, 6) + "\n";
  r.levels_text = t;
  if (std::any_of(s.present.begin(), s.present.end(), [](char p) { return !p; }))
    r.report += " Note: There are orbitals with zero energy, they are automatically ignored\n";
  return r;
}

std::string homo_note(const DosResult& r) {
  return r.homo ? " HOMO level:" + F(*r.homo, 13, 5) + unit_text(r.unit) + "\n" : "";
}

/// 1-based list -> checked 0-based list.
std::vector<int> checked(const std::vector<int>& v, int n, const char* what) {
  if (v.empty())
    throw std::invalid_argument(std::string("DOS: empty fragment of ") + what);
  std::vector<int> o;
  for (int k : v) {
    if (k < 1 || k > n)
      throw std::invalid_argument(std::string("DOS: ") + what + " index out of range: " + std::to_string(k));
    o.push_back(k - 1);
  }
  return o;
}

std::vector<int> basis_centers(const Wavefunction& w) {
  std::vector<int> c;
  for (const auto& sh : w.basis->shells)
    c.insert(c.end(), U(sh.size()), sh.center);
  return c;
}

/// Fragments as 0-based basis functions (atoms expanded, in basis order).
std::vector<std::vector<int>> basis_fragments(const Wavefunction& w, const DosOptions& opt) {
  std::vector<std::vector<int>> out;
  const auto center = basis_centers(w);
  const int nb = static_cast<int>(center.size());
  for (const auto& f : opt.basis_fragments)
    out.push_back(checked(f, nb, "basis function"));
  for (const auto& f : opt.atom_fragments) {
    const auto atoms = checked(f, w.natoms(), "atom");
    std::vector<int> b;
    for (int i = 0; i < nb; ++i)
      if (std::find(atoms.begin(), atoms.end(), center[U(i)]) != atoms.end())
        b.push_back(i);
    out.push_back(b);
  }
  return out;
}

void check_fragments(const DosInput& in, const DosOptions& opt) {
  const size_t k = opt.atom_fragments.size() + opt.basis_fragments.size() + opt.mo_fragments.size();
  if ((!opt.atom_fragments.empty()) + (!opt.basis_fragments.empty()) + (!opt.mo_fragments.empty()) > 1)
    throw std::invalid_argument("DOS: atom, basis-function and orbital fragments cannot be combined");
  if (k > static_cast<size_t>(kMaxFragments))
    throw std::invalid_argument("DOS: at most 10 fragments can be defined");
  if (!in.wfn && (!opt.atom_fragments.empty() || !opt.basis_fragments.empty() || opt.opdos_nearest))
    throw std::invalid_argument("DOS: fragments need a wavefunction with basis functions");
}

/// nearest_atom (util.f90:314) of every atom.
std::vector<int> nearest_atoms(const Wavefunction& w) {
  if (w.natoms() < 2)
    throw std::invalid_argument("DOS: nearest-atom pairs need at least two atoms");
  const PbcFlags pf = pbc_flags(w.cell);
  std::vector<int> near;
  for (int i = 0; i < w.natoms(); ++i) {
    double best = 1e10;
    int k = 0;
    for (int j = 0; j < w.natoms(); ++j) {
      if (j == i)
        continue;
      const Vec3 &a = w.atoms[U(i)].xyz_bohr, &b = w.atoms[U(j)].xyz_bohr;
      const double d = w.cell.dims > 0 ? nearest_dist(w.cell, pf, a, b)
                                       : std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                                                   (a[2] - b[2]) * (a[2] - b[2]));
      if (d < best)
        best = d, k = j;
    }
    near.push_back(k);
  }
  return near;
}

/// OPfrag12 without the final factor: sum of c_i c_j M_ij between fragments 1 and 2, or between every atom and its
/// nearest atom when there is no fragment. `coef` has orbitals in rows; M[k] is used for spin k (0 alpha, 1 beta).
Eigen::VectorXd pair_population(const Wavefunction& w, const Levels& s, const std::vector<std::vector<int>>& frag,
                                const Eigen::MatrixXd& coef, const Eigen::MatrixXd& Ma, const Eigen::MatrixXd& Mb,
                                int nthreads) {
  const int nb = w.basis->nbasis();
  const bool near = frag.empty(), u = unrestricted(w);
  std::vector<int> close;
  std::vector<std::vector<int>> of_atom(U(w.natoms()));
  if (near) {
    close = nearest_atoms(w);
    const auto center = basis_centers(w);
    for (int i = 0; i < nb; ++i)
      of_atom[U(center[U(i)])].push_back(i);
  }
  const double fmax = s.fwhm_max();
  Eigen::VectorXd op = Eigen::VectorXd::Zero(s.n);
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
  for (int m = 0; m < s.n; ++m) {
    if (s.outside(m, fmax) || !s.present[U(m)])
      continue;
    const int k = m + s.offset;
    const Eigen::MatrixXd& M = u && k >= nb ? Mb : Ma;
    const Eigen::VectorXd c = coef.row(k).transpose();
    double t = 0;
    if (near) {
      for (int a = 0; a < w.natoms(); ++a)
        for (int i : of_atom[U(a)])
          for (int j : of_atom[U(close[U(a)])])
            t = t + c[i] * c[j] * M(i, j);
    } else {
      for (int i : frag[0])
        for (int j : frag[1])
          if (i != j)
            t = t + c[i] * c[j] * M(j, i);
    }
    op[m] = t;
  }
  return op;
}

std::string row(double x, int w, std::initializer_list<double> v, const Eigen::MatrixXd* pd, Eigen::Index i) {
  std::string o = F(x, w, 5);
  for (double y : v)
    o += F(y, 12, 6);
  if (pd)
    for (int k = 0; k < kMaxFragments; ++k)
      o += F(k < pd->cols() ? (*pd)(i, k) : 0.0, 12, 6);
  return o + "\n";
}

}  // namespace

DosInput read_dos_input(const std::string& path, bool beta) {
  std::string ext;
  if (const auto p = path.find_last_of("./"); p != std::string::npos && path[p] == '.')
    ext = path.substr(p + 1);
  std::transform(ext.begin(), ext.end(), ext.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  DosInput in;
  if (ext != "txt" && ext != "dat" && ext != "out" && ext != "log") {
    in.wfn = read_wavefunction(path);
    return in;
  }
  std::ifstream f(path);
  if (!f)
    throw ParseError(path, 0, "cannot open file");
  std::vector<std::string> l;
  for (std::string s; std::getline(f, s);)
    l.push_back(s);
  bool gaussian = false;
  for (size_t i = 0; i < l.size() && i < 100; ++i)
    gaussian = gaussian || l[i].find("Gaussian, Inc") != std::string::npos;
  auto fail = [&](size_t i, const std::string& what) -> void {
    throw ParseError(path, static_cast<long>(i) + 1, what);
  };
  if (gaussian) {
    size_t k = 0;
    while (k < l.size() && l[k].find("NBsUse=") == std::string::npos)
      ++k;
    std::string key;
    int n = 0;
    if (k == l.size() || !(std::istringstream(l[k]) >> key >> n) || n < 1)
      fail(k, "cannot read NBsUse=");
    const std::string head = "Orbital energies and kinetic energies";
    size_t p = 0;
    while (p < l.size() && l[p].find(head) == std::string::npos)
      ++p;
    if (p == l.size())
      fail(p, "cannot find orbital energies, don't forget using pop=full keyword");
    size_t pb = p + 1;
    while (pb < l.size() && l[pb].find(head + " (beta)") == std::string::npos)
      ++pb;
    const bool open = pb < l.size();
    if (beta && !open)
      throw std::invalid_argument("DOS: the file has no beta orbitals");
    if (beta)
      p = pb;
    for (size_t i = p + 2; i < p + 2 + U(n); ++i) {
      double e = 0;
      if (i >= l.size() || l[i].size() < 22 || !(std::istringstream(l[i].substr(21)) >> e))
        fail(i, "cannot read an orbital energy");
      in.energy.push_back(e);
      in.occ.push_back(l[i].substr(0, 21).find('O') != std::string::npos ? (open ? 1 : 2) : 0);
    }
    return in;
  }
  int n = 0, type = 0;
  if (l.empty() || !(std::istringstream(l[0]) >> n >> type) || n < 1 || type < 1 || type > 4)
    fail(0, "expected the number of levels and the type (1-4) of the data");
  in.ev = type >= 3;
  for (int i = 1; i <= n; ++i) {
    double e, o, s, w;
    std::istringstream t(U(i) < l.size() ? l[U(i)] : "");
    if (!(t >> e >> o))
      fail(U(i), "expected an energy and an occupation number");
    in.energy.push_back(in.ev ? e / kAu2Ev : e);
    in.occ.push_back(o);
    if (type % 2 == 1)
      continue;
    if (!(t >> s >> w) || w <= 0)
      fail(U(i), "expected a strength and a positive FWHM");
    in.strength.push_back(s);
    in.fwhm.push_back(w);
  }
  return in;
}

DosOverride dos_override_from_string(const std::string& text) {
  const auto a = text.find(':'), b = text.rfind(':');
  const std::string what = text.substr(0, a);
  DosOverride o;
  using W = DosOverride::What;
  if (what == "energy")
    o.what = W::Energy;
  else if (what == "occ")
    o.what = W::Occupation;
  else if (what == "strength")
    o.what = W::Strength;
  else if (what == "fwhm")
    o.what = W::Fwhm;
  else
    throw std::invalid_argument("expected energy|occ|strength|fwhm:INDICES:VALUE, got " + text);
  if (a == b)
    throw std::invalid_argument("expected energy|occ|strength|fwhm:INDICES:VALUE, got " + text);
  o.orbitals = parse_index_set(text.substr(a + 1, b - a - 1));
  size_t used = 0;
  const std::string v = text.substr(b + 1);
  try {
    o.value = std::stod(v, &used);
  } catch (const std::exception&) {
    used = 0;
  }
  if (used == 0 || used != v.size())
    throw std::invalid_argument("not a number: " + text);
  return o;
}

DosResult compute_dos(const DosInput& in, const DosOptions& opt) {
  const Levels s = make_levels(in, opt, false);
  check_fragments(in, opt);
  DosResult r = start_result(s, opt);
  const bool mo = !opt.mo_fragments.empty(), common = !opt.atom_fragments.empty() || !opt.basis_fragments.empty();
  if (opt.degeneracy_ev && common)
    throw std::invalid_argument("DOS: degeneracy cannot be shown together with PDOS");
  if (opt.opdos_nearest && (mo || common))
    throw std::invalid_argument("DOS: nearest-atom OPDOS cannot be combined with fragments");
  const DosMethod method = opt.method != DosMethod::Default  ? opt.method
                           : in.wfn && in.wfn->cell.dims > 0 ? DosMethod::Scpa
                                                             : DosMethod::Mulliken;
  const bool spatial = method == DosMethod::Hirshfeld || method == DosMethod::Becke;
  const int nfrag = static_cast<int>(opt.atom_fragments.size() + opt.basis_fragments.size() + opt.mo_fragments.size());
  const bool do_op = opt.opdos_nearest || (opt.opdos && common && nfrag >= 2 && !spatial);
  const double fmax = s.fwhm_max(),
               ediff =
                   opt.degeneracy_ev ? (s.unit == DosUnit::Ev ? *opt.degeneracy_ev : *opt.degeneracy_ev / kAu2Ev) : 0;
  Eigen::MatrixXd comp = Eigen::MatrixXd::Zero(s.n, nfrag);

  if (common && spatial) {
    if (!opt.basis_fragments.empty())
      throw std::invalid_argument("DOS: Hirshfeld and Becke fragments are defined by atoms");
    std::vector<int> orbs;
    for (int i = 0; i < s.n; ++i)
      orbs.push_back(i + s.offset);
    const Eigen::MatrixXd ac =
        orbital_atom_composition(*in.wfn, method == DosMethod::Hirshfeld ? 1 : 2, orbs, opt.nthreads, 0);
    for (int k = 0; k < nfrag; ++k)
      for (int a : checked(opt.atom_fragments[U(k)], in.wfn->natoms(), "atom"))
        for (int i = 0; i < s.n; ++i)
          comp(i, k) = comp(i, k) + ac(a, i);
  } else if (common || opt.opdos_nearest) {
    const Wavefunction& w = *in.wfn;
    const auto frag = basis_fragments(w, opt);
    const Eigen::MatrixXd S = method == DosMethod::Mulliken || do_op ? detail::basis_overlap(w) : Eigen::MatrixXd();
    const int nb = w.basis->nbasis();
#pragma omp parallel for schedule(dynamic) num_threads(opt.nthreads)
    for (int m = 0; m < s.n; ++m) {
      if (s.outside(m, fmax) || !s.present[U(m)])
        continue;
      const Eigen::VectorXd c = w.basis_coef.row(m + s.offset).transpose();
      double all = 0;
      for (int i = 0; i < nb; ++i)
        all = all + c[i] * c[i];
      if (all == 0)
        continue;
      for (int k = 0; k < nfrag; ++k) {
        double t = 0;
        for (int i : frag[U(k)]) {
          if (method == DosMethod::Scpa)
            t = t + c[i] * c[i] / all;
          else
            for (int j = 0; j < nb; ++j)
              t = t + c[i] * c[j] * S(j, i);
        }
        comp(m, k) = t;
      }
    }
    if (do_op)
      r.overlap_population = pair_population(w, s, frag, w.basis_coef, S, S, opt.nthreads) * 2;
  } else if (mo) {
    for (int k = 0; k < nfrag; ++k) {
      const auto set = checked(opt.mo_fragments[U(k)], s.n, "orbital");
      for (size_t a = 0; a < set.size();) {
        size_t nd = 1;
        if (opt.degeneracy_ev)
          for (size_t b = a + 1; b < set.size(); ++b)
            if (std::abs(s.ene[U(set[b])] - s.ene[U(set[a])]) < ediff)
              ++nd;
        comp(set[a], k) = static_cast<double>(nd);
        a += nd;
      }
    }
  }
  std::vector<double> deg(U(s.n), opt.degeneracy_ev ? 0.0 : 1.0);
  if (opt.degeneracy_ev)
    for (int i = 0; i < s.n;) {
      int nd = 1;
      for (int j = i + 1; j < s.n; ++j)
        if (std::abs(s.ene[U(i)] - s.ene[U(j)]) < ediff)
          ++nd;
      deg[U(i)] = nd;
      i += nd;
    }

  // Discrete lines
  r.line_tdos = Eigen::VectorXd::Zero(3 * s.n);
  r.line_pdos = Eigen::MatrixXd::Zero(3 * s.n, nfrag);
  if (do_op)
    r.line_opdos = Eigen::VectorXd::Zero(3 * s.n);
  for (int i = 0; i < s.n; ++i) {
    if (!s.present[U(i)])
      continue;
    const double st = s.str[U(i)];
    r.line_tdos[3 * i + 1] = opt.degeneracy_ev ? deg[U(i)] : st;
    for (int k = 0; k < nfrag; ++k)
      r.line_pdos(3 * i + 1, k) = opt.degeneracy_ev ? comp(i, k) : st * comp(i, k);
    if (do_op)
      r.line_opdos[3 * i + 1] = st * r.overlap_population[i];
  }
  // Curves
  const int np = opt.npoints;
  r.tdos = Eigen::VectorXd::Zero(np);
  r.pdos = Eigen::MatrixXd::Zero(np, nfrag);
  if (do_op)
    r.opdos = Eigen::VectorXd::Zero(np);
  broaden(
      s, opt, r.x, true,
      [&](int i, Eigen::Index p, double t) {
        r.tdos[p] = r.tdos[p] + t;
        for (int k = 0; k < nfrag; ++k)
          r.pdos(p, k) = r.pdos(p, k) + t * comp(i, k);
        if (do_op)
          r.opdos[p] = r.opdos[p] + t * r.overlap_population[i];
      },
      [&](double f) {
        r.tdos *= f, r.pdos *= f;
        if (do_op)
          r.opdos *= f;
      });
  r.tdos *= s.scale, r.pdos *= s.scale;
  if (do_op)
    r.opdos *= s.scale;

  const double step = (s.hi - s.lo) / (np - 1);
  auto center = [&](auto&& y) {
    double a = 0, b = 0;
    for (int p = 0; p < np; ++p)
      a = a + r.x[p] * y[p] * step, b = b + y[p] * step;
    return a / b;
  };
  r.tdos_center = center(r.tdos);
  r.report += "\n Center of TDOS:" + F(r.tdos_center, 12, 6) + unit_text(s.unit) + "\n";
  for (int k = 0; k < nfrag; ++k) {
    r.pdos_center.push_back(center(r.pdos.col(k)));
    r.report +=
        " Center of PDOS" + detail::fmt_I(k + 1, 3) + ":" + F(r.pdos_center.back(), 12, 6) + unit_text(s.unit) + "\n";
  }
  r.report += "\n" + homo_note(r);
  const Eigen::MatrixXd *lp = nfrag || do_op ? &r.line_pdos : nullptr, *cp = nfrag || do_op ? &r.pdos : nullptr;
  for (Eigen::Index i = 0; i < 3 * s.n; ++i)
    r.line_text += do_op ? row(r.line_x[i], 12, {r.line_tdos[i], r.line_opdos[i]}, lp, i)
                         : row(r.line_x[i], 12, {r.line_tdos[i]}, lp, i);
  for (Eigen::Index i = 0; i < np; ++i)
    r.curve_text += do_op ? row(r.x[i], 10, {r.tdos[i], r.opdos[i]}, cp, i) : row(r.x[i], 10, {r.tdos[i]}, cp, i);
  r.report += " Column 1: Energy (" + std::string(s.unit == DosUnit::Ev ? " eV" : " a.u.") + ")\n Column 2: TDOS\n";
  if (do_op)
    r.report += " Column 3: OPDOS\n Column 4-13: PDOS of fragment 1-10\n";
  else if (nfrag)
    r.report += " Column 3-12: PDOS of fragment 1-10\n";
  return r;
}

DosResult compute_cohp(const DosInput& in, const DosOptions& opt) {
  if (!in.wfn)
    throw std::invalid_argument("COHP needs a wavefunction with basis functions");
  const Levels s = make_levels(in, opt, true);
  check_fragments(in, opt);
  if (!opt.mo_fragments.empty() || opt.degeneracy_ev)
    throw std::invalid_argument("COHP: fragments are defined by atoms or basis functions");
  const Wavefunction& w = *in.wfn;
  const auto frag = basis_fragments(w, opt);
  if (!frag.empty() && frag.size() != 2)
    throw std::invalid_argument("COHP needs exactly two fragments, or none (nearest atoms)");
  std::string note;
  FockMatrices f = opt.fock_file.empty() ? fock_from_orbitals(w, &note) : load_fock_file(w, opt.fock_file, &note);
  Eigen::MatrixXd coef = w.basis_coef;
  if (opt.lowdin) {  // symmortho(1), sub.f90:1547
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(detail::basis_overlap(w));
    const Eigen::MatrixXd& V = es.eigenvectors();
    const Eigen::VectorXd q = es.eigenvalues().cwiseSqrt();
    const Eigen::MatrixXd X = V * q.asDiagonal() * V.transpose(),
                          Xi = V * q.cwiseInverse().asDiagonal() * V.transpose();
    coef = coef * X;
    f.alpha = Xi * f.alpha * Xi;
    if (f.beta.size())
      f.beta = Xi * f.beta * Xi;
  }
  DosResult r = start_result(s, opt);
  r.report += note;
  r.overlap_population = pair_population(w, s, frag, coef, f.alpha, f.beta, opt.nthreads) * 2 * kAu2Ev;
  r.line_cohp = Eigen::VectorXd::Zero(3 * s.n);
  for (int i = 0; i < s.n; ++i)
    if (s.present[U(i)])
      r.line_cohp[3 * i + 1] = s.str[U(i)] * r.overlap_population[i];
  r.cohp = Eigen::VectorXd::Zero(opt.npoints);
  broaden(
      s, opt, r.x, true, [&](int i, Eigen::Index p, double t) { r.cohp[p] = r.cohp[p] + t * r.overlap_population[i]; },
      [&](double k) { r.cohp *= k; });
  r.cohp *= s.scale;
  r.report += "\n" + homo_note(r);
  r.report += " Note: Only the orbitals involved in present plot and with non-zero value are shown below\n\n";
  r.report += "    Orb.   Occ.      Ene.(eV)    Spin     -COHP(eV)\n";
  static const char* spin[3] = {"A+B", " A ", " B "};
  for (int i = 0; i < s.n; ++i) {
    const double v = r.overlap_population[i];
    if (v == 0)
      continue;
    r.report += detail::fmt_I(i + 1, 7) + F(s.occ[U(i)], 8, 3) + F(s.ene[U(i)], 14, 4) + "     " +
                spin[static_cast<int>(w.spin[U(i + s.offset)])] + F(-v, 14, 6) + "\n";
    (s.occ[U(i)] == 0 ? r.cohp_unoccupied : r.cohp_occupied) += v;
  }
  r.report += "\n Sum of COHP of occupied levels:  " + F(r.cohp_occupied, 16, 4) + " eV\n";
  r.report += " Sum of COHP of unoccupied levels:" + F(r.cohp_unoccupied, 16, 4) + " eV\n";
  r.report += " Sum of COHP of all levels:       " + F(r.cohp_unoccupied + r.cohp_occupied, 16, 4) + " eV\n";
  r.report += " Note: Sum of COHP of occupied levels can be regarded as ICOHP\n";
  for (Eigen::Index i = 0; i < 3 * s.n; ++i)
    r.line_text += F(r.line_x[i], 12, 5) + F(-r.line_cohp[i], 20, 6) + "\n";
  for (Eigen::Index i = 0; i < opt.npoints; ++i)
    r.curve_text += F(r.x[i], 10, 5) + F(-r.cohp[i], 20, 6) + "\n";
  return r;
}

namespace {
/// phi_i(point)^2 of the plotted levels: points x levels, zero for levels far outside the range.
Eigen::MatrixXd squared_orbitals(const Wavefunction& w, const Levels& s, const std::vector<Vec3>& pts, int nthreads) {
  const double fmax = s.fwhm_max();
  std::vector<int> orbs, slot;
  for (int i = 0; i < s.n; ++i)
    if (!s.outside(i, fmax))
      orbs.push_back(i + s.offset), slot.push_back(i);
  Eigen::MatrixXd out = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(pts.size()), s.n);
  if (orbs.empty())
    return out;
  const Eigen::MatrixXd v = orbital_values(w, pts, orbs, EvalOptions{.nthreads = nthreads});
  for (size_t k = 0; k < slot.size(); ++k)
    out.col(slot[k]) = v.col(static_cast<Eigen::Index>(k)).cwiseAbs2();
  return out;
}

void check_ldos(const DosInput& in, const DosOptions& opt) {
  if (!in.wfn)
    throw std::invalid_argument("Local DOS needs a wavefunction");
  if (!opt.atom_fragments.empty() || !opt.basis_fragments.empty() || !opt.mo_fragments.empty() || opt.opdos_nearest ||
      opt.degeneracy_ev)
    throw std::invalid_argument("Local DOS does not use fragments or degeneracy");
}
}  // namespace

DosResult compute_ldos_point(const DosInput& in, const Vec3& point, const DosOptions& opt) {
  check_ldos(in, opt);
  const Levels s = make_levels(in, opt, false);
  DosResult r = start_result(s, opt);
  const Eigen::MatrixXd c = squared_orbitals(*in.wfn, s, {point}, opt.nthreads);
  r.line_ldos = Eigen::VectorXd::Zero(3 * s.n);
  for (int i = 0; i < s.n; ++i)
    if (s.present[U(i)])
      r.line_ldos[3 * i + 1] = s.str[U(i)] * c(0, i);
  r.ldos = Eigen::VectorXd::Zero(opt.npoints);
  broaden(
      s, opt, r.x, true, [&](int i, Eigen::Index p, double t) { r.ldos[p] = r.ldos[p] + t * c(0, i); },
      [&](double k) { r.ldos *= k; });
  r.ldos *= s.scale;
  r.report += homo_note(r) + " Point:" + F(point[0], 12, 6) + F(point[1], 12, 6) + F(point[2], 12, 6) + " Bohr\n";
  for (Eigen::Index i = 0; i < 3 * s.n; ++i)
    r.line_text += F(r.line_x[i], 10, 5) + detail::fmt_1PE(r.line_ldos[i], 15, 6, 2) + "\n";
  for (Eigen::Index i = 0; i < opt.npoints; ++i)
    r.curve_text += F(r.x[i], 10, 5) + detail::fmt_1PE(r.ldos[i], 15, 6, 2) + "\n";
  return r;
}

LdosLineResult compute_ldos_line(const DosInput& in, const Vec3& from, const Vec3& to, int n, const DosOptions& opt) {
  check_ldos(in, opt);
  if (n < 2)
    throw std::invalid_argument("Local DOS along a line needs at least 2 points");
  const Levels s = make_levels(in, opt, false);
  Vec3 v;
  for (size_t d = 0; d < 3; ++d)
    v[d] = (to[d] - from[d]) / (n - 1);
  const double dlen = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
  if (dlen == 0)
    throw std::invalid_argument("Local DOS along a line: both ends are the same point");
  std::vector<Vec3> pts;
  LdosLineResult r;
  r.unit = s.unit;
  r.position.resize(n);
  for (int i = 0; i < n; ++i) {
    pts.push_back({from[0] + v[0] * i, from[1] + v[1] * i, from[2] + v[2] * i});
    r.position[i] = dlen * i;
  }
  const Eigen::MatrixXd c = squared_orbitals(*in.wfn, s, pts, opt.nthreads);
  r.x = energy_axis(s.lo, s.hi, kLdosLineEnergies);
  r.map = Eigen::MatrixXd::Zero(kLdosLineEnergies, n);
  broaden(
      s, opt, r.x, false,
      [&](int i, Eigen::Index p, double t) {
        for (int q = 0; q < n; ++q)
          r.map(p, q) = r.map(p, q) + t * c(q, i);
      },
      [&](double k) { r.map *= k; });
  r.map *= s.scale;
  auto pt = [](const Vec3& a) { return F(a[0], 12, 6) + F(a[1], 12, 6) + F(a[2], 12, 6) + " Bohr\n"; };
  r.report = " Energy range: from" + F(s.lo, 12, 5) + " to" + F(s.hi, 12, 5) +
             (s.unit == DosUnit::Ev ? "  eV\n" : "  a.u.\n") + " Starting point:" + pt(from) +
             " End point:     " + pt(to);
  for (Eigen::Index p = 0; p < r.x.size(); ++p)
    for (int q = 0; q < n; ++q)
      r.text += F(r.x[p], 8, 3) + F(r.position[q], 10, 4) + detail::fmt_1PE(r.map(p, q), 16, 8, 2) + "\n";
  return r;
}

std::string dos_level_list(const DosResult& r) {
  std::string o;
  const std::string u = r.unit == DosUnit::Ev ? " eV" : " a.u.";
  for (size_t i = 0; i < r.energy.size(); ++i)
    o += " #" + detail::fmt_I(static_cast<long long>(i) + 1, 6) + "  Energy (" + u + "):" + F(r.energy[i], 15, 4) +
         "  Occ:" + F(r.occ[i], 6, 3) + "  Str:" + F(r.strength[i], 6, 3) + "  FWHM:" + F(r.fwhm[i], 8, 4) + "\n";
  return o;
}

PesResult compute_pes(const DosInput& in, const PesOptions& opt) {
  check_input(in);
  if (opt.npoints < 2 || !(opt.xhigh > opt.xlow))
    throw std::invalid_argument("PES: invalid energy range or number of points");
  if (opt.fwhm && *opt.fwhm <= 0)
    throw std::invalid_argument("PES: FWHM must be positive");
  PesResult r;
  const auto &e = energies(in), &occ = occupations(in);
  for (size_t i = 0; i < e.size(); ++i) {
    if (occ[i] == 0)
      continue;
    r.binding_energy.push_back(-(e[i] * kAu2Ev));
    r.strength.push_back(in.strength.empty() ? 1.0 : in.strength[i]);
    r.fwhm.push_back(in.fwhm.empty() ? 0.2 : in.ev ? in.fwhm[i] : in.fwhm[i] * kAu2Ev);
  }
  const int n = static_cast<int>(r.fwhm.size());
  if (n == 0)
    throw std::invalid_argument("PES: there is no occupied orbital");
  if (std::all_of(r.fwhm.begin(), r.fwhm.end(), [&](double w) { return w == r.fwhm[0]; }))
    std::fill(r.fwhm.begin(), r.fwhm.end(), 0.2);
  if (opt.fwhm)
    std::fill(r.fwhm.begin(), r.fwhm.end(), *opt.fwhm);
  const double lowest = *std::min_element(r.binding_energy.begin(), r.binding_energy.end());
  r.homo = -lowest;
  if (lowest + opt.shift > opt.xhigh)
    throw std::invalid_argument(
        "There is no molecular orbital in the current plotting range! You should increase the upper limit of the "
        "X-axis");
  r.x = energy_axis(opt.xlow, opt.xhigh, opt.npoints);
  r.y = Eigen::VectorXd::Zero(opt.npoints);
  r.line_x.resize(3 * n);
  r.line_y = Eigen::VectorXd::Zero(3 * n);
  r.report = " HOMO level:" + F(r.homo, 18, 4) + " eV\n";
  r.levels_text = detail::fmt_I(n, 6) + detail::fmt_I(4, 6) + "\n";
  for (int i = 0; i < n; ++i) {
    const double b = r.binding_energy[U(i)], be = b + opt.shift, st = r.strength[U(i)], w = r.fwhm[U(i)];
    r.line_x.segment(3 * i, 3).setConstant(be);
    r.line_y[3 * i + 1] = st;
    const double c = w / 2.0 / std::sqrt(2 * std::log(2.0)), a = st / (c * std::sqrt(2.0 * kPi));
    for (int p = 0; p < opt.npoints; ++p)
      r.y[p] = r.y[p] + a * std::exp(-((r.x[p] - be) * (r.x[p] - be)) / (2 * (c * c)));
    r.levels_text += F(-b, 18, 6) + F(1.0, 12, 6) + F(st, 12, 6) + F(w, 12, 6) + "\n";
    r.report += detail::fmt_I(i + 1, 6) + "  Str:" + F(st, 6, 2) + "  BE (org):" + F(b, 12, 3) +
                " (shifted):" + F(be, 12, 3) + "  FWHM:" + F(w, 5, 2) + " eV\n";
  }
  r.y *= opt.scale;
  for (Eigen::Index i = 0; i < 3 * n; ++i)
    r.line_text += F(r.line_x[i], 16, 6) + F(r.line_y[i], 12, 6) + "\n";
  for (int i = 0; i < opt.npoints; ++i)
    r.curve_text += F(r.x[i], 16, 6) + F(r.y[i], 12, 6) + "\n";
  return r;
}

}  // namespace openmtf
