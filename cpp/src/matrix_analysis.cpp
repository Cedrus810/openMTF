// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/matrix_analysis.hpp"
#include "fortran_fmt.hpp"
#include "openmtf/elements.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <fstream>

#include "openmtf/cmbis.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/tables.hpp"

#include "atomic_partition.hpp"
#include "openmtf/errors.hpp"
#include "linalg3.hpp"
#include "pbc.hpp"
#include "openmtf/grids.hpp"
#include "gtf_integrals.hpp"
#include "promol.hpp"
#include "fuzzy_evengrid.hpp"

namespace openmtf {

namespace {
/// Sbas: libcint overlap for isolated systems; periodic systems sum over the image cells (ask_Sbas_PBC -> genSbas)
Eigen::MatrixXd sbas(const Wavefunction& w) {
  return w.cell.dims > 0 ? detail::basis_overlap(w) : overlap(*w.basis, w.atoms);
}
}  // namespace
namespace {

bool unrestricted(const Wavefunction& w) {
  return w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::UnrestrictedMC;
}
bool open_shell(const Wavefunction& w) {
  return w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::RestrictedOpenShell ||
         w.kind == WfnKind::UnrestrictedMC;
}
void require_basis(const Wavefunction& w) {
  if (!w.basis || w.basis_coef.rows() == 0 || w.basis_coef.cols() == 0)
    throw std::invalid_argument("this analysis requires basis-function information");
}
Fragment checked_fragment(const Wavefunction& w, const std::optional<Fragment>& f) {
  if (!f) return {};
  Fragment out = *f;
  for (int a : out)
    if (a < 1 || a > w.natoms()) throw std::invalid_argument("fragment atom index out of range");
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
  return out;
}
std::string spin_name(Spin s) {
  if (s == Spin::Alpha) return "Alpha";
  if (s == Spin::Beta) return "Beta";
  return "Alpha&Beta";
}
int shell_column(const Wavefunction& w, int row) {
  return unrestricted(w) && row >= w.basis->nbasis() ? row - w.basis->nbasis() : row;
}
std::string atom_label(const Wavefunction& w, int i) {
  return std::to_string(i + 1) + "(" + w.atoms[static_cast<size_t>(i)].symbol + ")";
}

Eigen::VectorXd atom_sums(const Eigen::VectorXd& basis_values, const BasisLayout& layout, int natoms) {
  Eigen::VectorXd out = Eigen::VectorXd::Zero(natoms);
  for (int i = 0; i < natoms; ++i) {
    if (layout.atom_start[static_cast<size_t>(i)] < 0) continue;
    for (int mu = layout.atom_start[static_cast<size_t>(i)]; mu < layout.atom_end[static_cast<size_t>(i)]; ++mu)
      out[i] += basis_values[mu];
  }
  return out;
}

}  // namespace

Eigen::MatrixXd density_matrix(const Wavefunction& w, Spin spin) {
  require_basis(w);
  const int nb = w.basis->nbasis();
  Eigen::MatrixXd p = Eigen::MatrixXd::Zero(nb, nb);
  for (int row = 0; row < w.basis_coef.rows(); ++row) {
    double weight = 0.0;
    const Spin s = w.spin[static_cast<size_t>(row)];
    if (spin == Spin::AlphaBeta) weight = w.occ[static_cast<size_t>(row)];
    else if (s == Spin::AlphaBeta) weight = w.occ[static_cast<size_t>(row)] / 2.0;
    else if (s == spin) weight = w.occ[static_cast<size_t>(row)];
    if (weight == 0.0) continue;
    p.noalias() += weight * w.basis_coef.row(row).transpose() * w.basis_coef.row(row);
  }
  return p;
}

BasisLayout basis_layout(const Wavefunction& w) {
  require_basis(w);
  BasisLayout l;
  const int nb = w.basis->nbasis();
  l.basis_atom.resize(static_cast<size_t>(nb));
  l.basis_shell.resize(static_cast<size_t>(nb));
  l.basis_type.resize(static_cast<size_t>(nb));
  l.atom_start.assign(static_cast<size_t>(w.natoms()), -1);
  l.atom_end.assign(static_cast<size_t>(w.natoms()), -1);
  l.shell_start.resize(w.basis->shells.size());
  l.shell_end.resize(w.basis->shells.size());
  int i = 0;
  for (size_t sh = 0; sh < w.basis->shells.size(); ++sh) {
    const auto& s = w.basis->shells[sh];
    l.shell_start[sh] = i;
    if (l.atom_start[static_cast<size_t>(s.center)] < 0) l.atom_start[static_cast<size_t>(s.center)] = i;
    for (int k = 0; k < s.size(); ++k, ++i) {
      l.basis_atom[static_cast<size_t>(i)] = s.center;
      l.basis_shell[static_cast<size_t>(i)] = static_cast<int>(sh);
      l.basis_type[static_cast<size_t>(i)] = s.cart_types.empty() ? 1 : s.cart_types[static_cast<size_t>(k)];
    }
    l.shell_end[sh] = i;
    l.atom_end[static_cast<size_t>(s.center)] = i;
  }
  return l;
}

ChargeResult grid_charge_public(const Wavefunction& w, ChargeMethod method, const ChargeOptions& opts);
OrbCompResult grid_orbital_composition_impl(const Wavefunction& w, std::vector<int> orbitals,
                                          const OrbCompOptions& opts);

ChargeResult compute_charges(const Wavefunction& w, ChargeMethod method, const ChargeOptions& opts) {
  if (w.cell.dims > 0 && (method == ChargeMethod::Vdd || method == ChargeMethod::Becke || method == ChargeMethod::Adch ||
                          method == ChargeMethod::Chelpg || method == ChargeMethod::Mk || method == ChargeMethod::Resp))
    throw std::invalid_argument("Error: This method currently does not support periodic wavefunction!");  // population.f90:72
  if (method == ChargeMethod::Hirshfeld || method == ChargeMethod::Vdd || method == ChargeMethod::Becke ||
      method == ChargeMethod::HirshfeldI || method == ChargeMethod::Cm5 || method == ChargeMethod::Cm5Scaled ||
      method == ChargeMethod::Adch || method == ChargeMethod::Mbis)
    return grid_charge_public(w, method, opts);
  if (method == ChargeMethod::Qeq || method == ChargeMethod::Eem || method == ChargeMethod::Gasteiger)
    return empirical_charges(w, method, opts);
  if (method == ChargeMethod::Cmbis || method == ChargeMethod::Embis || method == ChargeMethod::Aembis) {
    // menu 7 -> 21/22/23 with default answers (no constraint, no double integration)
    const CmbisResult c = method == ChargeMethod::Cmbis ? cmbis(w) : (method == ChargeMethod::Embis ? embis(w) : aembis(w));
    ChargeResult r;
    r.method = method;
    r.charge = c.charge;  // printatmchg prints the raw charges for imode=0
    r.iterations = c.cycles;
    const int n = w.natoms();
    r.population = Eigen::VectorXd::Zero(n);
    r.alpha_population = Eigen::VectorXd::Zero(n);
    r.beta_population = Eigen::VectorXd::Zero(n);
    r.spin_population = Eigen::VectorXd::Zero(n);
    for (int i = 0; i < n; ++i) r.population[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - c.charge[i];
    if (opts.fragment) {
      double q = 0.0, pp = 0.0;
      for (int a : *opts.fragment) {
        q += r.charge[a - 1];
        pp += r.population[a - 1];
      }
      r.fragment_charge = q;
      r.fragment_population = pp;
    }
    return r;
  }
  require_basis(w);
  if (method != ChargeMethod::Mulliken && method != ChargeMethod::Lowdin &&
      method != ChargeMethod::Scpa && method != ChargeMethod::StoutPolitzer &&
      method != ChargeMethod::Bickelhaupt)
    throw std::invalid_argument("charge method is not implemented");
  const int nb = w.basis->nbasis();
  Eigen::MatrixXd s = sbas(w);
  const BasisLayout layout = basis_layout(w);
  Eigen::MatrixXd ca = w.basis_coef.topRows(nb).transpose();
  Eigen::MatrixXd cb = unrestricted(w) ? w.basis_coef.bottomRows(nb).transpose() : ca;
  Wavefunction tw = w;
  if (method == ChargeMethod::Lowdin) {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(s);
    if (es.info() != Eigen::Success) throw std::runtime_error("Lowdin orthogonalization failed");
    const Eigen::MatrixXd x = es.eigenvectors() * es.eigenvalues().cwiseSqrt().asDiagonal() *
                              es.eigenvectors().transpose();
    tw.basis_coef.topRows(nb) = w.basis_coef.topRows(nb) * x;
    if (unrestricted(w)) tw.basis_coef.bottomRows(nb) = w.basis_coef.bottomRows(nb) * x;
    s.setIdentity();
  }

  ChargeResult r;
  r.method = method;
  r.open_shell = open_shell(w);
  r.population = Eigen::VectorXd::Zero(w.natoms());
  r.alpha_population = Eigen::VectorXd::Zero(w.natoms());
  r.beta_population = Eigen::VectorXd::Zero(w.natoms());
  r.spin_population = Eigen::VectorXd::Zero(w.natoms());
  r.charge = Eigen::VectorXd::Zero(w.natoms());
  r.basis_population = Eigen::VectorXd::Zero(nb);
  r.basis_alpha_population = Eigen::VectorXd::Zero(nb);
  r.basis_beta_population = Eigen::VectorXd::Zero(nb);
  r.basis_spin_population = Eigen::VectorXd::Zero(nb);
  r.shell_population = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(w.basis->shells.size()));
  r.shell_alpha_population = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(w.basis->shells.size()));
  r.shell_beta_population = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(w.basis->shells.size()));
  r.shell_spin_population = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(w.basis->shells.size()));
  r.gross_atom = Eigen::MatrixXd::Zero(w.natoms(), w.natoms());

  auto mpa = [&](const Eigen::MatrixXd& p, Eigen::VectorXd& pop, Eigen::VectorXd& basis_pop,
                 Eigen::MatrixXd* gross) {
    const Eigen::MatrixXd ps = p.cwiseProduct(s);  // Fortran Ptot*Sbas is elementwise
    basis_pop.resize(nb);
    for (int i = 0; i < nb; ++i) basis_pop[i] = ps.row(i).sum();
    if (!r.open_shell || gross)
      for (int sh = 0; sh < static_cast<int>(w.basis->shells.size()); ++sh)
        for (int i = layout.shell_start[static_cast<size_t>(sh)]; i < layout.shell_end[static_cast<size_t>(sh)]; ++i)
          r.shell_population[sh] += basis_pop[i];
    for (int j = 0; j < w.natoms(); ++j) {
      if (layout.atom_start[static_cast<size_t>(j)] < 0) continue;
      pop[j] = 0.0;
      for (int i = 0; i < w.natoms(); ++i) {
        if (layout.atom_start[static_cast<size_t>(i)] < 0) continue;
        double block = 0.0;
        for (int mu = layout.atom_start[static_cast<size_t>(i)]; mu < layout.atom_end[static_cast<size_t>(i)]; ++mu)
          for (int nu = layout.atom_start[static_cast<size_t>(j)]; nu < layout.atom_end[static_cast<size_t>(j)]; ++nu)
            block += ps(mu, nu);
        if (gross) (*gross)(i, j) = block;
        pop[j] += block;
      }
    }
  };

  if (method == ChargeMethod::Mulliken || method == ChargeMethod::Lowdin) {
    mpa(density_matrix(tw, Spin::AlphaBeta), r.population, r.basis_population, &r.gross_atom);
    if (r.open_shell) {
      Eigen::VectorXd ab, bb;
      mpa(density_matrix(tw, Spin::Alpha), r.alpha_population, ab, nullptr);
      mpa(density_matrix(tw, Spin::Beta), r.beta_population, bb, nullptr);
      r.basis_alpha_population = ab;
      r.basis_beta_population = bb;
    } else {
      r.basis_alpha_population = r.basis_population;
      r.basis_beta_population = r.basis_population;
    }
    r.basis_spin_population = r.basis_alpha_population - r.basis_beta_population;
    auto shell_sums = [&](const Eigen::VectorXd& basis_pop) {
      Eigen::VectorXd sums = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(w.basis->shells.size()));
      for (int sh = 0; sh < static_cast<int>(w.basis->shells.size()); ++sh)
        for (int i = layout.shell_start[static_cast<size_t>(sh)]; i < layout.shell_end[static_cast<size_t>(sh)]; ++i)
          sums[sh] += basis_pop[i];
      return sums;
    };
    r.shell_alpha_population = shell_sums(r.basis_alpha_population);
    r.shell_beta_population = shell_sums(r.basis_beta_population);
    r.shell_spin_population = r.shell_alpha_population - r.shell_beta_population;
  } else {
    auto modified = [&](const Eigen::MatrixXd& c, const std::vector<double>& occ, bool beta,
                        Eigen::VectorXd& pop) {
      pop.setZero(w.natoms());
      for (int col = 0; col < nb; ++col) {
        const int row = beta && unrestricted(w) ? col + nb : col;
        if (row >= static_cast<int>(occ.size()) || occ[static_cast<size_t>(row)] == 0.0) continue;
        const double allsqr = c.col(col).squaredNorm();
        for (int atm = 0; atm < w.natoms(); ++atm) {
          const int lo = layout.atom_start[static_cast<size_t>(atm)];
          const int hi = layout.atom_end[static_cast<size_t>(atm)];
          if (lo < 0) continue;
          if (method == ChargeMethod::Scpa) {
            double local = 0.0;
            for (int mu = lo; mu < hi; ++mu) local += c(mu, col) * c(mu, col);
            if (allsqr != 0.0) {
              double weight = occ[static_cast<size_t>(row)];
              if (w.kind == WfnKind::RestrictedOpenShell)
                weight = (occ[static_cast<size_t>(row)] == 2.0 ||
                          (w.spin[static_cast<size_t>(row)] == Spin::Alpha && !beta)) ? 1.0 : 0.0;
              pop[atm] += weight * local / allsqr;
            }
          } else {
            double cross = 0.0;
            for (int mu = lo; mu < hi; ++mu) {
              const double cmu2 = c(mu, col) * c(mu, col);
              for (int nu = 0; nu < nb; ++nu) {
                if (mu == nu) continue;
                const double den = cmu2 + c(nu, col) * c(nu, col);
                if (den >= 1e-120) cross += cmu2 / den * c(mu, col) * c(nu, col) * s(mu, nu);
              }
            }
            double weight = occ[static_cast<size_t>(row)];
            if (w.kind == WfnKind::RestrictedOpenShell)
              weight = (occ[static_cast<size_t>(row)] == 2.0 ||
                        (w.spin[static_cast<size_t>(row)] == Spin::Alpha && !beta)) ? 1.0 : 0.0;
            pop[atm] += weight * (c.col(col).segment(lo, hi - lo).squaredNorm() + 2.0 * cross);
          }
        }

      }
    };
    if (method == ChargeMethod::Bickelhaupt) {
      auto bickel = [&](const Eigen::MatrixXd& p, Eigen::VectorXd& pop) {
        pop.setZero(w.natoms());
        for (int atm = 0; atm < w.natoms(); ++atm) {
          const int lo = layout.atom_start[static_cast<size_t>(atm)];
          const int hi = layout.atom_end[static_cast<size_t>(atm)];
          if (lo < 0) continue;
          for (int mu = lo; mu < hi; ++mu) {
            double cross = 0.0;
            for (int nu = 0; nu < nb; ++nu) {
              if (mu == nu) continue;
              const double den = p(mu, mu) + p(nu, nu);
              cross += den != 0.0 ? p(mu, mu) / den * p(mu, nu) * s(mu, nu)
                                  : p(mu, nu) * s(mu, nu) / 2.0;
            }
            pop[atm] += p(mu, mu) + 2.0 * cross;
          }
        }
      };
      bickel(density_matrix(w, Spin::AlphaBeta), r.population);
      if (r.open_shell) {
        bickel(density_matrix(w, Spin::Alpha), r.alpha_population);
        r.beta_population = r.population - r.alpha_population;
      }
    } else {
      modified(ca, w.occ, false, r.alpha_population);
      if (r.open_shell) modified(unrestricted(w) ? cb : ca, w.occ, true, r.beta_population);
      r.population = r.open_shell ? r.alpha_population + r.beta_population : r.alpha_population;
    }
  }
  r.spin_population = r.alpha_population - r.beta_population;
  for (int i = 0; i < w.natoms(); ++i) r.charge[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - r.population[i];
  const Fragment frag = checked_fragment(w, opts.fragment);
  if (!frag.empty()) {
    r.fragment_charge = 0.0;
    r.fragment_population = 0.0;
    r.fragment_spin_population = 0.0;
    for (int a : frag) {
      const int i = a - 1;
      *r.fragment_charge += r.charge[i];
      *r.fragment_population += r.population[i];
      *r.fragment_spin_population += r.spin_population[i];
    }
  }
  return r;
}

namespace {
std::string ffmt(double x, int w, int d) { return detail::fmt_F(x, w, d); }
std::string ifmt(long v, int w) {
  std::string s = std::to_string(v);
  if (s.size() > static_cast<size_t>(w)) return std::string(static_cast<size_t>(w), '*');
  return std::string(static_cast<size_t>(w) - s.size(), ' ') + s;
}
std::string a2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }
// GTFtype2name (define.f90), character(len=5)
std::string basis_label(const Shell& sh, int k) {
  static const char L[] = "SPDFGH";
  std::string n;
  if (sh.pure && sh.l >= 2) {  // spherical: m = 0, +1, -1, +2, -2, ...
    n = std::string(1, L[sh.l]) + (k == 0 ? std::string(" 0") : (k % 2 == 1 ? "+" : "-") + std::to_string((k + 1) / 2));
  } else {
    n = std::string(gtf_name(sh.cart_types.empty() ? 1 : sh.cart_types[static_cast<size_t>(k)]));
  }
  if (n.size() < 5) n += std::string(5 - n.size(), ' ');
  return n.substr(0, 5);
}
}  // namespace

// Screen output of population menu 7 -> 5..9 as Multiwfn prints it (MPA isel=1, MMPA, Bickelhaupt); other methods
// keep a short summary (their own reports are in ChargeResult::report when available).
std::string format_charge_report(const Wavefunction& w, const ChargeResult& r) {
  if (!r.report.empty()) return r.report;
  std::ostringstream o;
  const int n = w.natoms();
  auto nm = [&](int i) { return a2(w.atoms[static_cast<size_t>(i)].symbol); };
  double zsum = 0;
  for (const auto& a : w.atoms) zsum = zsum + a.nuclear_charge;
  const bool mpa = r.method == ChargeMethod::Mulliken || r.method == ChargeMethod::Lowdin;
  const bool mmpa = r.method == ChargeMethod::Scpa || r.method == ChargeMethod::StoutPolitzer;
  if (r.method == ChargeMethod::Lowdin) o << " Performing Lowdin orthogonalization, please wait...\n \n";
  if (mpa) {
    const BasisLayout l = basis_layout(w);
    const auto& shells = w.basis->shells;
    const int nb = static_cast<int>(l.basis_atom.size()), nsh = static_cast<int>(shells.size());
    std::vector<int> kin(static_cast<size_t>(nb));
    for (int sh = 0; sh < nsh; ++sh)
      for (int b = l.shell_start[static_cast<size_t>(sh)]; b < l.shell_end[static_cast<size_t>(sh)]; ++b)
        kin[static_cast<size_t>(b)] = b - l.shell_start[static_cast<size_t>(sh)];
    auto blabel = [&](int b) { return basis_label(shells[static_cast<size_t>(l.basis_shell[static_cast<size_t>(b)])], kin[static_cast<size_t>(b)]); };
    auto shname = [&](int sh) { return std::string(1, "SPDFGH"[shells[static_cast<size_t>(sh)].l]); };
    if (!r.open_shell) {
      o << " Population of basis functions:\n  Basis Type    Atom    Shell   Population\n";
      for (int b = 0; b < nb; ++b) {
        const int at = l.basis_atom[static_cast<size_t>(b)];
        o << ifmt(b + 1, 6) << "   " << blabel(b) << ifmt(at + 1, 5) << "(" << nm(at) << ")" << ifmt(l.basis_shell[static_cast<size_t>(b)] + 1, 5)
          << ffmt(r.basis_population[b], 13, 5) << "\n";
      }
      o << " \n Population of shells of basis functions:\n";
      std::vector<std::array<double, 6>> ang(static_cast<size_t>(n), std::array<double, 6>{});
      for (int sh = 0; sh < nsh; ++sh) {
        double sp = 0;
        for (int b = l.shell_start[static_cast<size_t>(sh)]; b < l.shell_end[static_cast<size_t>(sh)]; ++b) sp = sp + r.basis_population[b];
        const int at = shells[static_cast<size_t>(sh)].center;
        o << " Shell" << ifmt(sh + 1, 6) << " Type: " << shname(sh) << "    in atom" << ifmt(at + 1, 5) << "(" << nm(at) << ") :" << ffmt(sp, 9, 5) << "\n";
        ang[static_cast<size_t>(at)][static_cast<size_t>(shells[static_cast<size_t>(sh)].l)] += sp;
      }
      o << " \n Population of each type of angular moment orbitals:\n";
      double tot[6] = {0, 0, 0, 0, 0, 0};
      for (int i = 0; i < n; ++i) {
        o << " Atom" << ifmt(i + 1, 6) << "(" << nm(i) << ")";
        const char* lab[6] = {" s:", " p:", " d:", " f:", " g:", " h:"};
        for (int k = 0; k < 6; ++k) {
          o << lab[k] << ffmt(ang[static_cast<size_t>(i)][static_cast<size_t>(k)], 7, 4);
          tot[k] = tot[k] + ang[static_cast<size_t>(i)][static_cast<size_t>(k)];
        }
        o << "\n";
      }
      o << " Sum  s:" << ffmt(tot[0], 9, 4) << " p:" << ffmt(tot[1], 9, 4) << " d:" << ffmt(tot[2], 9, 4) << " f:" << ffmt(tot[3], 9, 4)
        << " g:" << ffmt(tot[4], 9, 4) << " h:" << ffmt(tot[5], 9, 4) << "\n";
      o << " \n Population of atoms:\n";
      for (int i = 0; i < n; ++i)
        o << " Atom" << ifmt(i + 1, 6) << "(" << nm(i) << ")    Population:" << ffmt(r.population[i], 12, 8) << "    Net charge:" << ffmt(r.charge[i], 12, 8) << "\n";
      o << " Total net charge:" << ffmt(zsum - r.population.sum(), 14, 8) << "\n";
    } else {
      o << " Population of basis functions:\n  Basis Type    Atom    Shell   Alpha pop.   Beta pop.  Total pop.   Spin pop.\n";
      for (int b = 0; b < nb; ++b) {
        const int at = l.basis_atom[static_cast<size_t>(b)];
        const double pa = r.basis_alpha_population[b], pb = r.basis_beta_population[b];
        o << ifmt(b + 1, 6) << "   " << blabel(b) << ifmt(at + 1, 5) << "(" << nm(at) << ")" << ifmt(l.basis_shell[static_cast<size_t>(b)] + 1, 5) << " "
          << ffmt(pa, 12, 5) << ffmt(pb, 12, 5) << ffmt(pa + pb, 12, 5) << ffmt(pa - pb, 12, 5) << "\n";
      }
      o << " \n Population of shells:\n Shell  Type     Atom     Alpha pop.  Beta pop.   Total pop.  Spin pop.\n";
      std::vector<std::array<double, 6>> aa(static_cast<size_t>(n), std::array<double, 6>{}), ab = aa;
      for (int sh = 0; sh < nsh; ++sh) {
        double pa = 0, pb = 0;
        for (int b = l.shell_start[static_cast<size_t>(sh)]; b < l.shell_end[static_cast<size_t>(sh)]; ++b) {
          pa = pa + r.basis_alpha_population[b];
          pb = pb + r.basis_beta_population[b];
        }
        const int at = shells[static_cast<size_t>(sh)].center, L = shells[static_cast<size_t>(sh)].l;
        o << ifmt(sh + 1, 5) << "     " << shname(sh) << ifmt(at + 1, 7) << "(" << nm(at) << ")" << ffmt(pa, 12, 5) << ffmt(pb, 12, 5) << ffmt(pa + pb, 12, 5)
          << ffmt(pa - pb, 12, 5) << "\n";
        aa[static_cast<size_t>(at)][static_cast<size_t>(L)] += pa;
        ab[static_cast<size_t>(at)][static_cast<size_t>(L)] += pb;
      }
      o << " \n Population of each type of angular moment atomic orbitals:\n     Atom    Type   Alpha pop.   Beta pop.    Total pop.   Spin pop.\n";
      const char* ln = "spdfgh";
      for (int i = 0; i < n; ++i)
        for (int k = 0; k < 6; ++k) {
          const double pa = aa[static_cast<size_t>(i)][static_cast<size_t>(k)], pb = ab[static_cast<size_t>(i)][static_cast<size_t>(k)];
          if (pa == 0.0 && pb == 0.0) continue;
          if (k == 0)
            o << ifmt(i + 1, 6) << "(" << nm(i) << ")    s";
          else
            o << "              " << ln[k];
          o << ffmt(pa, 13, 5) << ffmt(pb, 13, 5) << ffmt(pa + pb, 13, 5) << ffmt(pa - pb, 13, 5) << "\n";
        }
      o << " \n";
      for (int k = 0; k < 6; ++k) {
        double sa = 0, sb = 0;
        for (int i = 0; i < n; ++i) {
          sa = sa + aa[static_cast<size_t>(i)][static_cast<size_t>(k)];
          sb = sb + ab[static_cast<size_t>(i)][static_cast<size_t>(k)];
        }
        if (sa == 0.0 && sb == 0.0) continue;
        o << (k == 0 ? "     Total    s" : std::string("              ") + ln[k]) << ffmt(sa, 13, 5) << ffmt(sb, 13, 5) << ffmt(sa + sb, 13, 5)
          << ffmt(sa - sb, 13, 5) << "\n";
      }
      o << " \n Population of atoms:\n     Atom      Alpha pop.   Beta pop.    Spin pop.     Atomic charge\n";
      double tsp = 0;
      for (int i = 0; i < n; ++i) {
        o << ifmt(i + 1, 6) << "(" << nm(i) << ")" << ffmt(r.alpha_population[i], 13, 5) << ffmt(r.beta_population[i], 13, 5)
          << ffmt(r.spin_population[i], 13, 5) << ffmt(r.charge[i], 16, 5) << "\n";
        tsp = tsp + r.alpha_population[i] - r.beta_population[i];
      }
      o << " Total net charge:" << ffmt(r.charge.sum(), 12, 8) << "      Total spin electrons:" << ffmt(tsp, 12, 8) << "\n";
    }
    o << " \n";
    if (r.fragment_charge) {
      o << " Fragment charge:" << ffmt(*r.fragment_charge, 14, 8) << "\n Fragment population:" << ffmt(*r.fragment_population, 14, 8) << "\n";
      if (r.open_shell) o << " Fragment spin population:" << ffmt(*r.fragment_spin_population, 12, 8) << "\n";
    }
    return o.str();
  }
  if (mmpa || r.method == ChargeMethod::Bickelhaupt) {
    if (!r.open_shell) {
      for (int i = 0; i < n; ++i)
        o << " Atom" << ifmt(i + 1, 6) << "(" << nm(i) << ")  Population:" << ffmt(r.population[i], 12, 8) << "  Atomic charge:" << ffmt(r.charge[i], 12, 8) << "\n";
      o << " Total net charge:" << ffmt(zsum - r.population.sum(), 14, 8) << "\n";
    } else {
      o << (mmpa ? "     Atom      Alpha pop.    Beta pop.     Spin pop.      Charge\n" : "     Atom      Alpha pop.   Beta pop.    Spin pop.     Atomic charge\n");
      for (int i = 0; i < n; ++i)
        o << ifmt(i + 1, 6) << "(" << nm(i) << ")" << ffmt(r.alpha_population[i], 14, 8) << ffmt(r.beta_population[i], 14, 8)
          << ffmt(r.spin_population[i], 14, 8) << ffmt(r.charge[i], 14, 8) << "\n";
      if (mmpa)
        o << " Total net charge:" << ffmt(zsum - r.alpha_population.sum() - r.beta_population.sum(), 14, 8) << "   Total spin electrons:"
          << ffmt(r.alpha_population.sum() - r.beta_population.sum(), 12, 8) << "\n";
      else
        o << " Total net charge:" << ffmt(zsum - r.population.sum(), 14, 8) << "      Total spin electrons:"
          << ffmt(r.alpha_population.sum() - r.beta_population.sum(), 12, 8) << "\n";
    }
    if (r.fragment_charge) {
      o << " \n Fragment charge:" << ffmt(*r.fragment_charge, 14, 8) << "\n Fragment population:" << ffmt(*r.fragment_population, 14, 8) << "\n";
      if (r.open_shell) o << " Fragment spin population:" << ffmt(*r.fragment_spin_population, mmpa ? 14 : 12, 8) << "\n";
    }
    return o.str();
  }
  // other methods without their own report: short summary
  o << " Final atomic charges:\n";
  const Eigen::VectorXd& q = chg_charges(r);
  for (int i = 0; i < n; ++i) o << " Atom" << ifmt(i + 1, 5) << "(" << nm(i) << "): " << ffmt(q[i], 14, 8) << "\n";
  return o.str();
}

ChargeResult grid_charge_public(const Wavefunction& w, ChargeMethod method, const ChargeOptions& opts);
OrbCompResult grid_orbital_composition_impl(const Wavefunction& w, std::vector<int> orbitals,
                                          const OrbCompOptions& opts);

OrbCompResult orbital_composition(const Wavefunction& w, std::vector<int> orbitals,
                                  const OrbCompOptions& opts) {
  if (opts.method == OrbCompMethod::Hirshfeld || opts.method == OrbCompMethod::Becke ||
      opts.method == OrbCompMethod::HirshfeldI)
    return grid_orbital_composition_impl(w, std::move(orbitals), opts);
  require_basis(w);
  const int nb = w.basis->nbasis();
  if (orbitals.empty())
    for (int i = 0; i < w.nmo(); ++i) orbitals.push_back(i);
  const BasisLayout l = basis_layout(w);
  const Eigen::MatrixXd s = sbas(w);
  const OrbCompMethod base_method = opts.method == OrbCompMethod::FragmentMulliken ? OrbCompMethod::Mulliken
                                   : opts.method == OrbCompMethod::FragmentStoutPolitzer ? OrbCompMethod::StoutPolitzer
                                   : opts.method == OrbCompMethod::FragmentScpa ? OrbCompMethod::Scpa : opts.method;
  if ((opts.method == OrbCompMethod::FragmentMulliken || opts.method == OrbCompMethod::FragmentStoutPolitzer) &&
      (!opts.fragment1 || !opts.fragment2))
    throw std::invalid_argument("fragment composition methods require fragment1 and fragment2");
  if (opts.method == OrbCompMethod::FragmentScpa && !opts.fragment1)
    throw std::invalid_argument("fragment SCPA composition requires fragment1");
  const Fragment f1 = checked_fragment(w, opts.fragment1);
  const Fragment f2 = checked_fragment(w, opts.fragment2);
  auto in_fragment = [](const Fragment& f, int atom) {
    return std::find(f.begin(), f.end(), atom + 1) != f.end();
  };
  OrbCompResult result;
  for (int orb : orbitals) {
    if (orb < 0 || orb >= w.nmo()) throw std::invalid_argument("orbital index out of range");
    const int col = shell_column(w, orb);
    const Eigen::VectorXd c = w.basis_coef.row(orb).transpose();
    OrbitalComposition x;
    x.orbital = orb;
    x.spin_column = col;
    x.basis_local = c.cwiseAbs2();
    x.basis_cross = Eigen::VectorXd::Zero(nb);
    const double allsqr = x.basis_local.sum();
    for (int mu = 0; mu < nb; ++mu) {
      if (base_method == OrbCompMethod::Scpa) {
        if (allsqr != 0.0) x.basis_local[mu] /= allsqr;
      } else {
        for (int nu = 0; nu < nb; ++nu) {
          if (mu == nu) continue;
          if (base_method == OrbCompMethod::Mulliken)
            x.basis_cross[mu] += c[mu] * c[nu] * s(mu, nu);
          else {
            const double den = c[mu] * c[mu] + c[nu] * c[nu];
            if (den > 1e-30) x.basis_cross[mu] += c[mu] * c[mu] / den * 2.0 * c[mu] * c[nu] * s(mu, nu);
          }
        }
      }
    }
    x.basis_total = x.basis_local + x.basis_cross;
    x.shell_total = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(w.basis->shells.size()));
    for (int sh = 0; sh < static_cast<int>(w.basis->shells.size()); ++sh)
      for (int mu = l.shell_start[static_cast<size_t>(sh)]; mu < l.shell_end[static_cast<size_t>(sh)]; ++mu)
        x.shell_total[sh] += x.basis_total[mu];
    const Eigen::VectorXd atoms = 100.0 * atom_sums(x.basis_total, l, w.natoms());
    x.atom_total = atoms;
    x.delocalization_index = atoms.squaredNorm() / 100.0;
    for (int mu = 0; mu < nb; ++mu) {
      const int atm = l.basis_atom[static_cast<size_t>(mu)];
      if (!in_fragment(f1, atm)) continue;
      x.fragment1 += x.basis_local[mu];
      if (base_method == OrbCompMethod::Scpa) continue;
      for (int nu = 0; nu < nb; ++nu) {
        if (mu == nu) continue;
        const int atn = l.basis_atom[static_cast<size_t>(nu)];
        const double cross = c[mu] * c[nu] * s(mu, nu);
        if (in_fragment(f1, atn)) x.fragment_internal_cross += cross;
        else {
          if (base_method == OrbCompMethod::Mulliken) x.fragment_external_cross += cross;
          else {
            const double den = c[mu] * c[mu] + c[nu] * c[nu];
            if (den > 1e-30) x.fragment_external_cross += c[mu] * c[mu] / den * cross * 2.0;
          }
        }
        if (in_fragment(f2, atn)) {
          x.fragment12_total += 2.0 * cross;
          if (base_method == OrbCompMethod::Mulliken) x.fragment1_part += cross;
          else {
            const double den = c[mu] * c[mu] + c[nu] * c[nu];
            if (den > 1e-30) x.fragment1_part += c[mu] * c[mu] / den * cross * 2.0;
          }
        }
      }
    }
    x.fragment2_part = x.fragment12_total - x.fragment1_part;
    result.orbitals.push_back(std::move(x));
  }
  return result;
}

std::string format_orbital_composition(const Wavefunction& w, const OrbCompResult& result,
                                       const OrbCompOptions& opts) {
  std::ostringstream out;
  const BasisLayout l = basis_layout(w);
  const OrbCompMethod base_method = opts.method == OrbCompMethod::FragmentMulliken ? OrbCompMethod::Mulliken
                                   : opts.method == OrbCompMethod::FragmentStoutPolitzer ? OrbCompMethod::StoutPolitzer
                                   : opts.method == OrbCompMethod::FragmentScpa ? OrbCompMethod::Scpa : opts.method;
  for (const auto& x : result.orbitals) {
    out << "Orbital: " << x.orbital + 1 << "  Energy(a.u.): " << std::fixed << std::setprecision(6)
        << w.energy[static_cast<size_t>(x.orbital)] << "  Occ: " << w.occ[static_cast<size_t>(x.orbital)]
        << "  Type: " << spin_name(w.spin[static_cast<size_t>(x.orbital)]) << "\n";
    out << "  Basis Type    Atom    Shell      Local       Cross term        Total\n";
    for (int mu = 0; mu < x.basis_total.size(); ++mu) {
      if (std::abs(x.basis_total[mu]) * 100.0 <= opts.threshold) continue;
      const int atm = l.basis_atom[static_cast<size_t>(mu)];
      out << std::setw(6) << mu + 1 << "   " << gtf_name(l.basis_type[static_cast<size_t>(mu)])
          << std::setw(5) << atm + 1 << "(" << w.atoms[static_cast<size_t>(atm)].symbol << ")"
          << std::setw(5) << l.basis_shell[static_cast<size_t>(mu)] + 1 << std::fixed << std::setprecision(5)
          << std::setw(13) << x.basis_local[mu] * 100.0 << std::setw(13) << x.basis_cross[mu] * 100.0
          << std::setw(13) << x.basis_total[mu] * 100.0 << " %\n";
    }
    out << " Sum up all basis functions: " << x.basis_local.sum() * 100.0 << " %"
        << x.basis_cross.sum() * 100.0 << " %" << x.basis_total.sum() * 100.0 << " %\n";
    out << "Composition of each atom:\n";
    for (int atm = 0; atm < w.natoms(); ++atm)
      out << " Atom " << atom_label(w, atm) << " :" << std::setprecision(5) << std::setw(12)
          << x.atom_total[atm] << " %\n";
    out << " Orbital delocalization index: " << std::setprecision(2) << x.delocalization_index << "\n";
    if (opts.fragment1) {
      const double total = 100.0 * (x.fragment1 + x.fragment_internal_cross + x.fragment_external_cross);
      out << " Composition of the fragment: " << std::fixed << std::setprecision(5) << total << " %\n";
      if (base_method != OrbCompMethod::Scpa)
        out << " Fragment 1 part: " << x.fragment1_part * 100.0 << " %  Fragment 2 part: "
            << x.fragment2_part * 100.0 << " %  Total: " << x.fragment12_total * 100.0 << " %\n";
    }
  }
  return out.str();
}

BondOrderResult bond_order_matrix(const Wavefunction& w, BondOrderMethod method,
                                  const BondOrderOptions& opts) {
  require_basis(w);
  const BasisLayout l = basis_layout(w);
  const int nb = w.basis->nbasis();
  Eigen::MatrixXd s = sbas(w);
  Wavefunction tw = w;
  if (method == BondOrderMethod::Wiberg) {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(s);
    if (es.info() != Eigen::Success) throw std::runtime_error("Lowdin orthogonalization failed");
    const Eigen::MatrixXd x = es.eigenvectors() * es.eigenvalues().cwiseSqrt().asDiagonal() *
                              es.eigenvectors().transpose();
    tw.basis_coef.topRows(nb) = w.basis_coef.topRows(nb) * x;
    if (unrestricted(w)) tw.basis_coef.bottomRows(nb) = w.basis_coef.bottomRows(nb) * x;
    s.setIdentity();
  }
  BondOrderResult r;
  r.method = method;
  r.open_shell = open_shell(w);
  r.total = Eigen::MatrixXd::Zero(w.natoms(), w.natoms());
  r.alpha = Eigen::MatrixXd::Zero(w.natoms(), w.natoms());
  r.beta = Eigen::MatrixXd::Zero(w.natoms(), w.natoms());
  r.valence = Eigen::VectorXd::Zero(w.natoms());
  r.free_valence = Eigen::VectorXd::Zero(w.natoms());

  auto fill = [&](const Eigen::MatrixXd& p, Eigen::MatrixXd& bo, bool mayer) {
    const Eigen::MatrixXd ps = mayer ? Eigen::MatrixXd(p * s) : Eigen::MatrixXd(p.cwiseProduct(s));
    for (int i = 0; i < w.natoms(); ++i) {
      const int ilo = l.atom_start[static_cast<size_t>(i)];
      const int ihi = l.atom_end[static_cast<size_t>(i)];
      if (ilo < 0) continue;
      for (int j = i + 1; j < w.natoms(); ++j) {
        const int jlo = l.atom_start[static_cast<size_t>(j)];
        const int jhi = l.atom_end[static_cast<size_t>(j)];
        if (jlo < 0) continue;
        double v = 0.0;
        for (int mu = ilo; mu < ihi; ++mu)
          for (int nu = jlo; nu < jhi; ++nu)
            v += mayer ? ps(mu, nu) * ps(nu, mu) : ps(mu, nu);
        bo(i, j) = v;
      }
    }
    if (mayer) bo = (bo + bo.transpose()).eval();
    else bo = 2.0 * (bo + bo.transpose()).eval();
    for (int i = 0; i < w.natoms(); ++i) bo(i, i) = bo.row(i).sum();
  };

  if (method == BondOrderMethod::Mayer || method == BondOrderMethod::Wiberg ||
      method == BondOrderMethod::Mulliken) {
    const bool mayer = method != BondOrderMethod::Mulliken;
    fill(density_matrix(tw, Spin::AlphaBeta), r.total, mayer);
    if (r.open_shell) {
      fill(density_matrix(tw, Spin::Alpha), r.alpha, mayer);
      fill(density_matrix(tw, Spin::Beta), r.beta, mayer);
      if (mayer) {
        r.alpha *= 2.0;
        r.beta *= 2.0;
      }
    }
    if (mayer) {
      const Eigen::MatrixXd ps = density_matrix(tw, Spin::AlphaBeta) * s;
      for (int atm = 0; atm < w.natoms(); ++atm) {
        const int lo = l.atom_start[static_cast<size_t>(atm)];
        const int hi = l.atom_end[static_cast<size_t>(atm)];
        if (lo < 0) continue;
        double a = 0.0, b = 0.0;
        for (int mu = lo; mu < hi; ++mu) {
          a += 2.0 * ps(mu, mu);
          for (int nu = lo; nu < hi; ++nu) b += ps(mu, nu) * ps(nu, mu);
        }
        r.valence[atm] = a - b;
        r.free_valence[atm] = r.valence[atm] - (r.alpha(atm, atm) + r.beta(atm, atm));
        if (!r.open_shell) r.free_valence[atm] = 0.0;
      }
    }
  } else {
    throw std::invalid_argument("bond-order method is not implemented in P3-M1");
  }

  const Fragment f1 = checked_fragment(w, opts.fragment1);
  const Fragment f2 = checked_fragment(w, opts.fragment2);
  if (!f1.empty() && !f2.empty()) {
    r.fragment_alpha = r.fragment_beta = r.fragment_total = 0.0;
    for (int a : f1)
      for (int b : f2) {
        *r.fragment_alpha += r.alpha(a - 1, b - 1);
        *r.fragment_beta += r.beta(a - 1, b - 1);
        *r.fragment_total += r.total(a - 1, b - 1);
      }
  }
  return r;
}

std::string format_bond_order_report(const Wavefunction& w, const BondOrderResult& r,
                                     const BondOrderOptions& opts) {
  std::ostringstream out;
  const char* name = r.method == BondOrderMethod::Mayer ? "Mayer" : "Mulliken";
  out << name << " bond order analysis\n";
  out << " Bond orders with absolute value >= " << std::fixed << std::setprecision(6) << opts.threshold << "\n";
  int n = 0;
  for (int i = 0; i < w.natoms(); ++i)
    for (int j = i + 1; j < w.natoms(); ++j) {
      if (std::abs(r.total(i, j)) < opts.threshold) continue;
      out << " #" << std::setw(5) << ++n << ": " << atom_label(w, i) << " " << atom_label(w, j);
      if (r.open_shell)
        out << " Alpha: " << std::setprecision(6) << r.alpha(i, j) << " Beta: " << r.beta(i, j)
            << " Total: " << r.total(i, j);
      else out << std::setprecision(8) << std::setw(14) << r.total(i, j);
      out << "\n";
    }
  if (r.method == BondOrderMethod::Mayer) {
    out << "Total valences and free valences defined by Mayer:\n";
    for (int i = 0; i < w.natoms(); ++i)
      out << " Atom " << atom_label(w, i) << " :" << std::fixed << std::setprecision(8)
          << std::setw(14) << r.valence[i] << std::setw(14) << r.free_valence[i] << "\n";
  }
  if (r.fragment_total) {
    out << "The bond order between fragments 1 and 2:";
    if (r.open_shell) out << " Alpha: " << *r.fragment_alpha << " Beta: " << *r.fragment_beta;
    out << " Total: " << *r.fragment_total << "\n";
  }
  return out.str();
}

BondOrderOrbitalContribution decompose_mulliken_bond_order(const Wavefunction& w, int atom1, int atom2,
                                                          int orbital) {
  require_basis(w);
  if (atom1 < 1 || atom1 > w.natoms() || atom2 < 1 || atom2 > w.natoms())
    throw std::invalid_argument("atom index out of range");
  if (orbital < 0 || orbital >= w.nmo()) throw std::invalid_argument("orbital index out of range");
  const BasisLayout l = basis_layout(w);
  const Eigen::MatrixXd s = sbas(w);
  const int i = atom1 - 1, j = atom2 - 1;
  if (l.atom_start[static_cast<size_t>(i)] < 0 || l.atom_start[static_cast<size_t>(j)] < 0)
    throw std::invalid_argument("atom has no basis functions");
  double v = 0.0;
  for (int mu = l.atom_start[static_cast<size_t>(i)]; mu < l.atom_end[static_cast<size_t>(i)]; ++mu)
    for (int nu = l.atom_start[static_cast<size_t>(j)]; nu < l.atom_end[static_cast<size_t>(j)]; ++nu)
      v += w.occ[static_cast<size_t>(orbital)] * w.basis_coef(orbital, mu) * w.basis_coef(orbital, nu) * s(mu, nu);
  return {orbital, w.occ[static_cast<size_t>(orbital)], w.energy[static_cast<size_t>(orbital)], 2.0 * v};
}

namespace {

double mayer_pair_raw(const Eigen::MatrixXd& p, const Eigen::MatrixXd& s, const BasisLayout& l,
                      int atom1, int atom2) {
  const int i = atom1 - 1, j = atom2 - 1;
  if (l.atom_start[static_cast<size_t>(i)] < 0 || l.atom_start[static_cast<size_t>(j)] < 0)
    throw std::invalid_argument("atom has no basis functions");
  const Eigen::MatrixXd ps = p * s;
  double v = 0.0;
  for (int mu = l.atom_start[static_cast<size_t>(i)]; mu < l.atom_end[static_cast<size_t>(i)]; ++mu)
    for (int nu = l.atom_start[static_cast<size_t>(j)]; nu < l.atom_end[static_cast<size_t>(j)]; ++nu)
      v += ps(mu, nu) * ps(nu, mu);
  return v;
}

double calcmultibndord_do(int n, const Fragment& atoms, const Eigen::MatrixXd& ps, const BasisLayout& l) {
  if (n == 2) {
    const int i = atoms[0] - 1, j = atoms[1] - 1;
    double result = 0.0;
    for (int ib = l.atom_start[static_cast<size_t>(j)]; ib < l.atom_end[static_cast<size_t>(j)]; ++ib)
      for (int ia = l.atom_start[static_cast<size_t>(i)]; ia < l.atom_end[static_cast<size_t>(i)]; ++ia)
        result += ps(ia, ib) * ps(ib, ia);
    return result;
  }
  const int nb = static_cast<int>(ps.rows());
  Eigen::MatrixXd mat1 = Eigen::MatrixXd::Zero(nb, nb);
  Eigen::MatrixXd mat2 = ps;
  const int kbeg = l.atom_start[static_cast<size_t>(atoms[0] - 1)];
  const int kend = l.atom_end[static_cast<size_t>(atoms[0] - 1)];
  bool calc1 = true;
  for (int icontract = 1; icontract <= n - 2; ++icontract) {
    const int iatm = n - icontract;
    const int jatm = iatm + 1;
    const int ibeg = l.atom_start[static_cast<size_t>(atoms[iatm - 1] - 1)];
    const int iend = l.atom_end[static_cast<size_t>(atoms[iatm - 1] - 1)];
    const int jbeg = l.atom_start[static_cast<size_t>(atoms[jatm - 1] - 1)];
    const int jend = l.atom_end[static_cast<size_t>(atoms[jatm - 1] - 1)];
    if (calc1) {
      for (int ibas = ibeg; ibas < iend; ++ibas)
        for (int kbas = kbeg; kbas < kend; ++kbas) {
          double sum = 0.0;
          for (int jbas = jbeg; jbas < jend; ++jbas) sum += ps(ibas, jbas) * mat2(jbas, kbas);
          mat1(ibas, kbas) = sum;
        }
    } else {
      for (int ibas = ibeg; ibas < iend; ++ibas)
        for (int kbas = kbeg; kbas < kend; ++kbas) {
          double sum = 0.0;
          for (int jbas = jbeg; jbas < jend; ++jbas) sum += ps(ibas, jbas) * mat1(jbas, kbas);
          mat2(ibas, kbas) = sum;
        }
    }
    calc1 = !calc1;
  }
  double result = 0.0;
  const int jbeg = l.atom_start[static_cast<size_t>(atoms[1] - 1)];
  const int jend = l.atom_end[static_cast<size_t>(atoms[1] - 1)];
  for (int ibas = l.atom_start[static_cast<size_t>(atoms[0] - 1)];
       ibas < l.atom_end[static_cast<size_t>(atoms[0] - 1)]; ++ibas) {
    double sum = 0.0;
    for (int jbas = jbeg; jbas < jend; ++jbas)
      sum += ps(ibas, jbas) * (calc1 ? mat2(jbas, ibas) : mat1(jbas, ibas));
    result += sum;
  }
  return result;
}

double calcmultibndord(int n, Fragment atoms, const Eigen::MatrixXd& ps, const BasisLayout& l, int type) {
  if (type == 0) return calcmultibndord_do(n, atoms, ps, l);
  if (type == 1) {
    Fragment rev(n);
    for (int i = 0; i < n; ++i) rev[i] = atoms[n - 1 - i];
    return (calcmultibndord_do(n, atoms, ps, l) + calcmultibndord_do(n, rev, ps, l)) / 2.0;
  }
  if (type != 2) throw std::invalid_argument("MCBO type must be 0, 1 or 2");
  // Multiwfn fullarrange permutes positions, not distinct atom labels. Keep
  // duplicate labels so e.g. (1,2,4,1) contributes all 4! positional orders.
  std::vector<int> perm(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) perm[static_cast<size_t>(i)] = i;
  double result = 0.0;
  do {
    Fragment ordered(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) ordered[static_cast<size_t>(i)] = atoms[static_cast<size_t>(perm[static_cast<size_t>(i)])];
    result += calcmultibndord_do(n, ordered, ps, l);
  } while (std::next_permutation(perm.begin(), perm.end()));
  return result / (2.0 * n);
}

double normalized_mcbo(double v, int n) {
  if (v == 0.0) return 0.0;
  return v / std::abs(v) * std::pow(std::abs(v), 1.0 / n);
}

}  // namespace

std::string multicenter_search_text(const Wavefunction& w, int ncen, double thres, const McboOptions& opts) {
  require_basis(w);
  if (ncen < 3 || ncen > 6) throw std::invalid_argument("automatic multicenter search is for 3 to 6 centers");
  const BasisLayout l = basis_layout(w);
  const Eigen::MatrixXd ps = density_matrix(w, Spin::AlphaBeta) * sbas(w);  // PSmattot
  std::string o;
  if (open_shell(w)) o += "Note: The bond order considered here comes from mixed alpha&beta density matrix\n";
  o += " \n Input magnitude threshold for printing bond orders, e.g. 0.03\n";
  if (ncen != 3) o += " Note: The search may be not exhaustive. Please wait...\n";
  const int nat = w.natoms();
  int nfound = 0;
  double maxbo = 0;
  Fragment maxcen(static_cast<size_t>(ncen));
  Fragment cen(static_cast<size_t>(ncen));
  auto line = [&](const Fragment& c, double v) {
    std::string t;
    for (int a : c) t += detail::fmt_I(a, 6);
    return t + "  Result:" + detail::fmt_F(v, 10, 6) + "  Normalized:" + detail::fmt_F(v / std::abs(v) * std::pow(std::abs(v), 1.0 / ncen), 10, 5) + "\n";
  };
  // nested loops i < j < k < ... in the original order; each combination forward and reversed (invarr)
  std::vector<int> idx(static_cast<size_t>(ncen));
  std::function<void(int, int)> rec = [&](int depth, int from) {
    if (depth == ncen) {
      for (int q = 0; q < ncen; ++q) cen[static_cast<size_t>(q)] = idx[static_cast<size_t>(q)];
      for (int iseq = 1; iseq <= 2; ++iseq) {
        if (iseq == 2) std::reverse(cen.begin(), cen.end());
        const double acc = calcmultibndord(ncen, cen, ps, l, opts.type);
        if (std::abs(acc) >= thres) {
          o += line(cen, acc);
          ++nfound;
        }
        // the original compares |accum| with the signed maximum (bug: a negative maximum is replaced by any later
        // value); openMTF compares magnitudes (P6-R ledger)
        if (std::abs(acc) > std::abs(maxbo)) {
          maxbo = acc;
          maxcen = cen;
        }
      }
      return;
    }
    for (int a = from; a <= nat; ++a) {
      idx[static_cast<size_t>(depth)] = a;
      rec(depth + 1, a + 1);
    }
  };
  rec(0, 1);
  if (nfound == 0) return o + " No multi-center bonds above criteria were found\n";
  o += " \n The maximum bond order is\n" + line(maxcen, maxbo);
  return o;
}

McboResult multicenter_bond_order(const Wavefunction& w, const Fragment& atoms, const McboOptions& opts) {
  require_basis(w);
  if (atoms.size() < 2) throw std::invalid_argument("multicenter bond order needs at least two atoms");
  for (int a : atoms)
    if (a < 1 || a > w.natoms()) throw std::invalid_argument("multicenter atom index out of range");
  const int n = static_cast<int>(atoms.size());
  const BasisLayout l = basis_layout(w);
  const Eigen::MatrixXd s = sbas(w);
  McboResult r;
  r.mixed = calcmultibndord(n, atoms, density_matrix(w, Spin::AlphaBeta) * s, l, opts.type);
  r.normalized_mixed = normalized_mcbo(r.mixed, n);
  if (open_shell(w)) {
    const double factor = std::pow(2.0, n - 1);
    r.alpha = factor * calcmultibndord(n, atoms, density_matrix(w, Spin::Alpha) * s, l, opts.type);
    r.beta = factor * calcmultibndord(n, atoms, density_matrix(w, Spin::Beta) * s, l, opts.type);
    r.total = r.alpha + r.beta;
    r.normalized_total = normalized_mcbo(r.total, n);
  } else {
    r.total = r.mixed;
    r.normalized_total = r.normalized_mixed;
  }
  return r;
}

OrbitalPerturbationResult orbital_perturbed_mayer(const Wavefunction& w, int atom1, int atom2) {
  require_basis(w);
  const BasisLayout l = basis_layout(w);
  const Eigen::MatrixXd s = sbas(w);
  const Eigen::MatrixXd p0 = density_matrix(w, Spin::AlphaBeta);
  OrbitalPerturbationResult r;
  if (!open_shell(w)) {
    r.before_total = mayer_pair_raw(p0, s, l, atom1, atom2);
    for (int orb = 0; orb < w.nmo(); ++orb) {
      if (w.occ[static_cast<size_t>(orb)] <= 1e-10) continue;
      Eigen::MatrixXd p = p0;
      const auto c = w.basis_coef.row(orb).transpose();
      p -= w.occ[static_cast<size_t>(orb)] * c * c.transpose();
      const double value = mayer_pair_raw(p, s, l, atom1, atom2);
      r.perturbations.push_back({orb, w.occ[static_cast<size_t>(orb)], w.energy[static_cast<size_t>(orb)],
                                 0.0, 0.0, value, value - r.before_total});
    }
  } else {
    const Eigen::MatrixXd pa0 = density_matrix(w, Spin::Alpha);
    const Eigen::MatrixXd pb0 = density_matrix(w, Spin::Beta);
    r.before_alpha = 2.0 * mayer_pair_raw(pa0, s, l, atom1, atom2);
    r.before_beta = 2.0 * mayer_pair_raw(pb0, s, l, atom1, atom2);
    r.before_total = r.before_alpha + r.before_beta;
    for (int orb = 0; orb < w.nmo(); ++orb) {
      if (w.occ[static_cast<size_t>(orb)] <= 1e-10) continue;
      Eigen::MatrixXd pa = pa0, pb = pb0;
      const Eigen::VectorXd c = w.basis_coef.row(orb).transpose();
      const Spin spin = w.spin[static_cast<size_t>(orb)];
      if (unrestricted(w)) {
        if (spin == Spin::Beta) pb -= w.occ[static_cast<size_t>(orb)] * c * c.transpose();
        else pa -= w.occ[static_cast<size_t>(orb)] * c * c.transpose();
      } else {
        if (spin == Spin::AlphaBeta) {
          pa -= c * c.transpose();
          pb -= c * c.transpose();
        } else pa -= c * c.transpose();
      }
      const double a = 2.0 * mayer_pair_raw(pa, s, l, atom1, atom2);
      const double b = 2.0 * mayer_pair_raw(pb, s, l, atom1, atom2);
      r.perturbations.push_back({orb, w.occ[static_cast<size_t>(orb)], w.energy[static_cast<size_t>(orb)],
                                 a, b, a + b, a + b - r.before_total});
    }
  }
  for (const auto& p : r.perturbations) r.summed_variance += p.variance;
  return r;
}

Av1245Result av1245(const Wavefunction& w, const Fragment& atoms) {
  require_basis(w);
  if (atoms.size() < 4) throw std::invalid_argument("AV1245 needs at least four atoms");
  for (int a : atoms)
    if (a < 1 || a > w.natoms()) throw std::invalid_argument("AV1245 atom index out of range");
  const int n = static_cast<int>(atoms.size());
  const BasisLayout l = basis_layout(w);
  const Eigen::MatrixXd s = sbas(w);
  const Eigen::MatrixXd p = density_matrix(w, Spin::AlphaBeta) * s;
  Eigen::MatrixXd pa, pb;
  if (open_shell(w)) {
    pa = density_matrix(w, Spin::Alpha) * s;
    pb = density_matrix(w, Spin::Beta) * s;
  }
  Av1245Result r;
  r.avmin = std::numeric_limits<double>::infinity();
  for (int i = 0; i < n; ++i) {
    Fragment four;
    for (int offset : {0, 1, 3, 4}) four.push_back(atoms[static_cast<size_t>((i + offset) % n)]);
    double value;
    if (open_shell(w)) {
      const double a = calcmultibndord(4, four, pa, l, 2);
      const double b = calcmultibndord(4, four, pb, l, 2);
      value = 8.0 * (a + b);
    } else value = calcmultibndord(4, four, p, l, 2);
    value /= 3.0;
    r.four_center.push_back(value);
    if (std::abs(value) < r.avmin) {
      r.avmin = std::abs(value);
      r.avmin_atoms = four;
    }
  }
  for (double v : r.four_center) r.av1245 += v;
  r.av1245 /= n;
  return r;
}

Eigen::VectorXd adc_correct(const Wavefunction& w, const Eigen::VectorXd& q_in, const std::vector<Eigen::Vector3d>& dip);

namespace {

std::vector<double> atomic_densities(const Wavefunction& w, const std::vector<Vec3>& points) {
  const int n = w.natoms();
  std::vector<double> rho(points.size() * static_cast<size_t>(n), 0.0);
  for (size_t p = 0; p < points.size(); ++p)
    for (int i = 0; i < n; ++i) {
      double g[3];
      detail::promol_atom(w, i, points[p], 1, rho[p * static_cast<size_t>(n) + static_cast<size_t>(i)], g);
    }
  return rho;
}

void normalize_charges(const Wavefunction& w, ChargeResult& r) {
  const double nelec = w.n_electrons();
  double tot = 0.0;
  for (int i = 0; i < w.natoms(); ++i) {
    const double q = w.atoms[static_cast<size_t>(i)].nuclear_charge;
    tot += q - r.charge[i];
  }
  const double fac = nelec / tot;
  for (int i = 0; i < w.natoms(); ++i) {
    const double q = w.atoms[static_cast<size_t>(i)].nuclear_charge;
    r.charge[i] = q - fac * (q - r.charge[i]);
    r.population[i] = q - r.charge[i];
  }
}

ChargeResult grid_charges(const Wavefunction& w, ChargeMethod method, const ChargeOptions& opts) {
  const int n = w.natoms();
  ChargeResult r;
  r.method = method;
  r.charge = Eigen::VectorXd::Zero(n);
  r.population = Eigen::VectorXd::Zero(n);
  r.alpha_population = Eigen::VectorXd::Zero(n);
  r.beta_population = Eigen::VectorXd::Zero(n);
  r.spin_population = Eigen::VectorXd::Zero(n);
  const int radpot = method == ChargeMethod::HirshfeldI ? 30 : 75;
  const int sphpot = method == ChargeMethod::HirshfeldI ? 170 : 434;
  const MolecularGrid g = becke_grid(w, radpot, sphpot, 10.0, opts.nthreads);
  const Eigen::VectorXd rho = evaluate(w, Func::Rho, g.pts, {}, EvalOptions{.nthreads = opts.nthreads});
  const std::vector<double> atomrho = atomic_densities(w, g.pts);
  for (int i = 0; i < n; ++i) {
    double pop = 0.0;
    for (size_t k = 0; k < g.pts.size(); ++k) {
      if (g.atom[k] != i) continue;
      double promol = 0.0;
      for (int j = 0; j < n; ++j) promol += atomrho[k * static_cast<size_t>(n) + static_cast<size_t>(j)];
      if (promol == 0.0) continue;
      const double self = atomrho[k * static_cast<size_t>(n) + static_cast<size_t>(i)];
      pop += self / promol * rho(static_cast<Eigen::Index>(k)) * g.w_grid[k];
    }
    r.charge[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - pop;
  }
  const Eigen::VectorXd raw = r.charge;
  normalize_charges(w, r);
  r.normalized_charge = r.charge;
  r.charge = raw;
  for (int i = 0; i < n; ++i) r.population[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - r.normalized_charge[i];
  return r;
}

ChargeResult vdd_charges(const Wavefunction& w, const ChargeOptions& opts) {
  const int n = w.natoms();
  ChargeResult r;
  r.method = ChargeMethod::Vdd;
  r.charge = Eigen::VectorXd::Zero(n);
  r.population = Eigen::VectorXd::Zero(n);
  r.alpha_population = Eigen::VectorXd::Zero(n);
  r.beta_population = Eigen::VectorXd::Zero(n);
  r.spin_population = Eigen::VectorXd::Zero(n);
  const MolecularGrid g = becke_grid(w, 75, 434, 10.0, opts.nthreads);
  const Eigen::VectorXd rho = evaluate(w, Func::Rho, g.pts, {}, EvalOptions{.nthreads = opts.nthreads});
  const std::vector<double> atomrho = atomic_densities(w, g.pts);
  for (int i = 0; i < n; ++i) {
    double pop = 0.0;
    for (size_t k = 0; k < g.pts.size(); ++k) {
      if (g.atom[k] != i) continue;
      const Vec3& p = g.pts[k];
      const Vec3& ci = w.atoms[static_cast<size_t>(i)].xyz_bohr;
      const double di = (p[0]-ci[0])*(p[0]-ci[0]) + (p[1]-ci[1])*(p[1]-ci[1]) + (p[2]-ci[2])*(p[2]-ci[2]);
      bool inside = true;
      double promol = 0.0;
      for (int j = 0; j < n; ++j) {
        promol += atomrho[k * static_cast<size_t>(n) + static_cast<size_t>(j)];
        if (j == i) continue;
        const Vec3& cj = w.atoms[static_cast<size_t>(j)].xyz_bohr;
        const double dj = (p[0]-cj[0])*(p[0]-cj[0]) + (p[1]-cj[1])*(p[1]-cj[1]) + (p[2]-cj[2])*(p[2]-cj[2]);
        if (dj < di) { inside = false; break; }
      }
      if (inside) pop += (rho(static_cast<Eigen::Index>(k)) - promol) * g.w_grid[k];
    }
    r.charge[i] = -pop;
  }
  const Eigen::VectorXd raw = r.charge;
  normalize_charges(w, r);
  r.normalized_charge = r.charge;
  r.charge = raw;
  for (int i = 0; i < n; ++i) r.population[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - r.normalized_charge[i];
  return r;
}

ChargeResult becke_charges(const Wavefunction& w, const ChargeOptions& opts) {
  const int n = w.natoms();
  ChargeResult r;
  r.method = ChargeMethod::Becke;
  r.charge = Eigen::VectorXd::Zero(n);
  r.population = Eigen::VectorXd::Zero(n);
  r.alpha_population = Eigen::VectorXd::Zero(n);
  r.beta_population = Eigen::VectorXd::Zero(n);
  r.spin_population = Eigen::VectorXd::Zero(n);
  const MolecularGrid g = becke_grid(w, 75, 434, 10.0, opts.nthreads);
  const Eigen::VectorXd rho = evaluate(w, Func::Rho, g.pts, {}, EvalOptions{.nthreads = opts.nthreads});
  // spacecharge chgtype=5 (population.f90:1221): Becke charges and atomic dipoles, then doADC, then normalization.
  std::vector<Eigen::Vector3d> dip(static_cast<size_t>(n), Eigen::Vector3d::Zero());
  for (int i = 0; i < n; ++i) {
    double tmpcharge = 0.0;
    const Vec3& c = w.atoms[static_cast<size_t>(i)].xyz_bohr;
    for (size_t k = 0; k < g.pts.size(); ++k)
      if (g.atom[k] == i) {
        const double tmpv = rho(static_cast<Eigen::Index>(k)) * g.w_becke[k] * g.w_grid[k];
        tmpcharge = tmpcharge - tmpv;
        for (int d = 0; d < 3; ++d) dip[static_cast<size_t>(i)][d] = dip[static_cast<size_t>(i)][d] - (g.pts[k][d] - c[d]) * tmpv;
      }
    const double edf = w.edf_core_electrons.empty() ? 0.0 : static_cast<double>(w.edf_core_electrons[static_cast<size_t>(i)]);
    r.charge[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge + edf + tmpcharge;
  }
  r.uncorrected_charge = r.charge;  // "Becke charge of atom ..." lines
  r.atomic_dipole = Eigen::MatrixXd(3, n);
  for (int i = 0; i < n; ++i) r.atomic_dipole.col(i) = dip[static_cast<size_t>(i)];
  r.charge = adc_correct(w, r.charge, dip);
  const Eigen::VectorXd raw = r.charge;
  for (int i = 0; i < n; ++i) r.population[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - r.charge[i];
  normalize_charges(w, r);
  r.normalized_charge = r.charge;
  r.charge = raw;
  for (int i = 0; i < n; ++i) r.population[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - r.normalized_charge[i];
  return r;
}

}  // namespace



RadialDensity read_radial(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot read atomic radial density: " + path);
  RadialDensity r;
  int n=0; in>>n;
  r.npt=n; r.pos.assign(201,0.0); r.val.assign(static_cast<size_t>(n+1),0.0);
  for (int i=1;i<=n;++i) in>>r.pos[static_cast<size_t>(i)]>>r.val[static_cast<size_t>(i)];
  for (const auto& row : data_table("atmrad_positions")) r.pos[static_cast<size_t>(row.at(0))]=row.at(1);
  return r;
}

double radial_value(const RadialDensity& r, double x) {
  double v=0,d1=0,d2=0;
  detail::lagintpol(r.pos.data(),r.val.data(),r.npt,x,v,d1,d2,1);
  return v;
}


std::string atmrad_folder(const std::string& d) {
  // population.f90:3991: "atmrad"//sep//name//state//".rad", relative to the working directory.
  return d.empty()?std::string("atmrad/"):d+"/";
}

/// Subroutine Hirshfeld_I (population.f90:3855), imode=2, ignorefar=1, vdwsumcut=2, maxcyc=50, crit=0.0002.
HirshfeldIState hirshfeld_i_core(const Wavefunction& w, const std::string& dir, int radpot, int sphpot, int nthreads) {
  const int n=w.natoms();
  static const std::vector<double> positions = [] {
    std::vector<double> v(201,0.0);
    for (const auto& row : data_table("atmrad_positions")) v[static_cast<size_t>(row.at(0))]=row.at(1);
    return v;
  }();
  static const std::vector<double> vdwr = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_vdwr")) v.push_back(row.at(1) / 0.529177210903);
    return v;
  }();
  auto suffix=[](int s){return (s>0?"+":"")+std::to_string(s);};
  std::vector<RadialDensity> neutral(static_cast<size_t>(n));
  for(int i=0;i<n;++i) neutral[static_cast<size_t>(i)]=read_radial(dir+w.atoms[static_cast<size_t>(i)].symbol+"_0.rad");
  const MolecularGrid g=becke_grid(w,radpot,sphpot,10.0, nthreads);
  const Eigen::VectorXd rho=evaluate(w, Func::Rho, g.pts, {}, EvalOptions{.nthreads = nthreads});
  // ignorefar=1, vdwsumcut=2 (population.f90:3874-3875,3988): skip the whole atom pair when the
  // interatomic distance exceeds (vdwr_i+vdwr_j)*vdwsumcut.
  auto far=[&](int c,int a){
    const Vec3& pc=w.atoms[static_cast<size_t>(c)].xyz_bohr; const Vec3& pa=w.atoms[static_cast<size_t>(a)].xyz_bohr;
    const double d=std::sqrt((pc[0]-pa[0])*(pc[0]-pa[0])+(pc[1]-pa[1])*(pc[1]-pa[1])+(pc[2]-pa[2])*(pc[2]-pa[2]));
    return d>(vdwr[static_cast<size_t>(w.atoms[static_cast<size_t>(c)].Z)]+vdwr[static_cast<size_t>(w.atoms[static_cast<size_t>(a)].Z)])*2.0;
  };
  const size_t np=g.pts.size();
  std::vector<double> hi_changes; bool hi_conv=false;
  // state grid: [center][point][atom][charge+3]
  std::vector<double> stat(static_cast<size_t>(n)*np*static_cast<size_t>(n)*7,0.0);
  auto idx=[&](int c,size_t p,int a,int s){return (((static_cast<size_t>(c)*np+p)*static_cast<size_t>(n)+static_cast<size_t>(a))*7+static_cast<size_t>(s+3));};
  for(int c=0;c<n;++c) {
    for(int a=0;a<n;++a) {
      if(far(c,a)) continue;
      for(int s=-3;s<=3;++s) {
        if(w.atoms[static_cast<size_t>(a)].Z==1 && s==1) continue;
        const std::string path=dir+w.atoms[static_cast<size_t>(a)].symbol+(s==0?"_0":suffix(s))+".rad";
        if(!std::ifstream(path)) continue;
        RadialDensity rd=read_radial(path);
        for(size_t k=0;k<np;++k) {
          if(g.atom[k]!=c) continue;
          const Vec3& p=g.pts[k]; const Vec3& ac=w.atoms[static_cast<size_t>(a)].xyz_bohr;
          const double dist=std::sqrt((p[0]-ac[0])*(p[0]-ac[0])+(p[1]-ac[1])*(p[1]-ac[1])+(p[2]-ac[2])*(p[2]-ac[2]));
          stat[idx(c,k,a,s)]=radial_value(rd,dist);
        }
      }
    }
  }
  std::vector<RadialDensity> current=neutral;
  Eigen::VectorXd last=Eigen::VectorXd::Zero(n),q(n);
  int iterations=0;
  for(int icyc=0;icyc<50;++icyc) {
    ++iterations;
    for(int c=0;c<n;++c) {
      double pop=0.0;
      for(size_t k=0;k<np;++k) {
        if(g.atom[k]!=c) continue;
        double promol=0.0,self=0.0;
        for(int a=0;a<n;++a) {
          double v=0.0;
          if(icyc==0) v=stat[idx(c,k,a,0)];
          else {
            const int lo=static_cast<int>(std::floor(last[a])),hi=static_cast<int>(std::ceil(last[a]));
            v=(last[a]-lo)*stat[idx(c,k,a,hi)]+(hi-last[a])*stat[idx(c,k,a,lo)];
          }
          promol+=v; if(a==c) self=v;
        }
        if(promol!=0.0) pop+=self/promol*rho(static_cast<Eigen::Index>(k))*g.w_grid[k];
      }
      // population.f90:4082-4086: with EDF the nuclear charge is augmented by nEDFelecatm.
      const double zc=w.atoms[static_cast<size_t>(c)].nuclear_charge+
                      (w.edf_core_electrons.empty()?0.0:static_cast<double>(w.edf_core_electrons[static_cast<size_t>(c)]));
      q[c]=zc-pop;
    }
    { const double vm=(q-last).cwiseAbs().maxCoeff(); hi_changes.push_back(vm); if(vm<0.0002){hi_conv=true;break;} }
    last=q;
    for(int i=0;i<n;++i) {
      const int lo=static_cast<int>(std::floor(q[i])),hi=static_cast<int>(std::ceil(q[i]));
      RadialDensity low=read_radial(dir+w.atoms[static_cast<size_t>(i)].symbol+(lo==0?"_0":suffix(lo))+".rad");
      RadialDensity high=read_radial(dir+w.atoms[static_cast<size_t>(i)].symbol+(hi==0?"_0":suffix(hi))+".rad");
      const int npt=std::max(low.npt,high.npt);
      current[static_cast<size_t>(i)].npt=npt;
      current[static_cast<size_t>(i)].val.assign(201,0.0);
      for(int k=1;k<=npt;++k) {
        const double lv=k<=low.npt?low.val[static_cast<size_t>(k)]:0.0;
        const double hv=k<=high.npt?high.val[static_cast<size_t>(k)]:0.0;
        current[static_cast<size_t>(i)].val[static_cast<size_t>(k)]=(q[i]-lo)*hv+(hi-q[i])*lv;
      }
    }
  }
  HirshfeldIState st; st.charge=q; st.iterations=iterations; st.radial=std::move(current); st.changes=hi_changes; st.iradcut=g.iradcut; st.converged=hi_conv;
  return st;
}

ChargeResult hirshfeld_i_charges(const Wavefunction& w, const ChargeOptions& opts) {
  const int n=w.natoms();
  if (w.cell.dims > 0) {  // Hirshfeld_I_evengrid(1,1)
    if (opts.pbc_algorithm != 1) throw std::invalid_argument("Hirshfeld-I of periodic systems uses the uniform grid only");
    const HirshfeldIState st = hirshfeld_i_evengrid_core(w, atmrad_folder(opts.atmrad_dir), opts.pbc_spacing, opts.nthreads);
    ChargeResult r; r.method=ChargeMethod::HirshfeldI; r.iterations=st.iterations; r.charge=st.charge; r.cycle_change=st.changes; r.converged=st.converged;
    r.report = hirshfeld_i_evengrid_report(st) + " Sum of all raw charges:" + ffmt(st.charge.sum(),14,8) + "\n";
    r.population=Eigen::VectorXd::Zero(n); r.alpha_population=Eigen::VectorXd::Zero(n);
    r.beta_population=Eigen::VectorXd::Zero(n); r.spin_population=Eigen::VectorXd::Zero(n);
    normalize_charges(w,r); r.normalized_charge=r.charge; r.charge=st.charge;
    for(int i=0;i<n;++i) r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.normalized_charge[i];
    return r;
  }
  // Hirshfeld_I_wrapper (population.f90:3832), iautointgrid=1.
  int radpot=30;
  for(const auto& at:w.atoms){
    if(at.Z>18) radpot=std::max(radpot,40);
    if(at.Z>36) radpot=std::max(radpot,50);
    if(at.Z>54) radpot=std::max(radpot,60);
  }
  const HirshfeldIState st=hirshfeld_i_core(w,atmrad_folder(opts.atmrad_dir),radpot,170,opts.nthreads);
  const Eigen::VectorXd& q=st.charge;
  const int iterations=st.iterations;
  ChargeResult r; r.method=ChargeMethod::HirshfeldI; r.iterations=iterations; r.charge=q; r.cycle_change=st.changes; r.converged=st.converged;
  { std::ostringstream rp;
    rp << " Radial grids:" << ifmt(radpot,5) << "  Angular grids:" << ifmt(170,5) << "  Total:" << ifmt(radpot*170,7) << "  After pruning:" << ifmt(radpot*170-st.iradcut*170,7) << "\n";
    rp << " \n Performing Hirshfeld-I iteration to refine atomic spaces...\n";
    for(size_t c=0;c<st.changes.size();++c){ rp << " Cycle" << ifmt(static_cast<long>(c+1),5); if(c>0) rp << "   Maximum change:" << ffmt(st.changes[c-1],10,6); rp << "\n"; }
    if(st.converged) rp << " All atomic charges have converged to criterion of" << ffmt(0.0002,10,6) << "\n";
    else rp << " \n Convergence failed within" << ifmt(50,4) << " cycles!\n";
    rp << " Sum of all charges:" << ffmt(q.sum(),14,8) << "\n";
    r.report=rp.str(); }
  r.population=Eigen::VectorXd::Zero(n); r.alpha_population=Eigen::VectorXd::Zero(n);
  r.beta_population=Eigen::VectorXd::Zero(n); r.spin_population=Eigen::VectorXd::Zero(n);
  const Eigen::VectorXd raw=q;
  for(int i=0;i<n;++i)r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.charge[i];
  normalize_charges(w,r); r.normalized_charge=r.charge; r.charge=raw;
  for(int i=0;i<n;++i)r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.normalized_charge[i];
  return r;
}

/// Initial shell populations and widths of MBIS (population.f90:4950-5025), icore=1.
MbisState mbis_initial_shells(const Wavefunction& w) {
  const int n=w.natoms();
  MbisState st;
  st.pop.assign(static_cast<size_t>(n),{}); st.sigma.assign(static_cast<size_t>(n),{});
  // Initial shells (population.f90:4950-5025), icore=1
  for (int i=0;i<n;++i) {
    const int z=w.atoms[static_cast<size_t>(i)].Z;
    auto& P=st.pop[static_cast<size_t>(i)]; auto& S=st.sigma[static_cast<size_t>(i)];
    if (z>86) throw std::runtime_error("MBIS for elements beyond Rn is not supported");
    if (z==0) { P={1e-3}; S={1.0}; }
    else if (z<=2) { P={static_cast<double>(z)}; S={1.0/(2*z)}; }
    else if (z<=10) { P={2.0,static_cast<double>(z-2)}; S={1.0/(2*z),1.0/2}; }
    else if (z<=18) { P={2.0,8.0,static_cast<double>(z-10)}; S={1.0/(2*z),1.0/(2*std::sqrt(static_cast<double>(z))),1.0/2}; }
    else {
      const int m = z<=36 ? 4 : (z<=54 ? 5 : 6);
      S.assign(static_cast<size_t>(m),0.0); S[0]=1.0/(2*z);
      for (int ish=2;ish<=m-1;++ish) S[static_cast<size_t>(ish-1)]=1.0/(2*std::pow(static_cast<double>(z),1-static_cast<double>(ish-1)/(m-1)));
      S[static_cast<size_t>(m-1)]=1.0/2;
      if (m==4) P={2.0,8.0,8.0,static_cast<double>(z-18)};
      else if (m==5) P={2.0,8.0,8.0,18.0,static_cast<double>(z-36)};
      else P={2.0,8.0,8.0,18.0,18.0,static_cast<double>(z-54)};
    }
  }
  return st;
}

MbisState mbis_core(const Wavefunction& w, int radpot, int sphpot, int nthreads) {
  static const std::vector<double> rhocut = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_atmrhocut")) v.push_back(row.at(1));
    return v;
  }();
  constexpr double pi=3.141592653589793, crit=0.0001, eps=1e-14, dencut=1e-10;
  constexpr int maxcyc=500;
  const int n=w.natoms();
  MbisState st=mbis_initial_shells(w); st.radpot=radpot; st.sphpot=sphpot;
  // tmpdens(ipt,iatm) = fdens * gridatm%value * beckeweigrid (population.f90:4925)
  const MolecularGrid g=becke_grid(w,radpot,sphpot,10.0,nthreads);
  st.iradcut=g.iradcut;
  const Eigen::VectorXd rho=evaluate(w, Func::Rho, g.pts, {}, EvalOptions{.nthreads = nthreads});
  std::vector<double> tmpdens(g.pts.size());
  for (size_t k=0;k<g.pts.size();++k) tmpdens[k]=rho(static_cast<Eigen::Index>(k))*g.w_grid[k]*g.w_becke[k];
  Eigen::VectorXd last=Eigen::VectorXd::Zero(n), q=Eigen::VectorXd::Zero(n);
  std::vector<std::vector<double>> rho0sh(static_cast<size_t>(n));
  for (int icyc=1;icyc<=maxcyc;++icyc) {
    std::vector<std::vector<double>> popn=st.pop, sign=st.sigma;
    for (auto& v:popn) std::fill(v.begin(),v.end(),0.0);
    for (auto& v:sign) std::fill(v.begin(),v.end(),0.0);
    for (size_t k=0;k<g.pts.size();++k) {
      const Vec3& p=g.pts[k];
      double rho0=0;
      for (int j=0;j<n;++j) {
        auto& sh=rho0sh[static_cast<size_t>(j)]; sh.assign(st.pop[static_cast<size_t>(j)].size(),0.0);
        const Vec3& c=w.atoms[static_cast<size_t>(j)].xyz_bohr;
        const double dx=p[0]-c[0], dy=p[1]-c[1], dz=p[2]-c[2];
        const double dis2=dx*dx+dy*dy+dz*dz;
        const double cut=rhocut[static_cast<size_t>(w.atoms[static_cast<size_t>(j)].Z)];
        if (dis2>cut*cut) continue;  // ignorefar=1: dis2>atmrhocutsqr
        const double dis=std::sqrt(dis2);
        for (size_t ish=0;ish<sh.size();++ish) {
          const double sigval=st.sigma[static_cast<size_t>(j)][ish];
          double tmp=st.pop[static_cast<size_t>(j)][ish]/(sigval*sigval*sigval)/8/pi*std::exp(-dis/sigval);
          if (tmp<dencut) tmp=0;
          sh[ish]=tmp;
          rho0=rho0+tmp;
        }
      }
      const double tmpden=tmpdens[k];
      if (rho0>0 && tmpden>eps) {
        for (int j=0;j<n;++j) {
          const Vec3& c=w.atoms[static_cast<size_t>(j)].xyz_bohr;
          const double dx=p[0]-c[0], dy=p[1]-c[1], dz=p[2]-c[2];
          const double dis2=dx*dx+dy*dy+dz*dz;
          const double cut=rhocut[static_cast<size_t>(w.atoms[static_cast<size_t>(j)].Z)];
          if (dis2>cut*cut) continue;
          const double dis=std::sqrt(dis2);
          for (size_t ish=0;ish<rho0sh[static_cast<size_t>(j)].size();++ish) {
            const double r0=rho0sh[static_cast<size_t>(j)][ish];
            popn[static_cast<size_t>(j)][ish]=popn[static_cast<size_t>(j)][ish]+tmpden*r0/rho0;
            sign[static_cast<size_t>(j)][ish]=sign[static_cast<size_t>(j)][ish]+tmpden*r0/rho0*dis;
          }
        }
      }
    }
    for (int i=0;i<n;++i) {
      double tmppop=0;
      for (size_t ish=0;ish<popn[static_cast<size_t>(i)].size();++ish) {
        if (popn[static_cast<size_t>(i)][ish]>0) sign[static_cast<size_t>(i)][ish]=sign[static_cast<size_t>(i)][ish]/(3*popn[static_cast<size_t>(i)][ish]);
        tmppop=tmppop+popn[static_cast<size_t>(i)][ish];
      }
      // population.f90: with EDF the nuclear charge is augmented by nEDFelecatm
      const double zc=w.atoms[static_cast<size_t>(i)].nuclear_charge+
                      (w.edf_core_electrons.empty()?0.0:static_cast<double>(w.edf_core_electrons[static_cast<size_t>(i)]));
      q[i]=zc-tmppop;
    }
    const double varmax=(q-last).cwiseAbs().maxCoeff();
    st.changes.push_back(varmax);
    if (varmax<crit || icyc==maxcyc) { st.converged = varmax<crit; break; }
    last=q; st.pop=popn; st.sigma=sign;
  }
  st.charge=q;
  return st;
}

std::vector<RadialDensity> mbis_radial(const MbisState& s) {
  static const std::vector<double> positions = [] {
    std::vector<double> v(201,0.0);
    for (const auto& row : data_table("atmrad_positions")) v[static_cast<size_t>(row.at(0))]=row.at(1);
    return v;
  }();
  constexpr double pi=3.141592653589793;
  std::vector<RadialDensity> out(s.pop.size());
  for (size_t i=0;i<s.pop.size();++i) {
    RadialDensity& r=out[i];
    r.pos=positions; r.val.assign(201,0.0); r.npt=200;  // atmradnpt is left unassigned by the original if never truncated
    for (int ipt=1;ipt<=200;++ipt) {
      double tmprho=0;
      for (size_t ish=0;ish<s.pop[i].size();++ish) {
        const double sigval=s.sigma[i][ish];
        tmprho=tmprho+s.pop[i][ish]/(sigval*sigval*sigval)/8/pi*std::exp(-positions[static_cast<size_t>(ipt)]/sigval);
      }
      r.val[static_cast<size_t>(ipt)]=tmprho;
      if (tmprho<1e-8) { r.npt=ipt; break; }
    }
  }
  return out;
}

std::string mbis_iteration_report(const MbisState& s) {
  std::ostringstream rp;
  rp << " Radial grids:" << ifmt(s.radpot,4) << "  Angular grids:" << ifmt(s.sphpot,5) << "  Total:" << ifmt(s.radpot*s.sphpot,7)
     << "  After pruning:" << ifmt(s.radpot*s.sphpot-s.iradcut*s.sphpot,7) << "\n";
  rp << " Calculating atomic contribution to electron density of present system on grid points...\n \n Performing MBIS iterations to refine atomic spaces...\n";
  for (size_t c=0;c<s.changes.size();++c) { rp << " Cycle" << ifmt(static_cast<long>(c+1),5); if (c>0) rp << "   Maximum change:" << ffmt(s.changes[c-1],12,8); rp << "\n"; }
  if (s.converged) rp << " \n All atomic charges have converged to criterion of" << ffmt(0.0001,10,6) << "\n";
  else rp << " \n Convergence failed within" << ifmt(500,4) << " cycles!\n";
  return rp.str();
}

namespace {
double atmrhocut_bohr(int z);  // defined below
// Density of the periodic wavefunction on the uniform grid along the cell (setgrid_for_PBC(spc,1), EDF disabled,
// gen_neigh_GTF quick path), shared by Hirshfeld_I_evengrid and MBIS(.,1).
struct EvenDensity {
  GridSpec g;
  Eigen::VectorXd rho;
  double dvol = 0;
};
EvenDensity even_density(const Wavefunction& w0, double spacing, int nthreads) {
  Wavefunction w = w0;
  w.edf.clear();
  EvenDensity d;
  d.g = grid_pbc(w, 4, spacing);
  EvalOptions eo;
  eo.nthreads = nthreads;
  d.rho = evaluate_grid(w, Func::Rho, d.g, {}, eo);
  w0.pbc_neigh = true;
  d.dvol = detail::evengrid_dvol(d.g);
  return d;
}
}  // namespace

HirshfeldIState hirshfeld_i_evengrid_core(const Wavefunction& w, const std::string& dir, double spacing, int nthreads) {
  constexpr int maxcyc = 50;
  constexpr double crit = 0.0002;
  const int n = w.natoms();
  auto rad_name = [&](int i, int s) {
    return dir + w.atoms[static_cast<size_t>(i)].symbol + (s == 0 ? "_0" : (s > 0 ? "+" : "") + std::to_string(s)) + ".rad";
  };
  std::vector<RadialDensity> cur(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const std::string f = rad_name(i, 0);
    if (!std::ifstream(f)) throw std::runtime_error("Error: The file " + f + " cannot be found!");
    cur[static_cast<size_t>(i)] = read_radial(f);
  }
  const EvenDensity ed = even_density(w, spacing, nthreads);
  const GridSpec& g = ed.g;
  // Points kept (|rho| >= 1e-11) and their (atom, distance) pairs in the original's loop order: images around the
  // point's cell, then atoms, within atmrhocut.
  struct Pt { double rho; size_t beg, end; };
  std::vector<Pt> pts;
  std::vector<std::pair<int, double>> pairs;
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) {
        const double v = ed.rho(i + static_cast<Eigen::Index>(g.nx) * (j + static_cast<Eigen::Index>(g.ny) * k));
        if (std::abs(v) < 1e-11) continue;
        const Vec3 p = g.point(i, j, k);
        const size_t b = pairs.size();
        for_cell_images(w, p, [&](const Vec3& t) {
          for (int ia = 0; ia < n; ++ia) {
            const Atom& a = w.atoms[static_cast<size_t>(ia)];
            const double ax = a.xyz_bohr[0] + t[0], ay = a.xyz_bohr[1] + t[1], az = a.xyz_bohr[2] + t[2];
            const double d2 = (ax - p[0]) * (ax - p[0]) + (ay - p[1]) * (ay - p[1]) + (az - p[2]) * (az - p[2]);
            const double cut = atmrhocut_bohr(a.Z);
            if (d2 > cut * cut) continue;
            pairs.emplace_back(ia, std::sqrt(d2));
          }
        });
        pts.push_back({v, b, pairs.size()});
      }
  HirshfeldIState st;
  Eigen::VectorXd last = Eigen::VectorXd::Zero(n), q(n);
  std::vector<double> atmrho(static_cast<size_t>(n));
  for (int icyc = 1; icyc <= maxcyc; ++icyc) {
    st.iterations = icyc;
    Eigen::VectorXd pop = Eigen::VectorXd::Zero(n);
    for (const Pt& pt : pts) {
      std::fill(atmrho.begin(), atmrho.end(), 0.0);
      for (size_t m = pt.beg; m < pt.end; ++m)
        atmrho[static_cast<size_t>(pairs[m].first)] += radial_value(cur[static_cast<size_t>(pairs[m].first)], pairs[m].second);
      double pro = 0;
      for (double x : atmrho) pro += x;
      if (pro > 0)
        for (int ia = 0; ia < n; ++ia) pop[ia] = pop[ia] + atmrho[static_cast<size_t>(ia)] / pro * pt.rho * ed.dvol;
    }
    for (int i = 0; i < n; ++i) q[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - pop[i];
    const double varmax = (q - last).cwiseAbs().maxCoeff();
    st.changes.push_back(varmax);
    if (varmax < crit || icyc == maxcyc) {
      st.converged = varmax < crit;
      break;
    }
    for (int i = 0; i < n; ++i) {  // interpolation between the adjacent charge states
      const int lo = static_cast<int>(std::floor(q[i])), hi = static_cast<int>(std::ceil(q[i]));
      std::vector<RadialDensity> lh;
      for (int s : {lo, hi}) {
        const std::string f = rad_name(i, s);
        if (s < -4 || s > 4 || !std::ifstream(f))
          throw std::runtime_error("Error: " + f + " is needed but was not prepared! (current charge of atom " + std::to_string(i + 1) +
                                   ": " + detail::fmt_F(q[i], 12, 8) + ")");
        lh.push_back(read_radial(f));
      }
      RadialDensity& c = cur[static_cast<size_t>(i)];
      c.npt = std::max(lh[0].npt, lh[1].npt);
      c.val.assign(201, 0.0);
      for (int k = 1; k <= 200; ++k) {
        const double lv = k <= lh[0].npt ? lh[0].val[static_cast<size_t>(k)] : 0.0;
        const double hv = k <= lh[1].npt ? lh[1].val[static_cast<size_t>(k)] : 0.0;
        c.val[static_cast<size_t>(k)] = (q[i] - lo) * hv + (hi - q[i]) * lv;
      }
    }
    last = q;
  }
  st.charge = q;
  st.radial = std::move(cur);
  return st;
}

std::string hirshfeld_i_evengrid_report(const HirshfeldIState& st) {
  std::ostringstream rp;
  rp << " Calculating electron density grid data...\n \n Performing Hirshfeld-I iteration to refine atomic spaces...\n";
  for (size_t c = 0; c < st.changes.size(); ++c) {
    rp << " Cycle" << ifmt(static_cast<long>(c + 1), 5);
    if (c > 0) rp << "   Maximum change:" << ffmt(st.changes[c - 1], 10, 6);
    rp << "\n";
  }
  if (st.converged) rp << " \n All atomic charges have converged to criterion of" << ffmt(0.0002, 10, 6) << "\n";
  else rp << " \n Convergence failed within" << ifmt(50, 4) << " cycles!\n";
  return rp.str();
}

MbisState mbis_core_evengrid(const Wavefunction& w, double spacing, int nthreads) {
  constexpr double pi = 3.141592653589793, crit = 0.0001, eps = 1e-14;
  constexpr int maxcyc = 500;
  const int n = w.natoms();
  for (const Atom& a : w.atoms)
    if (a.Z > 86) throw std::runtime_error("Error: MBIS for elements beyond Rn is not supported");
  MbisState st = mbis_initial_shells(w);
  const EvenDensity ed = even_density(w, spacing, nthreads);
  const GridSpec& g = ed.g;
  const PbcFlags pf = pbc_flags(w.cell);
  const int nx = pf.x ? w.pbc_n[0] : 0, ny = pf.y ? w.pbc_n[1] : 0, nz = pf.z ? w.pbc_n[2] : 0;
  // Per kept point (rho >= 1e-11): image translations around cell 0, atoms; (atom, distance) within atmrhocut and the
  // nearest-image distance of every atom (atmdis2min, over all images).
  struct Pt { double tmpden; size_t beg, end; std::vector<double> dmin; };
  std::vector<Pt> pts;
  std::vector<std::pair<int, double>> pairs;
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) {
        const double v = ed.rho(i + static_cast<Eigen::Index>(g.nx) * (j + static_cast<Eigen::Index>(g.ny) * k));
        if (v < 1e-11) continue;
        const Vec3 p = g.point(i, j, k);
        Pt pt{v * ed.dvol, pairs.size(), 0, std::vector<double>(static_cast<size_t>(n), 1e10)};
        for (int ic = -nx; ic <= nx; ++ic)
          for (int jc = -ny; jc <= ny; ++jc)
            for (int kc = -nz; kc <= nz; ++kc) {
              const Vec3 t = tvec_pbc(w.cell, ic, jc, kc);
              for (int ia = 0; ia < n; ++ia) {
                const Atom& a = w.atoms[static_cast<size_t>(ia)];
                const double dx = a.xyz_bohr[0] + t[0] - p[0], dy = a.xyz_bohr[1] + t[1] - p[1], dz = a.xyz_bohr[2] + t[2] - p[2];
                const double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < pt.dmin[static_cast<size_t>(ia)]) pt.dmin[static_cast<size_t>(ia)] = d2;
                const double cut = atmrhocut_bohr(a.Z);
                if (d2 > cut * cut) continue;
                pairs.emplace_back(ia, std::sqrt(d2));
              }
            }
        for (double& x : pt.dmin) x = std::sqrt(x);
        pt.end = pairs.size();
        pts.push_back(std::move(pt));
      }
  Eigen::VectorXd last = Eigen::VectorXd::Zero(n), q = Eigen::VectorXd::Zero(n);
  std::vector<std::vector<double>> rho0sh(static_cast<size_t>(n));
  for (int icyc = 1; icyc <= maxcyc; ++icyc) {
    std::vector<std::vector<double>> popn = st.pop, sign = st.sigma;
    for (auto& v : popn) std::fill(v.begin(), v.end(), 0.0);
    for (auto& v : sign) std::fill(v.begin(), v.end(), 0.0);
    for (const Pt& pt : pts) {
      for (int ia = 0; ia < n; ++ia) rho0sh[static_cast<size_t>(ia)].assign(st.pop[static_cast<size_t>(ia)].size(), 0.0);
      double rho0 = 0;
      for (size_t m = pt.beg; m < pt.end; ++m) {
        const int ia = pairs[m].first;
        const double dis = pairs[m].second;
        auto& sh = rho0sh[static_cast<size_t>(ia)];
        for (size_t ish = 0; ish < sh.size(); ++ish) {
          const double sigval = st.sigma[static_cast<size_t>(ia)][ish];
          if (sigval == 0) continue;
          const double tmp = st.pop[static_cast<size_t>(ia)][ish] / (sigval * sigval * sigval) / 8 / pi * std::exp(-dis / sigval);
          sh[ish] = sh[ish] + tmp;
          rho0 = rho0 + tmp;
        }
      }
      if (rho0 > 0 && pt.tmpden > eps) {
        for (int ia = 0; ia < n; ++ia) {
          const double tmp2 = pt.tmpden / rho0, tmp3 = tmp2 * pt.dmin[static_cast<size_t>(ia)];
          const auto& sh = rho0sh[static_cast<size_t>(ia)];
          for (size_t ish = 0; ish < sh.size(); ++ish) {
            popn[static_cast<size_t>(ia)][ish] = popn[static_cast<size_t>(ia)][ish] + tmp2 * sh[ish];
            sign[static_cast<size_t>(ia)][ish] = sign[static_cast<size_t>(ia)][ish] + tmp3 * sh[ish];
          }
        }
      }
    }
    for (int i = 0; i < n; ++i) {
      double tmppop = 0;
      for (size_t ish = 0; ish < popn[static_cast<size_t>(i)].size(); ++ish) {
        if (popn[static_cast<size_t>(i)][ish] > 0) sign[static_cast<size_t>(i)][ish] = sign[static_cast<size_t>(i)][ish] / (3 * popn[static_cast<size_t>(i)][ish]);
        tmppop = tmppop + popn[static_cast<size_t>(i)][ish];
      }
      q[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - tmppop;  // EDF not on the uniform grid (imode>0)
    }
    const double varmax = (q - last).cwiseAbs().maxCoeff();
    st.changes.push_back(varmax);
    if (varmax < crit || icyc == maxcyc) {
      st.converged = varmax < crit;
      break;
    }
    last = q;
    st.pop = popn;
    st.sigma = sign;
  }
  st.charge = q;
  return st;
}

std::string mbis_evengrid_report(const MbisState& s) {
  std::ostringstream rp;
  rp << " Calculating electron density grid data...\n \n Performing MBIS iterations to refine atomic spaces...\n";
  for (size_t c = 0; c < s.changes.size(); ++c) {
    rp << " Cycle" << ifmt(static_cast<long>(c + 1), 5);
    if (c > 0) rp << "   Maximum change:" << ffmt(s.changes[c - 1], 12, 8);
    rp << "\n";
  }
  if (s.converged) rp << " \n All atomic charges have converged to criterion of" << ffmt(0.0001, 10, 6) << "\n";
  else rp << " \n Convergence failed within" << ifmt(500, 4) << " cycles!\n";
  return rp.str();
}

ChargeResult mbis_charges(const Wavefunction& w, const ChargeOptions& opts) {
  const int n=w.natoms();
  if (w.cell.dims > 0) {  // MBIS(1,1): normalize_atmchg, then printatmchg
    if (opts.pbc_algorithm != 1) throw std::invalid_argument("MBIS of periodic systems uses the uniform grid only");
    const MbisState st = mbis_core_evengrid(w, opts.pbc_spacing, opts.nthreads);
    ChargeResult r; r.method=ChargeMethod::Mbis; r.charge=st.charge; r.cycle_change=st.changes; r.converged=st.converged;
    r.report = mbis_evengrid_report(st) + " Sum of all raw charges:" + ffmt(st.charge.sum(),14,8) + "\n";
    r.population=Eigen::VectorXd::Zero(n); r.alpha_population=Eigen::VectorXd::Zero(n);
    r.beta_population=Eigen::VectorXd::Zero(n); r.spin_population=Eigen::VectorXd::Zero(n);
    // imode=1: the final (printed, .chg) charges are the normalized ones, so `charge` holds them as well
    normalize_charges(w,r); r.normalized_charge=r.charge;
    for(int i=0;i<n;++i) r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.normalized_charge[i];
    return r;
  }
  // MBIS_wrapper (population.f90:4782-4791), iautointgrid=1
  int radpot=30;
  for (const auto& at:w.atoms) {
    if (at.Z>18) radpot=std::max(radpot,40);
    if (at.Z>36) radpot=std::max(radpot,50);
    if (at.Z>54) radpot=std::max(radpot,60);
  }
  const MbisState st=mbis_core(w,radpot,302,opts.nthreads);
  const Eigen::VectorXd q=st.charge;
  ChargeResult r; r.method=ChargeMethod::Mbis; r.charge=q; r.population=Eigen::VectorXd::Zero(n);
  r.cycle_change=st.changes; r.converged=st.converged;
  r.report=mbis_iteration_report(st)+" Sum of all raw charges:"+ffmt(q.sum(),14,8)+"\n";
  r.alpha_population=Eigen::VectorXd::Zero(n); r.beta_population=Eigen::VectorXd::Zero(n); r.spin_population=Eigen::VectorXd::Zero(n);
  const Eigen::VectorXd raw=q;
  for(int i=0;i<n;++i)r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.charge[i];
  normalize_charges(w,r); r.normalized_charge=r.charge; r.charge=raw;
  for(int i=0;i<n;++i)r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.normalized_charge[i];
  return r;
}

// doADC (population.f90): atomic dipole moment correction of charges q with atomic dipoles dip.
Eigen::VectorXd adc_correct(const Wavefunction& w, const Eigen::VectorXd& q_in, const std::vector<Eigen::Vector3d>& dip) {
  static const std::vector<double> vdwr = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_vdwr")) v.push_back(row.at(1) / 0.529177210903);
    return v;
  }();
  const int n=w.natoms();
  Eigen::VectorXd q=q_in;
  for (int i=0;i<n;++i) {
    std::vector<double> weight(static_cast<size_t>(n),0.0);
    Eigen::Vector3d avgr=Eigen::Vector3d::Zero();
    Eigen::Matrix3d avgrr=Eigen::Matrix3d::Zero();
    double wtot=0.0;
    for (int j=0;j<n;++j) {
      Eigen::Vector3d d;
      for (int c=0;c<3;++c) d[c]=w.atoms[static_cast<size_t>(j)].xyz_bohr[c]-w.atoms[static_cast<size_t>(i)].xyz_bohr[c];
      const double dist=d.norm();
      const double rmax=vdwr[static_cast<size_t>(w.atoms[static_cast<size_t>(i)].Z)]+vdwr[static_cast<size_t>(w.atoms[static_cast<size_t>(j)].Z)];
      double tr=dist/(rmax/2.0)-1.0;
      tr=1.5*tr-0.5*tr*tr*tr;
      tr=1.5*tr-0.5*tr*tr*tr;
      double ww=0.5*(1.0-(1.5*tr-0.5*tr*tr*tr));
      if (dist>rmax) ww=0.0;
      weight[static_cast<size_t>(j)]=ww;
      avgr+=ww*d;
      avgrr+=ww*d*d.transpose();
      wtot+=ww;
    }
    avgr/=wtot;
    avgrr/=wtot;
    Eigen::Matrix3d gamma=avgrr-avgr*avgr.transpose();
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> es(gamma);
    Eigen::Matrix3d vec=es.eigenvectors();
    Eigen::Vector3d eig=es.eigenvalues();
    Eigen::Matrix3d inv=Eigen::Matrix3d::Zero();
    for (int k=0;k<3;++k) if (std::abs(eig[k])>1e-5) inv(k,k)=1.0/eig[k];
    const Eigen::Vector3d ar=vec.transpose()*avgr;
    const Eigen::Vector3d dp=vec.transpose()*dip[static_cast<size_t>(i)];
    for (int j=0;j<n;++j) {
      Eigen::Vector3d d;
      for (int c=0;c<3;++c) d[c]=w.atoms[static_cast<size_t>(j)].xyz_bohr[c]-w.atoms[static_cast<size_t>(i)].xyz_bohr[c];
      const Eigen::Vector3d rp=vec.transpose()*d;
      q[j]+=weight[static_cast<size_t>(j)]/wtot*((rp-ar).transpose()*inv*dp)[0];
    }
  }
  return q;
}

ChargeResult adc_charges(const Wavefunction& w, const ChargeOptions& opts) {
  ChargeResult r = grid_charges(w, ChargeMethod::Hirshfeld, opts);
  r.method = ChargeMethod::Adch;
  const int n=w.natoms();
  const MolecularGrid g=becke_grid(w,75,434,10.0, opts.nthreads);
  const Eigen::VectorXd rho=evaluate(w, Func::Rho, g.pts, {}, EvalOptions{.nthreads = opts.nthreads});
  const std::vector<double> arho=atomic_densities(w,g.pts);
  std::vector<Eigen::Vector3d> dip(static_cast<size_t>(n),Eigen::Vector3d::Zero());
  for (int i=0;i<n;++i)
    for (size_t k=0;k<g.pts.size();++k) {
      if (g.atom[k]!=i) continue;
      double promol=0.0;
      for (int j=0;j<n;++j) promol+=arho[k*static_cast<size_t>(n)+static_cast<size_t>(j)];
      if (promol==0.0) continue;
      const double self=arho[k*static_cast<size_t>(n)+static_cast<size_t>(i)];
      const double tmp=self/promol*rho(static_cast<Eigen::Index>(k))*g.w_grid[k];
      for (int c=0;c<3;++c) dip[static_cast<size_t>(i)][c]-=(g.pts[k][c]-w.atoms[static_cast<size_t>(i)].xyz_bohr[c])*tmp;
    }
  r.uncorrected_charge=r.charge;
  const Eigen::VectorXd q=adc_correct(w,r.charge,dip);
  r.atomic_dipole=Eigen::MatrixXd(3,n);
  for (int i=0;i<n;++i) r.atomic_dipole.col(i)=dip[static_cast<size_t>(i)];
  r.charge=q;
  const Eigen::VectorXd raw=q;
  for (int i=0;i<n;++i) r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.charge[i];
  normalize_charges(w,r);
  r.normalized_charge=r.charge;
  r.charge=raw;
  for (int i=0;i<n;++i) r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.normalized_charge[i];
  return r;
}

namespace {
/// atmrhocut (Bohr), Multiwfn element_atmrhocut table
double atmrhocut_bohr(int z) {
  static const std::vector<double> rc = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_atmrhocut")) v.push_back(row.at(1));
    return v;
  }();
  return rc.at(static_cast<size_t>(z));
}
/// getCM5Tval (population.f90): pair parameters of the CM5 correction
double cm5_tval(int i, int j) {
  static const std::vector<double> dparm = [] {
    std::vector<double> v(119, 0.0);
    v[1]=0.0056; v[2]=-0.1543; v[4]=0.0333; v[5]=-0.1030; v[6]=-0.0446; v[7]=-0.1072;
    v[8]=-0.0802; v[9]=-0.0629; v[10]=-0.1088; v[11]=0.0184; v[13]=-0.0726; v[14]=-0.0790;
    v[15]=-0.0756; v[16]=-0.0565; v[17]=-0.0444; v[18]=-0.0767; v[19]=0.0130; v[31]=-0.0512;
    v[32]=-0.0557; v[33]=-0.0533; v[34]=-0.0399; v[35]=-0.0313; v[36]=-0.0541; v[37]=0.0092;
    v[49]=-0.0361; v[50]=-0.0393; v[51]=-0.0376; v[52]=-0.0281; v[53]=-0.0220; v[54]=-0.0381;
    v[55]=0.0065; v[81]=-0.0255; v[82]=-0.0277; v[83]=-0.0265; v[84]=-0.0198; v[85]=-0.0155;
    v[86]=-0.0269; v[87]=0.0046; v[113]=-0.0179; v[114]=-0.0195; v[115]=-0.0187; v[116]=-0.0140;
    v[117]=-0.0110; v[118]=-0.0189;
    return v;
  }();

    if (i==1 && j==6) return 0.0502;
    if (i==6 && j==1) return -0.0502;
    if (i==1 && j==7) return 0.1747;
    if (i==7 && j==1) return -0.1747;
    if (i==1 && j==8) return 0.1671;
    if (i==8 && j==1) return -0.1671;
    if (i==6 && j==7) return 0.0556;
    if (i==7 && j==6) return -0.0556;
    if (i==6 && j==8) return 0.0234;
    if (i==8 && j==6) return -0.0234;
    if (i==7 && j==8) return -0.0346;
    if (i==8 && j==7) return 0.0346;
    return dparm[i] - dparm[j];
}
}  // namespace

ChargeResult cm5_charges(const Wavefunction& w, const ChargeOptions& opts, bool scaled) {
  ChargeResult r = grid_charges(w, ChargeMethod::Hirshfeld, opts);
  r.method = scaled ? ChargeMethod::Cm5Scaled : ChargeMethod::Cm5;
  static const std::vector<double> csd = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_covr")) v.push_back(row.at(1));
    return v;
  }();
  static const std::vector<double> pyy = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_covr_pyy")) v.push_back(row.at(1));
    return v;
  }();
  auto tval = [&](int i, int j) { return cm5_tval(i, j); };
  std::vector<double> radius(static_cast<size_t>(w.natoms()));
  for (int i=0;i<w.natoms();++i) {
    const int z=w.atoms[static_cast<size_t>(i)].Z;
    radius[static_cast<size_t>(i)] = z<=96 ? (csd[static_cast<size_t>(z)]+pyy[static_cast<size_t>(z)])/2 : pyy[static_cast<size_t>(z)];
  }
  r.uncorrected_charge=r.charge;
  Eigen::VectorXd q=r.charge;
  for (int i=0;i<w.natoms();++i) {
    double corr=0.0;
    for (int j=0;j<w.natoms();++j) {
      if (i==j) continue;
      const Vec3& a=w.atoms[static_cast<size_t>(i)].xyz_bohr;
      const Vec3& b=w.atoms[static_cast<size_t>(j)].xyz_bohr;
      const double dist=std::sqrt((a[0]-b[0])*(a[0]-b[0])+(a[1]-b[1])*(a[1]-b[1])+(a[2]-b[2])*(a[2]-b[2]))*0.529177210903;
      corr += tval(w.atoms[static_cast<size_t>(i)].Z,w.atoms[static_cast<size_t>(j)].Z) *
              std::exp(-2.474*(dist-radius[static_cast<size_t>(i)]-radius[static_cast<size_t>(j)]));
    }
    q[i]+=corr;
  }
  if (scaled) q*=1.2;
  r.charge=q;
  const Eigen::VectorXd raw=r.charge;
  for (int i=0;i<w.natoms();++i) r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.charge[i];
  normalize_charges(w,r);
  r.normalized_charge=r.charge;
  r.charge=raw;
  for (int i=0;i<w.natoms();++i) r.population[i]=w.atoms[static_cast<size_t>(i)].nuclear_charge-r.normalized_charge[i];
  return r;
}

namespace {
// spacecharge (population.f90:912) screen output for Hirshfeld (1), VDD (2), Becke (10, with doADC), ADCH (11, doADC),
// CM5 (16) and 1.2*CM5 (-16), up to the normalization step.
std::string spacecharge_report(const Wavefunction& w, ChargeMethod m, const ChargeResult& r) {
  std::ostringstream o;
  const int n = w.natoms();
  auto nm = [&](int i) { return a2(w.atoms[static_cast<size_t>(i)].symbol); };
  const bool becke = m == ChargeMethod::Becke, adch = m == ChargeMethod::Adch;
  const bool cm5 = m == ChargeMethod::Cm5 || m == ChargeMethod::Cm5Scaled;
  if (m == ChargeMethod::Hirshfeld) o << " Citation of Hirshfeld method: Theor. Chim. Acta. (Berl), 44, 129-138 (1977)\n";
  if (m == ChargeMethod::Vdd) o << " Citation of VDD method: J. Comput. Chem., 25, 189-210 (2004)\n";
  if (adch) o << " Citation of ADCH: Tian Lu, Feiwu Chen, Atomic dipole moment corrected Hirshfeld population method, J. Theor. Comput. Chem., 11, 163 (2012)\n \n";
  o << " Radial grids:" << ifmt(75, 5) << "    Angular grids:" << ifmt(434, 5) << "   Total:" << ifmt(75 * 434, 10) << "\n Calculating, please wait...\n \n";
  const Eigen::VectorXd& raw = (becke || adch || cm5) ? r.uncorrected_charge : r.charge;
  const char* lab = becke ? " Becke charge of atom " : (m == ChargeMethod::Vdd ? " VDD charge of atom " : " Hirshfeld charge of atom ");
  for (int i = 0; i < n; ++i) o << lab << ifmt(i + 1, 5) << "(" << nm(i) << ") is" << ffmt(raw[i], 12, 8) << "\n";
  o << " Summing up all charges:" << ffmt(raw.sum(), 15, 8) << "\n \n";
  double md[3] = {0, 0, 0};
  for (int i = 0; i < n; ++i)
    for (int c = 0; c < 3; ++c) md[c] = md[c] + w.atoms[static_cast<size_t>(i)].xyz_bohr[c] * raw[i];
  o << " Total dipole moment from atomic charges:" << ffmt(std::sqrt(md[0] * md[0] + md[1] * md[1] + md[2] * md[2]), 12, 6) << " a.u.\n";
  o << " X/Y/Z of dipole moment vector:" << ffmt(md[0], 12, 6) << ffmt(md[1], 12, 6) << ffmt(md[2], 12, 6) << " a.u.\n";
  auto xyzsum = [&](const Eigen::VectorXd& q, double d[3]) {
    for (int c = 0; c < 3; ++c) {
      double s = 0;
      for (int i = 0; i < n; ++i) s = s + w.atoms[static_cast<size_t>(i)].xyz_bohr[c] * q[i];
      d[c] = s;
    }
  };
  if (becke || adch) {
    const Eigen::MatrixXd& D = r.atomic_dipole;
    o << " \n Atomic dipole moments (a.u.):\n";
    for (int i = 0; i < n; ++i)
      o << " Atom " << ifmt(i + 1, 5) << "(" << nm(i) << ") in X/Y/Z:" << ffmt(D(0, i), 11, 6) << ffmt(D(1, i), 11, 6) << ffmt(D(2, i), 11, 6)
        << " Norm:" << ffmt(std::sqrt(D(0, i) * D(0, i) + D(1, i) * D(1, i) + D(2, i) * D(2, i)), 11, 6) << "\n";
    double sd[3];
    for (int c = 0; c < 3; ++c) {
      double t = 0;
      for (int i = 0; i < n; ++i) t = t + D(c, i);
      sd[c] = t;
    }
    o << " Total atomic dipole moment:" << ffmt(std::sqrt(sd[0] * sd[0] + sd[1] * sd[1] + sd[2] * sd[2]), 12, 6) << " a.u.\n";
    o << " X/Y/Z of total atomic dipole:" << ffmt(sd[0], 12, 6) << ffmt(sd[1], 12, 6) << ffmt(sd[2], 12, 6) << " a.u.\n";
    const double cx = md[0] + sd[0], cy = md[1] + sd[1], cz = md[2] + sd[2];
    const double realdip = std::sqrt(cx * cx + cy * cy + cz * cz);
    o << " \n Calculating atomic dipole moment corrected charge...\n \n";
    o << "       ---------- Atomic dipole moment corrected (ADC) charges ----------\n";
    for (int i = 0; i < n; ++i)
      o << " Atom: " << ifmt(i + 1, 4) << nm(i) << "  Corrected charge:" << ffmt(r.charge[i], 12, 6) << "  Before:" << ffmt(raw[i], 12, 6) << "\n";
    o << " Summing up all corrected charges:" << ffmt(r.charge.sum(), 12, 7) << "\n";
    if (becke)
      o << " Note: The values shown after \"Corrected charge\" are atomic dipole moment corrected Becke charges, the ones after \"Before\" are normal Becke charges\n";
    else
      o << " Note: The values shown after \"Corrected charge\" are ADCH charges, the ones after \"Before\" are Hirshfeld charges\n";
    double ad[3];
    xyzsum(r.charge, ad);
    const double adcdip = std::sqrt(ad[0] * ad[0] + ad[1] * ad[1] + ad[2] * ad[2]);
    o << " \n Total dipole from ADC charges (a.u.)" << ffmt(adcdip, 12, 7) << "  Error:" << ffmt(std::abs(adcdip - realdip), 12, 7) << "\n";
    o << " X/Y/Z of dipole moment from the charge (a.u.)" << ffmt(ad[0], 12, 6) << ffmt(ad[1], 12, 6) << ffmt(ad[2], 12, 6) << "\n";
  }
  if (cm5) {
    const bool sc = m == ChargeMethod::Cm5Scaled;
    const std::string nmq = sc ? "1.2*CM5" : "CM5";
    o << " \n" << (sc ? "                     ---------- 1.2*CM5 charges ----------\n" : "                       ---------- CM5 charges ----------\n");
    for (int i = 0; i < n; ++i)
      o << " Atom: " << ifmt(i + 1, 4) << nm(i) << "  " << nmq << " charge:" << ffmt(r.charge[i], 12, 6) << "  Hirshfeld charge:" << ffmt(raw[i], 12, 6) << "\n";
    o << " Summing up all " << nmq << " charges:" << ffmt(r.charge.sum(), 15, 8) << "\n \n";
    double cd[3];
    xyzsum(r.charge, cd);
    o << " Total dipole moment from " << nmq << " charges" << ffmt(std::sqrt(cd[0] * cd[0] + cd[1] * cd[1] + cd[2] * cd[2]), 12, 7) << " a.u.\n";
    o << " X/Y/Z of dipole moment from " << nmq << " charges" << ffmt(cd[0], 10, 5) << ffmt(cd[1], 10, 5) << ffmt(cd[2], 10, 5) << " a.u.\n";
  }
  return o.str();
}

// normalize_atmchg (if applied) + printatmchg + fragment lines
std::string final_charges_report(const Wavefunction& w, const ChargeResult& r, bool normalized, const ChargeOptions&) {
  std::ostringstream o;
  if (normalized) o << " \n Normalize sum of atomic populations to actual number of electrons...\n";
  const Eigen::VectorXd& q = normalized ? r.normalized_charge : r.charge;
  o << " \n Final atomic charges:\n";
  for (int i = 0; i < w.natoms(); ++i) o << " Atom" << ifmt(i + 1, 5) << "(" << a2(w.atoms[static_cast<size_t>(i)].symbol) << "): " << ffmt(q[i], 14, 8) << "\n";
  if (r.fragment_charge)
    o << " \n Fragment charge:" << ffmt(*r.fragment_charge, 14, 8) << "\n Fragment population:"
      << ffmt(*r.fragment_population, 14, 8) << "\n";
  return o.str();
}
}  // namespace

namespace {
// spacecharge_evengrid(chgtype, 1) (population.f90:1319): electron density on the uniform grid along the cell
// (setgrid_for_PBC option 4, EDF disabled, quick image path), Hirshfeld populations from the free-atom densities summed
// over the image cells (eleraddens(.,r,0) within atmrhocut), normalize_atmchg, then printatmchg (Hirshfeld) or doCM5
// with image sums (CM5 / 1.2*CM5, no dipole lines).
ChargeResult hirshfeld_evengrid(const Wavefunction& w0, ChargeMethod method, const ChargeOptions& opts) {
  if (opts.pbc_algorithm != 1)
    throw Unsupported("atomic centre grids for periodic systems (spacecharge with image sums) are not implemented");
  Wavefunction w = w0;
  w.edf.clear();  // "uniform grid cannot integrate well core density, so temporarily disable EDFs"
  const int n = w.natoms();
  std::ostringstream o;
  if (method == ChargeMethod::Hirshfeld) o << " Citation of Hirshfeld method: Theor. Chim. Acta. (Berl), 44, 129-138 (1977)\n";
  const GridSpec g = grid_pbc(w, 4, opts.pbc_spacing);
  EvalOptions eo;
  eo.nthreads = opts.nthreads;
  const Eigen::VectorXd rho = evaluate_grid(w, Func::Rho, g, {}, eo);
  o << " Calculating electron density grid data...\n";
  detail::Mat3 m{};
  for (size_t r = 0; r < 3; ++r)
    for (size_t c = 0; c < 3; ++c) m[r][c] = g.gv[c][r];
  const double dvol = std::abs(detail::detmat3(m));
  o << " Calculating Hirshfeld charges...\n";
  Eigen::VectorXd pop = Eigen::VectorXd::Zero(n);
  std::vector<double> atmrho(static_cast<size_t>(n));
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) {
        const double v = rho(i + static_cast<Eigen::Index>(g.nx) * (j + static_cast<Eigen::Index>(g.ny) * k));
        if (std::abs(v) < 1e-11) continue;
        const Vec3 p = g.point(i, j, k);
        std::fill(atmrho.begin(), atmrho.end(), 0.0);
        for_cell_images(w, p, [&](const Vec3& t) {
          for (int ia = 0; ia < n; ++ia) {
            const Atom& a = w.atoms[static_cast<size_t>(ia)];
            const double ax = a.xyz_bohr[0] + t[0], ay = a.xyz_bohr[1] + t[1], az = a.xyz_bohr[2] + t[2];
            const double d2 = (ax - p[0]) * (ax - p[0]) + (ay - p[1]) * (ay - p[1]) + (az - p[2]) * (az - p[2]);
            const double cut = atmrhocut_bohr(a.Z);
            if (d2 > cut * cut) continue;
            atmrho[static_cast<size_t>(ia)] += detail::interp_radial_density(a.Z, std::sqrt(d2));
          }
        });
        double pro = 0;
        for (double x : atmrho) pro += x;
        if (pro > 0)
          for (int ia = 0; ia < n; ++ia) pop[ia] = pop[ia] + atmrho[static_cast<size_t>(ia)] / pro * v * dvol;
      }
  o << " \n";
  for (int i = 0; i < n; ++i)
    o << " Hirshfeld population of atom " << ifmt(i + 1, 5) << "(" << a2(w.atoms[static_cast<size_t>(i)].symbol) << ") is" << ffmt(pop[i], 14, 8) << "\n";
  o << " Sum of atomic populations:" << ffmt(pop.sum(), 20, 10) << "\n";
  ChargeResult r;
  r.method = method;
  Eigen::VectorXd q(n);
  for (int i = 0; i < n; ++i) q[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - pop[i];
  // normalize_atmchg
  o << " \n Normalize sum of atomic populations to actual number of electrons...\n";
  double tot = 0;
  for (int i = 0; i < n; ++i) tot = tot + (w.atoms[static_cast<size_t>(i)].nuclear_charge - q[i]);
  const double fac = w.n_electrons() / tot;
  for (int i = 0; i < n; ++i) q[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - fac * (w.atoms[static_cast<size_t>(i)].nuclear_charge - q[i]);
  r.uncorrected_charge = q;
  if (method == ChargeMethod::Hirshfeld) {
    o << " \n Final atomic charges:\n";
    for (int i = 0; i < n; ++i) o << " Atom" << ifmt(i + 1, 5) << "(" << a2(w.atoms[static_cast<size_t>(i)].symbol) << "): " << ffmt(q[i], 14, 8) << "\n";
  } else {  // doCM5(charge, itype, 0), PBC branch
    const bool sc = method == ChargeMethod::Cm5Scaled;
    static const std::vector<double> csd = [] { std::vector<double> v; for (const auto& row : data_table("element_covr")) v.push_back(row.at(1)); return v; }();
    static const std::vector<double> pyy = [] { std::vector<double> v; for (const auto& row : data_table("element_covr_pyy")) v.push_back(row.at(1)); return v; }();
    std::vector<double> radius(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      const int z = w.atoms[static_cast<size_t>(i)].Z;
      radius[static_cast<size_t>(i)] = z <= 96 ? (csd[static_cast<size_t>(z)] + pyy[static_cast<size_t>(z)]) / 2 : pyy[static_cast<size_t>(z)];
    }
    const PbcFlags pf = pbc_flags(w.cell);
    const int nx = pf.x ? w.pbc_n[0] : 0, ny = pf.y ? w.pbc_n[1] : 0, nz = pf.z ? w.pbc_n[2] : 0;
    Eigen::VectorXd cm(n);
    for (int i = 0; i < n; ++i) {
      double corr = 0;
      const Vec3& ai = w.atoms[static_cast<size_t>(i)].xyz_bohr;
      for (int j = 0; j < n; ++j) {
        if (i == j) continue;
        const Vec3& aj = w.atoms[static_cast<size_t>(j)].xyz_bohr;
        const double tv = cm5_tval(w.atoms[static_cast<size_t>(i)].Z, w.atoms[static_cast<size_t>(j)].Z);
        double ct = 0;
        for (int ic = -nx; ic <= nx; ++ic)
          for (int jc = -ny; jc <= ny; ++jc)
            for (int kc = -nz; kc <= nz; ++kc) {
              const Vec3 t = tvec_pbc(w.cell, ic, jc, kc);
              const double x2 = (aj[0] + t[0] - ai[0]) * (aj[0] + t[0] - ai[0]), y2 = (aj[1] + t[1] - ai[1]) * (aj[1] + t[1] - ai[1]),
                           z2 = (aj[2] + t[2] - ai[2]) * (aj[2] + t[2] - ai[2]);
              const double dist = std::sqrt(x2 + y2 + z2);
              ct = ct + tv * std::exp(-2.474 * (dist * 0.529177210903 - radius[static_cast<size_t>(i)] - radius[static_cast<size_t>(j)]));
            }
        corr = corr + ct;
      }
      cm[i] = q[i] + corr;
    }
    if (sc) cm = cm * 1.2;
    const std::string nmq = sc ? "1.2*CM5" : "CM5";
    o << " \n" << (sc ? "                     ---------- 1.2*CM5 charges ----------\n" : "                       ---------- CM5 charges ----------\n");
    for (int i = 0; i < n; ++i)
      o << " Atom: " << ifmt(i + 1, 4) << a2(w.atoms[static_cast<size_t>(i)].symbol) << "  " << nmq << " charge:" << ffmt(cm[i], 12, 6)
        << "  Hirshfeld charge:" << ffmt(q[i], 12, 6) << "\n";
    o << " Summing up all " << nmq << " charges:" << ffmt(cm.sum(), 15, 8) << "\n";
    q = cm;
  }
  r.charge = q;
  r.normalized_charge = q;
  r.population = Eigen::VectorXd::Zero(n);
  for (int i = 0; i < n; ++i) r.population[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - q[i];
  if (opts.fragment) {
    double fq = 0, fz = 0;
    for (int a : *opts.fragment) {
      fq += q[a - 1];
      fz += w.atoms[static_cast<size_t>(a - 1)].nuclear_charge;
    }
    r.fragment_charge = fq;
    r.fragment_population = fz - fq;
    o << "\n Fragment charge:" << ffmt(fq, 14, 8) << "\n Fragment population:" << ffmt(fz - fq, 14, 8) << "\n";
  }
  r.report = o.str();
  return r;
}
}  // namespace

ChargeResult grid_charge_public_impl(const Wavefunction& w, ChargeMethod method, const ChargeOptions& opts) {
  if (method != ChargeMethod::Hirshfeld && method != ChargeMethod::Vdd && method != ChargeMethod::Becke &&
      method != ChargeMethod::Adch && method != ChargeMethod::Cm5 && method != ChargeMethod::Cm5Scaled &&
      method != ChargeMethod::HirshfeldI && method != ChargeMethod::Mbis)
    throw std::invalid_argument("grid charge method is not implemented");
  if (method == ChargeMethod::Vdd) return vdd_charges(w, opts);
  if (method == ChargeMethod::Becke) return becke_charges(w, opts);
  if (method == ChargeMethod::Cm5 || method == ChargeMethod::Cm5Scaled)
    return cm5_charges(w, opts, method == ChargeMethod::Cm5Scaled);
  if (method == ChargeMethod::Adch) return adc_charges(w, opts);
  if (method == ChargeMethod::HirshfeldI) return hirshfeld_i_charges(w, opts);
  if (method == ChargeMethod::Mbis) return mbis_charges(w, opts);
  return grid_charges(w, method, opts);
}

ChargeResult grid_charge_public(const Wavefunction& w, ChargeMethod method, const ChargeOptions& opts) {
  checked_fragment(w, opts.fragment);  // range check before any per-method use of the fragment
  if (w.cell.dims > 0 && (method == ChargeMethod::Hirshfeld || method == ChargeMethod::Cm5 || method == ChargeMethod::Cm5Scaled))
    return hirshfeld_evengrid(w, method, opts);
  ChargeResult r = grid_charge_public_impl(w, method, opts);
  // Fragment values as printed by the original after the final charges (population.f90:1301-1302 / 749-750):
  // sum(charge(frag1)) and sum(a(frag1)%charge) - sum(charge(frag1)), with the final charges (normalized; MBIS(20)
  // prints its raw charges). Screen report, CLI JSON and Python all use these fields.
  r.fragment_charge.reset();
  r.fragment_population.reset();
  r.fragment_spin_population.reset();
  if (opts.fragment) {
    const Eigen::VectorXd& q = method == ChargeMethod::Mbis && w.cell.dims == 0 ? r.charge : r.normalized_charge;
    double fq = 0, fz = 0;
    for (int a : *opts.fragment) fq += q[a - 1];
    for (int a : *opts.fragment) fz += w.atoms[static_cast<size_t>(a - 1)].nuclear_charge;
    r.fragment_charge = fq;
    r.fragment_population = fz - fq;
  }
  if (method == ChargeMethod::Mbis) {
    r.report += final_charges_report(w, r, w.cell.dims > 0, opts);  // MBIS(1,1) normalizes (imode=1)
  } else if (method == ChargeMethod::HirshfeldI) {
    r.report += final_charges_report(w, r, true, opts);
  } else {
    r.report = spacecharge_report(w, method, r) + final_charges_report(w, r, true, opts);
  }
  return r;
}

namespace {
// 8 -> 8 of periodic systems (orbcomp.f90:793, gen_orbatmcomp_space(1,.,1,nmo,1,0)): 0.35 Bohr uniform grid
OrbCompResult orbcomp_hirshfeld_evengrid(const Wavefunction& w, std::vector<int> orbitals, const OrbCompOptions& opts) {
  const int n = w.natoms();
  if (orbitals.empty())
    for (int i = 0; i < w.nmo(); ++i) orbitals.push_back(i);
  for (int orb : orbitals)
    if (orb < 0 || orb >= w.nmo()) throw std::invalid_argument("orbital index out of range");
  std::vector<double> sums;
  const Eigen::MatrixXd comp = detail::orbcomp_evengrid(w, orbitals, 0.35, opts.nthreads, &sums);
  OrbCompResult out;
  for (size_t io = 0; io < orbitals.size(); ++io) {
    OrbitalComposition c;
    c.orbital = orbitals[io];
    c.atom_total = comp.col(static_cast<Eigen::Index>(io)) * 100.0;
    c.delocalization_index = c.atom_total.squaredNorm() / 100.0;
    c.sum_before_normalization = sums[io] * 100.0;  // not printed by the original for periodic systems
    if (opts.fragment1) {
      c.fragment1 = 0.0;
      for (int at : *opts.fragment1) c.fragment1 += c.atom_total[at - 1] / 100.0;
    }
    out.orbitals.push_back(std::move(c));
  }
  (void)n;
  return out;
}
}  // namespace

OrbCompResult grid_orbital_composition_impl(const Wavefunction& w, std::vector<int> orbitals,
                                          const OrbCompOptions& opts) {
  if (w.cell.dims > 0 && (opts.method == OrbCompMethod::Becke || opts.method == OrbCompMethod::HirshfeldI))
    throw std::invalid_argument("Error: This analysis does not support periodic wavefunctions!");  // orbcomp.f90:45
  if (w.cell.dims > 0 && opts.method == OrbCompMethod::Hirshfeld) return orbcomp_hirshfeld_evengrid(w, std::move(orbitals), opts);
  if (opts.method != OrbCompMethod::Hirshfeld && opts.method != OrbCompMethod::Becke &&
      opts.method != OrbCompMethod::HirshfeldI)
    throw std::invalid_argument("grid orbital composition method is not implemented");
  const int n = w.natoms();
  // orbcomp_main option 10 (orbcomp.f90:70): Hirshfeld_I(2) with the global radpot/sphpot (settings.ini 75/434),
  // then orbatmcomp_space(3) uses the final atmraddens through fdens_rad.
  std::vector<RadialDensity> hi_radial;
  if (opts.method == OrbCompMethod::HirshfeldI)
    hi_radial = hirshfeld_i_core(w, atmrad_folder(opts.atmrad_dir), 75, 434, opts.nthreads).radial;
  // orbatmcomp_space (orbcomp.f90:679-687), iautointgrid=1: radpot=30, sphpot=302, radcut=15.
  const MolecularGrid g = becke_grid(w, 30, 302, 15.0, opts.nthreads);
  const size_t np = g.pts.size();
  // allpotw: Becke weight (itype 2) or Hirshfeld/Hirshfeld-I weight (itype 1/3), times gridorg%value.
  std::vector<double> allpotw(np, 0.0);
  if (opts.method == OrbCompMethod::Becke) {
    for (size_t k = 0; k < np; ++k) allpotw[k] = g.w_becke[k] * g.w_grid[k];
  } else if (opts.method == OrbCompMethod::Hirshfeld) {
    const std::vector<double> atomrho = atomic_densities(w, g.pts);  // calcatmdens(jatm,...,0)
    for (size_t k = 0; k < np; ++k) {
      double promol = 0.0;
      for (int j = 0; j < n; ++j) promol += atomrho[k * static_cast<size_t>(n) + static_cast<size_t>(j)];
      const double self = atomrho[k * static_cast<size_t>(n) + static_cast<size_t>(g.atom[k])];
      allpotw[k] = (promol != 0.0 ? self / promol : 0.0) * g.w_grid[k];
    }
  } else {
    for (size_t k = 0; k < np; ++k) {
      double promol = 0.0, self = 0.0;
      for (int j = 0; j < n; ++j) {
        const Vec3& ac = w.atoms[static_cast<size_t>(j)].xyz_bohr;
        const Vec3& p = g.pts[k];
        const double r = std::sqrt((ac[0] - p[0]) * (ac[0] - p[0]) + (ac[1] - p[1]) * (ac[1] - p[1]) +
                                   (ac[2] - p[2]) * (ac[2] - p[2]));
        const double v = radial_value(hi_radial[static_cast<size_t>(j)], r);  // fdens_rad
        promol += v;
        if (j == g.atom[k]) self = v;
      }
      allpotw[k] = (promol != 0.0 ? self / promol : 0.0) * g.w_grid[k];
    }
  }
  OrbCompResult out;
  if (orbitals.empty())
    for (int i = 0; i < w.nmo(); ++i) orbitals.push_back(i);
  for (int orb : orbitals) {
    if (orb < 0 || orb >= w.nmo()) throw std::invalid_argument("orbital index out of range");
    const std::vector<int> one{orb};
    const Eigen::MatrixXd v = orbital_values(w, g.pts, one, EvalOptions{.nthreads = opts.nthreads});
    Eigen::VectorXd pop = Eigen::VectorXd::Zero(n);
    for (size_t k = 0; k < np; ++k) {
      if (allpotw[k] < 1e-8) continue;  // orbcomp.f90:1021
      const double val = v(static_cast<Eigen::Index>(k), 0);
      pop[g.atom[k]] += val * val * allpotw[k];
    }
    double sum = 0.0;
    for (int i = 0; i < n; ++i) sum += pop[i];
    OrbitalComposition c;
    c.orbital = orb;
    c.atom_total = pop / sum * 100.0;
    c.delocalization_index = c.atom_total.squaredNorm() / 100.0;
    c.sum_before_normalization = sum * 100.0;
    if (opts.fragment1) {
      c.fragment1 = 0.0;
      for (int a : *opts.fragment1) c.fragment1 += c.atom_total[a - 1] / 100.0;
    }
    out.orbitals.push_back(std::move(c));
  }
  return out;
}

const Eigen::VectorXd& chg_charges(const ChargeResult& r) {
  // MBIS (MBIS, population.f90:5258) with atomic-centre grids passes the raw charges (normalize only when imode==1;
  // the periodic branch stores the normalized ones in `charge`).
  if (r.method == ChargeMethod::Mbis) return r.charge;
  return r.normalized_charge.size() ? r.normalized_charge : r.charge;
}

std::string chg_file_text(const Wavefunction& w, const Eigen::VectorXd& q) {
  constexpr double b2a = 0.529177210903;  // define.f90
  std::string o;
  for (int i = 0; i < w.natoms(); ++i) {
    const auto& a = w.atoms[static_cast<size_t>(i)];
    std::string nm = a.symbol.size() >= 2 ? a.symbol.substr(0, 2) : a.symbol + std::string(2 - a.symbol.size(), ' ');
    o += nm + detail::fmt_F(a.xyz_bohr[0] * b2a, 12, 6) + detail::fmt_F(a.xyz_bohr[1] * b2a, 12, 6) +
         detail::fmt_F(a.xyz_bohr[2] * b2a, 12, 6) + detail::fmt_F(q[i], 15, 10) + "\n";
  }
  return o;
}

std::vector<ChgAtom> read_chg_file(const std::string& path) {
  constexpr double b2a = 0.529177210903;
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  std::vector<ChgAtom> v;
  std::string line;
  while (std::getline(in, line)) {
    if (line.find_first_not_of(" \t\r") == std::string::npos) break;  // totlinenum(10,1): lines up to the first blank one
    std::istringstream ls(line);
    ChgAtom a;
    double x, y, z;
    if (!(ls >> a.name >> x >> y >> z >> a.charge)) throw std::runtime_error("bad .chg line: " + line);
    a.Z = element_index(a.name);
    a.xyz_bohr = {x / b2a, y / b2a, z / b2a};
    v.push_back(a);
  }
  return v;
}

ChargeInteraction fragment_charge_interaction(const std::vector<ChgAtom>& at, const Fragment& f1, const Fragment& f2) {
  constexpr double au2kJ = 2625.5, au2kcal = 627.51;  // define.f90
  const int n = static_cast<int>(at.size());
  float eleint = 0.0f;  // undeclared in coulint_atmchg, which has no IMPLICIT REAL*8: default REAL
  for (int i : f1)
    for (int j : f2) {
      if (i < 1 || i > n || j < 1 || j > n) throw std::invalid_argument("fragment atom index out of range");
      const Vec3& a = at[static_cast<size_t>(i - 1)].xyz_bohr;
      const Vec3& b = at[static_cast<size_t>(j - 1)].xyz_bohr;
      const double r = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
      eleint = static_cast<float>(static_cast<double>(eleint) +
                                  at[static_cast<size_t>(i - 1)].charge * at[static_cast<size_t>(j - 1)].charge / r);
    }
  ChargeInteraction r;
  r.hartree = eleint;
  r.kj_mol = static_cast<double>(eleint) * au2kJ;
  r.kcal_mol = static_cast<double>(eleint) * au2kcal;
  r.report = " Electrostatic interaction energy:" + detail::fmt_F(r.kj_mol, 12, 2) + " kJ/mol" + detail::fmt_F(r.kcal_mol, 12, 2) +
             " kcal/mol\n \n";
  return r;
}

}  // namespace openmtf
