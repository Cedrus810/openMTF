// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
//
// Main menu 18, options 5 (exctransdip), 11 between two excited states (genTDM_2exc), 13 (genexcitNO) and 18
// (dissym_factor) of excittrans.f90. The double loops over configurations are written as products of the coefficient
// matrices X(occupied, virtual) of the excitation and de-excitation parts. Corrected bugs of the original:
//  - 13, closed shell: the cross terms of the excited-state density lacked the factor 2 that its local terms (and the
//    hole/electron analysis of the original) have, so the density depended on the choice of degenerate orbitals.
//  - 11 between two states, open shell: the ground-state alpha (beta) density was weighted with the alpha (beta)
//    excitations only, so the total disagreed with option 5.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <sstream>
#include <stdexcept>

#include "excitation_analysis_internal.hpp"
#include "fortran_fmt.hpp"
#include "fortran_io.hpp"
#include "gtf_build.hpp"
#include "gtf_integrals.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "vmd_transition.hpp"

namespace openmtf {
namespace {

using detail::fmt_1PE;
using detail::fmt_F;
using detail::fmt_I;

constexpr double kAu2eV = 27.2113838;
size_t U(int i) {
  return static_cast<size_t>(i);
}

const ExcitationState& state_at(const ExcitationData& d, int i) {
  if (i < 1 || i > static_cast<int>(d.states.size()))
    throw std::invalid_argument("excited-state index out of range");
  return d.states[U(i - 1)];
}

struct StateCoefficients {
  int nblocks = 0;
  std::vector<Eigen::MatrixXd> x;  // 2 * (left * nblocks + right) + direction
  Eigen::MatrixXd& at(int left, int right, int direction) {
    return x[U(2 * (left * nblocks + right) + direction)];
  }
  const Eigen::MatrixXd& at(int left, int right, int direction) const {
    return x[U(2 * (left * nblocks + right) + direction)];
  }
};

/// Coefficients of one state for every ordered occupied/virtual spin-block pair.
StateCoefficients coefficient_matrices(const ExcitationState& s,
                                       const std::vector<detail::ExcitationSpinBlock>& blocks) {
  StateCoefficients out{static_cast<int>(blocks.size()), {}};
  for (const auto& left : blocks)
    for (const auto& right : blocks)
      out.x.insert(out.x.end(), 2, Eigen::MatrixXd::Zero(left.nocc, right.nvir));
  for (const auto& t : s.transitions) {
    const auto pair = detail::checked_excitation_blocks(t, blocks);
    out.at(pair.left, pair.right, t.direction == ExcitationDirection::Forward ? 0 : 1)(
        t.left - 1, t.right - blocks[U(pair.right)].vir_off - 1) += t.coefficient;
  }
  return out;
}

/// <i|-r|j> or the magnetic counterpart in the basis functions.
std::array<Eigen::MatrixXd, 3> moment_integrals(const Wavefunction& w, bool magnetic) {
  if (magnetic)
    return detail::basis_magnetic(w);
  auto d = dipole(*w.basis, w.atoms, {0.0, 0.0, 0.0});
  for (auto& m : d)
    m = -m;
  return d;
}

bool same_spin(const StateDipoles& d) {
  return std::all_of(d.multiplicity.begin(), d.multiplicity.end(), [&](int m) { return m == d.multiplicity[0]; });
}

double strength(double ev, const StateDipoles& d, int i, int j) {
  double s = 0;
  for (const auto& m : d.moment)
    s += m(i, j) * m(i, j);
  return 2.0 / 3.0 * ev / kAu2eV * s;
}

std::string vector_text(const StateDipoles& d, int i, int j) {
  return fmt_F(d.moment[0](i, j), 14, 7) + fmt_F(d.moment[1](i, j), 14, 7) + fmt_F(d.moment[2](i, j), 14, 7);
}

}  // namespace

StateDipoles state_dipoles(const Wavefunction& w, const ExcitationData& data, bool magnetic, bool ground_only) {
  const auto blocks = detail::excitation_spin_blocks(w);
  const int n = static_cast<int>(data.states.size()), nb = w.basis->nbasis();
  if (n == 0)
    throw std::invalid_argument("the file has no excited states");
  StateDipoles out;
  out.magnetic = magnetic, out.ground_only = ground_only;
  std::vector<StateCoefficients> x;
  for (const auto& s : data.states) {
    out.multiplicity.push_back(s.multiplicity);
    out.energy_ev.push_back(s.energy_ev);
    x.push_back(coefficient_matrices(s, blocks));
  }
  for (const auto& a : w.atoms)
    for (size_t k = 0; k < 3; ++k)
      out.nuclear[k] += a.nuclear_charge * a.xyz_bohr[k];
  const auto ints = moment_integrals(w, magnetic);
  for (size_t k = 0; k < 3; ++k) {
    Eigen::MatrixXd m = Eigen::MatrixXd::Zero(n + 1, n + 1);
    std::vector<Eigen::MatrixXd> mo;
    double ground = 0;
    for (const auto& b : blocks) {
      const auto c = w.basis_coef.middleRows(b.offset, nb);
      mo.push_back(c * ints[k] * c.transpose());
    }
    for (Eigen::Index row = 0; row < w.basis_coef.rows(); ++row) {
      const int local = static_cast<int>(row % nb);
      ground += w.occ[U(row)] * mo[U(row < nb ? 0 : 1)](local, local);
    }
    m(0, 0) = ground;
    // Ground to excited: the de-excitations enter with a minus sign for the magnetic moment only
    for (int s = 0; s < n; ++s)
      for (size_t b = 0; b < blocks.size(); ++b) {
        const auto ov = mo[b].block(0, blocks[b].vir_off, blocks[b].nocc, blocks[b].nvir);
        const double f = x[U(s)].at(static_cast<int>(b), static_cast<int>(b), 0).cwiseProduct(ov).sum();
        const double r = x[U(s)].at(static_cast<int>(b), static_cast<int>(b), 1).cwiseProduct(ov).sum();
        m(0, s + 1) += blocks[b].factor * (magnetic ? f - r : f + r);
      }
    for (int i = 0; i < n && !ground_only; ++i) {
      std::vector<Eigen::MatrixXd> l(x[U(i)].x.size());
      for (size_t il = 0; il < blocks.size(); ++il)
        for (size_t ir = 0; ir < blocks.size(); ++ir)
          for (int dir = 0; dir < 2; ++dir) {
            const auto& left = blocks[il];
            const auto& right = blocks[ir];
            const Eigen::MatrixXd& xi = x[U(i)].at(static_cast<int>(il), static_cast<int>(ir), dir);
            const size_t p = U(2 * (il * blocks.size() + ir) + dir);
            l[p] = xi * mo[ir].block(right.vir_off, right.vir_off, right.nvir, right.nvir) -
                   mo[il].topLeftCorner(left.nocc, left.nocc) * xi + ground * xi;
          }
      for (int j = i; j < n; ++j) {
        if (out.multiplicity[U(i)] != out.multiplicity[U(j)])
          continue;
        double t = 0;
        for (size_t il = 0; il < blocks.size(); ++il)
          for (size_t ir = 0; ir < blocks.size(); ++ir)
            for (int dir = 0; dir < 2; ++dir) {
              const size_t p = U(2 * (il * blocks.size() + ir) + dir);
              t += (dir ? -1.0 : 1.0) * blocks[il].factor *
                   l[p].cwiseProduct(x[U(j)].at(static_cast<int>(il), static_cast<int>(ir), dir)).sum();
            }
        m(i + 1, j + 1) = t;
      }
    }
    // <j|M|i>: the electric operator is symmetric, the (real) magnetic one antisymmetric
    for (int i = 0; i <= n; ++i)
      for (int j = i + 1; j <= n; ++j)
        m(j, i) = magnetic ? -m(i, j) : m(i, j);
    out.moment[k] = m;
  }
  return out;
}

std::string StateDipoles::text() const {
  const int n = static_cast<int>(energy_ev.size());
  const std::string kind = magnetic ? "magnetic" : "electric";
  auto diff = [&](int i, int j) { return std::abs(energy_ev[U(j - 1)] - energy_ev[U(i - 1)]); };
  std::string o =
      " Note: The transition dipole moments reported below only correspond to spatial part, the spin part is not taken "
      "into account!\n\n";
  const std::string note =
      " Note: In below output the case of i=j corresponds to contribution of electron to dipole moment of excited "
      "state i (contribution of "
      "nuclear charges is not taken into account!)\n";
  if (same_spin(*this)) {
    const std::string head = std::string("     i     j         X             Y             Z        Diff.(eV)") +
                             (magnetic ? "\n" : "   Oscil.str\n");
    auto line = [&](int i, int j, double e) {
      return fmt_I(i, 6) + fmt_I(j, 6) + vector_text(*this, i, j) + fmt_F(e, 12, 5) +
             (magnetic ? "" : fmt_F(strength(e, *this, i, j), 12, 5)) + "\n";
    };
    if (!magnetic)
      o += " Ground state electric dipole moment in X,Y,Z:" + fmt_F(moment[0](0, 0) + nuclear[0], 12, 6) +
           fmt_F(moment[1](0, 0) + nuclear[1], 12, 6) + fmt_F(moment[2](0, 0) + nuclear[2], 12, 6) + " a.u.\n\n";
    o += " Transition " + kind + " dipole moment between ground state (0) and excited states (a.u.)\n" + head;
    for (int j = 1; j <= n; ++j)
      o += line(0, j, energy_ev[U(j - 1)]);
    if (ground_only)
      return o;
    o += " \n" + (magnetic ? "" : note) + " Transition " + kind + " dipole moment between excited states (a.u.):\n" +
         head;
    for (int i = 1; i <= n; ++i)
      for (int j = i; j <= n; ++j)
        o += line(i, j, diff(i, j));
    return o;
  }
  // Singlet and triplet excited states of a singlet ground state
  std::vector<std::string> label{" S  0"};
  int ns = 0, nt = 0;
  for (int m : multiplicity)
    label.push_back(m == 1 ? " S" + fmt_I(++ns, 3) : m == 3 ? " T" + fmt_I(++nt, 3) : "    ?");
  const std::string head = "   i        j          X             Y             Z         Diff.(eV)  Osc.str.\n";
  auto line = [&](int i, int j, double e) {
    return label[U(i)] + " -- " + label[U(j)] + vector_text(*this, i, j) + fmt_F(e, 12, 4) +
           (j ? fmt_F(strength(e, *this, i, j), 12, 5) : "") + "\n";
  };
  o += note + " Transition " + kind + " dipole moment between singlet states (a.u.):\n" + head + line(0, 0, 0);
  for (int j = 1; j <= n; ++j)
    if (multiplicity[U(j - 1)] == 1)
      o += line(0, j, energy_ev[U(j - 1)]);
  if (ground_only)
    return o;
  for (int spin : {1, 3}) {
    if (spin == 3)
      o += "\n Transition " + kind + " dipole moment between triplet states (a.u.):\n" + head;
    for (int i = 1; i <= n; ++i)
      for (int j = i; j <= n; ++j)
        if (multiplicity[U(i - 1)] == spin && multiplicity[U(j - 1)] == spin)
          o += line(i, j, diff(i, j));
  }
  o += "\n Excitation energies (eV):\n";
  for (int spin : {1, 3})
    for (int i = 1; i <= n; ++i)
      if (multiplicity[U(i - 1)] == spin)
        o += label[U(i)] + fmt_F(energy_ev[U(i - 1)], 12, 4) + "\n";
  return o;
}

std::string StateDipoles::sos_text() const {
  if (magnetic || ground_only || !same_spin(*this))
    return "";
  const int n = static_cast<int>(energy_ev.size());
  std::string o = fmt_I(n, 12) + "\n";
  for (int i = 1; i <= n; ++i)
    o += fmt_I(i, 6) + fmt_F(energy_ev[U(i - 1)], 12, 6) + "\n";
  for (int i = 0; i <= n; ++i)
    for (int j = i; j <= n; ++j) {
      o += fmt_I(i, 6) + fmt_I(j, 6);
      for (const auto& m : moment)
        o += fmt_1PE(m(i, j), 15, 6, 2);
      o += "\n";
    }
  return o;
}

std::string StateDipoles::state_text() const {
  if (magnetic || ground_only || !same_spin(*this))
    return "";
  auto total = [&](int i, int width) {
    std::string s;
    for (size_t k = 0; k < 3; ++k)
      s += fmt_F(moment[k](i, i) + nuclear[k], width, 6);
    return s;
  };
  std::string o =
      " Note: The electric dipole moments shown below include both nuclear charge and electronic contributions\n";
  o += " Ground state electric dipole moment in X,Y,Z:" + total(0, 12) +
       " a.u.\n\n Excited state electric dipole moments (a.u.):\n";
  o += "  State         X             Y             Z        exc.(eV)    exc.(nm)\n";
  for (int i = 1; i <= static_cast<int>(energy_ev.size()); ++i)
    o += fmt_I(i, 6) + total(i, 14) + fmt_F(energy_ev[U(i - 1)], 12, 4) + fmt_F(1239.842 / energy_ev[U(i - 1)], 12, 2) +
         "\n";
  return o;
}

TransitionDensityMatrices state_pair_density_matrices(const Wavefunction& w, const ExcitationData& data, int istate,
                                                      int jstate) {
  const auto blocks = detail::excitation_spin_blocks(w);
  const auto xi = coefficient_matrices(state_at(data, istate), blocks),
             xj = coefficient_matrices(state_at(data, jstate), blocks);
  double overlap = 0;
  for (size_t il = 0; il < blocks.size(); ++il)
    for (size_t ir = 0; ir < blocks.size(); ++ir)
      for (int dir = 0; dir < 2; ++dir)
        overlap += (dir ? -1.0 : 1.0) * blocks[il].factor *
                   xi.at(static_cast<int>(il), static_cast<int>(ir), dir)
                       .cwiseProduct(xj.at(static_cast<int>(il), static_cast<int>(ir), dir))
                       .sum();
  TransitionDensityMatrices out;
  for (size_t b = 0; b < blocks.size(); ++b) {
    const Eigen::MatrixXd co = detail::excitation_coefficient_block(w, blocks[b], true),
                          cv = detail::excitation_coefficient_block(w, blocks[b], false);
    Eigen::MatrixXd vv = Eigen::MatrixXd::Zero(blocks[b].nvir, blocks[b].nvir);
    Eigen::MatrixXd oo = Eigen::MatrixXd::Zero(blocks[b].nocc, blocks[b].nocc);
    for (size_t other = 0; other < blocks.size(); ++other) {
      vv += xi.at(static_cast<int>(other), static_cast<int>(b), 0).transpose() *
                xj.at(static_cast<int>(other), static_cast<int>(b), 0) -
            xi.at(static_cast<int>(other), static_cast<int>(b), 1).transpose() *
                xj.at(static_cast<int>(other), static_cast<int>(b), 1);
      oo += xj.at(static_cast<int>(b), static_cast<int>(other), 0) *
                xi.at(static_cast<int>(b), static_cast<int>(other), 0).transpose() -
            xj.at(static_cast<int>(b), static_cast<int>(other), 1) *
                xi.at(static_cast<int>(b), static_cast<int>(other), 1).transpose();
    }
    Eigen::MatrixXd d = blocks[b].factor * (cv.transpose() * vv * cv - co.transpose() * oo * co);
    d += overlap * density_matrix(w, blocks[b].spin);
    (b == 0 ? out.alpha : out.beta) = d;
  }
  return out;
}

Wavefunction excited_state_natural_orbitals(const Wavefunction& w, const ExcitationData& data, int state,
                                            double cross_threshold) {
  if (cross_threshold < 0)
    throw std::invalid_argument("the threshold of the cross terms must not be negative");
  const auto blocks = detail::excitation_spin_blocks(w);
  const auto x = coefficient_matrices(state_at(data, state), blocks);
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(detail::basis_overlap(w));
  const Eigen::VectorXd q = es.eigenvalues().cwiseSqrt();
  const Eigen::MatrixXd &V = es.eigenvectors(), S = V * q.asDiagonal() * V.transpose(),
                        Si = V * q.cwiseInverse().asDiagonal() * V.transpose();
  const int nb = w.basis->nbasis();
  const bool rohf = detail::excitation_rohf(blocks);
  Wavefunction out = rohf ? detail::rohf_as_unrestricted(w) : w;
  out.orbital_sym.clear();
  out.kind = blocks.size() == 1 ? WfnKind::RestrictedMC : WfnKind::UnrestrictedMC;
  std::fill(out.energy.begin(), out.energy.end(), 0.0);
  for (size_t b = 0; b < blocks.size(); ++b) {
    Eigen::MatrixXd oo = Eigen::MatrixXd::Zero(blocks[b].nocc, blocks[b].nocc),
                    vv = Eigen::MatrixXd::Zero(blocks[b].nvir, blocks[b].nvir);
    for (size_t other = 0; other < blocks.size(); ++other) {
      for (int dir = 0; dir < 2; ++dir) {
        const Eigen::MatrixXd& a = x.at(static_cast<int>(b), static_cast<int>(other), dir);
        const Eigen::MatrixXd f =
            (a.array().abs() < cross_threshold).select(0.0, a);  // configurations used in the cross terms
        Eigen::MatrixXd o = f * f.transpose();
        o.diagonal() = a.rowwise().squaredNorm();
        const double sign = dir ? -1.0 : 1.0;
        oo += sign * o;
      }
      for (int dir = 0; dir < 2; ++dir) {
        const Eigen::MatrixXd& a = x.at(static_cast<int>(other), static_cast<int>(b), dir);
        const Eigen::MatrixXd f =
            (a.array().abs() < cross_threshold).select(0.0, a);  // configurations used in the cross terms
        Eigen::MatrixXd v = f.transpose() * f;
        v.diagonal() = a.colwise().squaredNorm().transpose();
        const double sign = dir ? -1.0 : 1.0;
        vv += sign * v;
      }
    }
    const Eigen::MatrixXd co = detail::excitation_coefficient_block(w, blocks[b], true),
                          cv = detail::excitation_coefficient_block(w, blocks[b], false);
    const Eigen::MatrixXd P =
        density_matrix(w, blocks[b].spin) + blocks[b].factor * (cv.transpose() * vv * cv - co.transpose() * oo * co);
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> no(S * P * S);
    const int offset = rohf ? static_cast<int>(b) * nb : blocks[b].offset;
    for (int i = 0; i < nb; ++i) {  // descending occupation numbers
      out.occ[U(offset + i)] = no.eigenvalues()[nb - 1 - i];
      out.basis_coef.row(offset + i) = (Si * no.eigenvectors().col(nb - 1 - i)).transpose();
    }
  }
  detail::regenerate_gtf_coef(out);
  return out;
}

DissymmetryResult dissymmetry_factors(const std::string& path, bool cpl) {
  std::ifstream f(path);
  if (!f)
    throw ParseError(path, 0, "cannot open file");
  std::vector<std::string> l;
  bool gaussian = false;
  for (std::string s; std::getline(f, s);) {
    if (!s.empty() && s.back() == '\r')
      s.pop_back();
    l.push_back(s);
    gaussian = gaussian || s.find("Gaussian, Inc") != std::string::npos;
  }
  auto last = [&](const std::string& label) {
    size_t k = l.size();
    for (size_t i = 0; i < l.size(); ++i)
      if (l[i].find(label) != std::string::npos)
        k = i;
    return k;
  };
  auto next = [&](const std::string& label, size_t i) {
    while (i < l.size() && l[i].find(label) == std::string::npos)
      ++i;
    if (i == l.size())
      throw ParseError(path, static_cast<long>(i), "cannot find " + label);
    return i;
  };
  auto numbers = [&](const std::string& s) {
    std::vector<double> v;
    for (auto t : detail::tokens(s)) {
      double x;
      if (!detail::parse_fortran_real(t, x))
        break;
      v.push_back(x);
    }
    return v;
  };
  auto need = [&](size_t i, size_t n, size_t from = 0) {
    const auto v = i < l.size() && l[i].size() > from ? numbers(l[i].substr(from)) : std::vector<double>{};
    if (v.size() < n)
      throw ParseError(path, static_cast<long>(i) + 1, "expected " + std::to_string(n) + " numbers");
    return v;
  };
  DissymmetryResult r;
  r.cpl = cpl;
  // Electric moments in the length form, as in most work on dissymmetry factors
  if (gaussian) {
    const size_t e = last("Ground to excited state transition electric dipole moments");
    if (e == l.size())
      throw ParseError(path, 0, "Unable to find transition moments");
    for (size_t i = e + 2; i < l.size() && !numbers(l[i]).empty(); ++i) {
      const auto v = need(i, 4);
      r.states.push_back({.electric = {v[1], v[2], v[3]}});
    }
    const size_t m = next("Ground to excited state transition magnetic dipole moments", e);
    size_t x = m;
    for (size_t k = 0; k < r.states.size(); ++k) {
      const auto v = need(m + 2 + k, 4);
      for (size_t d = 0; d < 3; ++d)
        r.states[k].magnetic[d] = v[d + 1] / 2;  // Gaussian prints <0|r x del|n>, without 1/2
      x = next(" Excited State", x + 1);
      auto before = [&](const char* unit) {
        const auto t = detail::tokens(std::string_view(l[x]).substr(0, l[x].find(unit)));
        double y;
        if (l[x].find(unit) == std::string::npos || t.empty() || !detail::parse_fortran_real(t.back(), y))
          throw ParseError(path, static_cast<long>(x) + 1, "cannot read the excitation energy");
        return y;
      };
      r.states[k].energy_ev = before(" eV");
      r.states[k].wavelength_nm = before(" nm");
    }
  } else {
    // Two blanks in front, to skip the spin-orbit corrected spectra
    const size_t e = last("  ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS");
    if (e == l.size())
      throw ParseError(path, 0, "Unable to find transition moments (Gaussian and ORCA outputs are supported)");
    for (size_t i = e + 5; i < l.size() && l[i].find_first_not_of(' ') != std::string::npos; ++i) {
      const auto v = need(i, 8, 17);
      r.states.push_back({.energy_ev = v[0], .wavelength_nm = v[2], .electric = {v[5], v[6], v[7]}});
    }
    const size_t m = next("  CD SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS", e) + 5;
    for (size_t k = 0; k < r.states.size(); ++k) {
      const auto v = need(m + k, 7, 17);
      r.states[k].magnetic = {v[4], v[5], v[6]};
    }
  }
  auto norm = [](const std::array<double, 3>& v) { return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); };
  for (auto& s : r.states) {
    if (cpl)
      for (double& x : s.magnetic)
        x = -x;
    const double e = norm(s.electric), m = norm(s.magnetic);
    double c =
        (s.electric[0] * s.magnetic[0] + s.electric[1] * s.magnetic[1] + s.electric[2] * s.magnetic[2]) / (e * m);
    c = std::clamp(c, -1.0, 1.0);
    s.angle_degree = std::acos(c) / 3.141592653589793 * 180;
    const double a = e * 2.54174619e-18, b = m * 1.85480184e-20;  // cgs
    s.dipole_strength = a * a + b * b;
    s.rotatory_strength = (cpl ? 1 : -1) * a * b * c;
    s.g = 4 * s.rotatory_strength / s.dipole_strength;
  }
  std::string& o = r.report;
  if (cpl)
    o += " Note: Loaded transition magnetic dipole moments are inverted, but calculated rotatory strength and g are "
         "not thus affected\n";
  for (int part = 0; part < 2; ++part) {
    o += std::string("\n Transition ") + (part ? "magnetic" : "electric") +
         " dipole moments (a.u.):\n State      X          Y          Z         norm\n";
    for (size_t k = 0; k < r.states.size(); ++k) {
      const auto& v = part ? r.states[k].magnetic : r.states[k].electric;
      o += fmt_I(static_cast<long long>(k) + 1, 5) + fmt_F(v[0], 11, 4) + fmt_F(v[1], 11, 4) + fmt_F(v[2], 11, 4) +
           fmt_F(norm(v), 11, 4) + "\n";
    }
  }
  o += "\n |e_tran|: transition electric dipole moment (1E-20 esu*cm); |m_tran|: transition magnetic dipole moment "
       "(1E-20 erg/Gauss)\n"
       " angle: between both moments (degree); R: rotatory strength (1E-40 cgs); D: dipole strength (1E-38 cgs)\n g: ";
  o += std::string(cpl ? "CPL" : "ECD") +
       " dissymmetry factor\n\n State Wavlen  |e_tran| |m_tran| angle  cos(angle)     R        D        g\n";
  for (size_t k = 0; k < r.states.size(); ++k) {
    const auto& s = r.states[k];
    o += fmt_I(static_cast<long long>(k) + 1, 5) + fmt_F(s.wavelength_nm, 8, 1) +
         fmt_F(norm(s.electric) * 2.54174619e-18 / 1e-20, 9, 2) +
         fmt_F(norm(s.magnetic) * 1.85480184e-20 / 1e-20, 9, 3) + fmt_F(s.angle_degree, 8, 2) +
         fmt_F(std::cos(s.angle_degree / 180 * 3.141592653589793), 10, 3) + fmt_F(s.rotatory_strength / 1e-40, 9, 1) +
         fmt_F(s.dipole_strength / 1e-38, 9, 1) + fmt_F(s.g, 11, 6) + "\n";
  }
  r.vmd_script = std::string(detail::kVmdTransitionHead) + " \n";
  for (int part = 0; part < 2; ++part)
    for (size_t k = 0; k < r.states.size(); ++k)
      for (size_t d = 0; d < 3; ++d)
        r.vmd_script += std::string("set ") + (part ? "mtran(" : "etran(") + std::to_string(d + 1) + "," +
                        std::to_string(k + 1) + ")" +
                        fmt_F(part ? r.states[k].magnetic[d] : r.states[k].electric[d], 12, 6) + "\n";
  r.vmd_script += std::string(" \n") + detail::kVmdTransitionTail;
  return r;
}

}  // namespace openmtf
