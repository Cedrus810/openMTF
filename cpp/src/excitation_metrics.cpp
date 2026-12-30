// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <stdexcept>

#include "basis_names.hpp"
#include "excitation_analysis_internal.hpp"
#include "fortran_fmt.hpp"
#include "fuzzy_evengrid.hpp"
#include "gtf_integrals.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "promol.hpp"

namespace openmtf {
namespace {

constexpr double kAu2eV = 27.2113838;
constexpr double kB2A = kBohrToAngstrom;

using detail::ExcitationSpinBlock;

const ExcitationState& state_at(const ExcitationData& data, int state_index) {
  if (state_index < 1 || state_index > static_cast<int>(data.states.size()))
    throw std::invalid_argument("excited-state index out of range");
  return data.states.at(static_cast<std::size_t>(state_index - 1));
}

int global_orbital(const ExcitationSpinBlock& b, int local) {
  return b.offset + local;
}

std::vector<Vec3> orbital_centroids(const Wavefunction& w) {
  const auto dip = dipole(*w.basis, w.atoms, {0.0, 0.0, 0.0});
  std::vector<Vec3> out(static_cast<std::size_t>(w.basis_coef.rows()));
  for (Eigen::Index i = 0; i < w.basis_coef.rows(); ++i) {
    for (int k = 0; k < 3; ++k)
      out[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] =
          w.basis_coef.row(i) * dip[static_cast<std::size_t>(k)] * w.basis_coef.row(i).transpose();
  }
  return out;
}

Eigen::VectorXd atomic_sums(const Eigen::VectorXd& basis_values, const BasisLayout& layout) {
  Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(layout.atom_start.size()));
  for (std::size_t i = 0; i < layout.atom_start.size(); ++i) {
    if (layout.atom_start[i] >= 0)
      out[static_cast<Eigen::Index>(i)] =
          basis_values.segment(layout.atom_start[i], layout.atom_end[i] - layout.atom_start[i]).sum();
  }
  return out;
}

/// <i|-r|j>
std::array<Eigen::MatrixXd, 3> electric_integrals(const Wavefunction& w) {
  auto dip = dipole(*w.basis, w.atoms, {0.0, 0.0, 0.0});
  for (auto& m : dip)
    m = -m;
  return dip;
}

}  // namespace

DeltaRResult delta_r_index(const Wavefunction& wfn, const ExcitationData& excitations, int state_index) {
  const auto& state = state_at(excitations, state_index);
  const auto blocks = detail::excitation_spin_blocks(wfn);
  DeltaRResult out;
  out.orbital_centroids = orbital_centroids(wfn);
  const auto& transitions = state.transitions;
  std::vector<double> combined(transitions.size());
  for (std::size_t i = 0; i < transitions.size(); ++i)
    combined[i] = transitions[i].coefficient;
  for (std::size_t i = 0; i < transitions.size(); ++i) {
    const auto& ti = transitions[i];
    if (ti.direction != ExcitationDirection::Forward)
      continue;
    for (std::size_t j = 0; j < transitions.size(); ++j) {
      const auto& tj = transitions[j];
      if (tj.direction == ExcitationDirection::Backward && ti.left == tj.left && ti.right == tj.right &&
          ti.left_spin == tj.left_spin && ti.right_spin == tj.right_spin)
        combined[i] += tj.coefficient;
    }
  }
  for (double c : combined)
    out.coefficient_sum_squares += c * c;
  for (std::size_t i = 0; i < transitions.size(); ++i) {
    const auto& t = transitions[i];
    if (t.direction != ExcitationDirection::Forward)
      continue;
    const auto pair = detail::checked_excitation_blocks(t, blocks);
    const auto& left = blocks[static_cast<std::size_t>(pair.left)];
    const auto& right = blocks[static_cast<std::size_t>(pair.right)];
    DeltaRContribution c;
    c.pair = static_cast<int>(i) + 1;
    c.left = global_orbital(left, t.left);
    c.right = global_orbital(right, t.right);
    c.left_spin = t.left_spin;
    c.right_spin = t.right_spin;
    c.coefficient = combined[i];
    const auto& a = out.orbital_centroids[static_cast<std::size_t>(c.left - 1)];
    const auto& d = out.orbital_centroids[static_cast<std::size_t>(c.right - 1)];
    for (int k = 0; k < 3; ++k)
      c.distance_bohr += (a[static_cast<std::size_t>(k)] - d[static_cast<std::size_t>(k)]) *
                         (a[static_cast<std::size_t>(k)] - d[static_cast<std::size_t>(k)]);
    c.distance_bohr = std::sqrt(c.distance_bohr);
    c.value_bohr = combined[i] * combined[i] / out.coefficient_sum_squares * c.distance_bohr;
    c.value_angstrom = c.value_bohr * kB2A;
    out.value_bohr += c.value_bohr;
    out.contributions.push_back(c);
  }
  out.value_angstrom = out.value_bohr * kB2A;
  char buffer[256];
  std::snprintf(buffer, sizeof buffer, " Excited state%5d:   Delta_r =%12.6f Bohr,%12.6f Angstrom\n", state.index,
                out.value_bohr, out.value_angstrom);
  out.report = buffer;
  return out;
}

namespace {
/// Mulliken partition of the moment given by a transition density matrix.
void partition_dipole(TransitionDipoleDecomposition& out, const Wavefunction& wfn, const TransitionDensityMatrices& tdm,
                      const std::array<Eigen::MatrixXd, 3>& dip) {
  const int nb = wfn.basis->nbasis();
  Eigen::MatrixXd total_tdm = tdm.alpha;
  if (tdm.beta.size())
    total_tdm += tdm.beta;
  out.basis_contribution.resize(3, nb);
  out.atom_contribution.resize(3, wfn.natoms());
  const BasisLayout layout = basis_layout(wfn);
  for (int k = 0; k < 3; ++k) {
    const Eigen::MatrixXd m = total_tdm.cwiseProduct(dip[static_cast<std::size_t>(k)]);
    out.basis_contribution.row(k) = (0.5 * (m.rowwise().sum() + m.colwise().sum().transpose())).transpose();
    out.atom_contribution.row(k) = atomic_sums(out.basis_contribution.row(k).transpose(), layout).transpose();
    out.atom_matrices[static_cast<std::size_t>(k)] = Eigen::MatrixXd::Zero(wfn.natoms(), wfn.natoms());
    for (int i = 0; i < wfn.natoms(); ++i) {
      if (layout.atom_start[static_cast<std::size_t>(i)] < 0)
        continue;
      for (int j = 0; j < wfn.natoms(); ++j) {
        if (layout.atom_start[static_cast<std::size_t>(j)] < 0)
          continue;
        const int bi = layout.atom_start[static_cast<std::size_t>(i)],
                  bj = layout.atom_start[static_cast<std::size_t>(j)];
        out.atom_matrices[static_cast<std::size_t>(k)](i, j) =
            m.block(bi, bj, layout.atom_end[static_cast<std::size_t>(i)] - bi,
                    layout.atom_end[static_cast<std::size_t>(j)] - bj)
                .sum();
      }
    }
  }
  out.atom_total_matrix = Eigen::MatrixXd::Zero(wfn.natoms(), wfn.natoms());
  for (int i = 0; i < wfn.natoms(); ++i)
    for (int j = 0; j < wfn.natoms(); ++j)
      for (int k = 0; k < 3; ++k)
        out.atom_total_matrix(i, j) +=
            out.atom_matrices[static_cast<std::size_t>(k)](i, j) * out.atom_matrices[static_cast<std::size_t>(k)](i, j);
}

TransitionDipoleDecomposition decompose_dipole(const Wavefunction& wfn, const ExcitationData& excitations,
                                               int state_index, bool magnetic) {
  const auto& state = state_at(excitations, state_index);
  const auto blocks = detail::excitation_spin_blocks(wfn);
  const auto dip = magnetic ? detail::basis_magnetic(wfn) : electric_integrals(wfn);
  const int nb = wfn.basis->nbasis();
  TransitionDipoleDecomposition out;
  std::vector<detail::ExcitationBlockPair> transition_blocks(state.transitions.size());
  for (std::size_t i = 0; i < state.transitions.size(); ++i) {
    const auto& t = state.transitions[i];
    transition_blocks[i] = detail::checked_excitation_blocks(t, blocks);
  }
  std::vector<std::array<Eigen::MatrixXd, 3>> mo_dipole(blocks.size());
  for (std::size_t ib = 0; ib < blocks.size(); ++ib) {
    const auto& b = blocks[ib];
    const Eigen::MatrixXd c = wfn.basis_coef.middleRows(b.offset, nb);
    for (int k = 0; k < 3; ++k)
      mo_dipole[ib][static_cast<std::size_t>(k)] = c * dip[static_cast<std::size_t>(k)] * c.transpose();
  }
  for (std::size_t i = 0; i < state.transitions.size(); ++i) {
    const auto& t = state.transitions[i];
    const auto pair = transition_blocks[i];
    const auto& left = blocks[static_cast<std::size_t>(pair.left)];
    const auto& right = blocks[static_cast<std::size_t>(pair.right)];
    DipoleContribution d;
    d.pair = static_cast<int>(i) + 1;
    d.left = global_orbital(left, t.left);
    d.right = global_orbital(right, t.right);
    d.left_spin = t.left_spin;
    d.right_spin = t.right_spin;
    d.coefficient = t.coefficient;
    for (int k = 0; k < 3; ++k) {
      d.dipole[static_cast<std::size_t>(k)] =
          pair.left == pair.right
              ? left.factor *
                    (magnetic && t.direction == ExcitationDirection::Backward ? -t.coefficient : t.coefficient) *
                    mo_dipole[static_cast<std::size_t>(pair.left)][static_cast<std::size_t>(k)](t.left - 1, t.right - 1)
              : 0.0;
      out.total[static_cast<std::size_t>(k)] += d.dipole[static_cast<std::size_t>(k)];
      d.norm += d.dipole[static_cast<std::size_t>(k)] * d.dipole[static_cast<std::size_t>(k)];
    }
    d.norm = std::sqrt(d.norm);
    out.orbital_pairs.push_back(d);
  }
  for (double x : out.total)
    out.norm += x * x;
  out.norm = std::sqrt(out.norm);
  if (!magnetic)
    out.oscillator_strength = 2.0 / 3.0 * state.energy_ev / kAu2eV * out.norm * out.norm;

  const auto type = magnetic ? TransitionDensityType::Velocity : TransitionDensityType::Electric;
  ExcitationData spin_conserving = excitations;
  auto& filtered = spin_conserving.states.at(static_cast<std::size_t>(state_index - 1));
  filtered.transitions.erase(std::remove_if(filtered.transitions.begin(), filtered.transitions.end(),
                                            [&](const auto& t) {
                                              const auto p = detail::checked_excitation_blocks(t, blocks);
                                              return p.left != p.right;
                                            }),
                             filtered.transitions.end());
  partition_dipole(out, wfn, transition_density_matrices(wfn, spin_conserving, state_index, type), dip);
  std::ostringstream report;
  report << " Transition dipole moment in X/Y/Z: " << detail::fmt_F(out.total[0], 11, 6) << " "
         << detail::fmt_F(out.total[1], 11, 6) << " " << detail::fmt_F(out.total[2], 11, 6) << " a.u.\n";
  report << " Norm of transition dipole moment:  " << detail::fmt_F(out.norm, 11, 6) << " a.u.\n";
  if (!magnetic)
    report << " Oscillator strength: " << detail::fmt_F(out.oscillator_strength, 12, 7) << "\n";
  out.report = report.str();
  return out;
}
}  // namespace

TransitionDipoleDecomposition decompose_electric_transition_dipole(const Wavefunction& wfn,
                                                                   const ExcitationData& excitations, int state_index) {
  return decompose_dipole(wfn, excitations, state_index, false);
}

TransitionDipoleDecomposition decompose_magnetic_transition_dipole(const Wavefunction& wfn,
                                                                   const ExcitationData& excitations, int state_index) {
  return decompose_dipole(wfn, excitations, state_index, true);
}

TransitionDipoleDecomposition decompose_state_pair_dipole(const Wavefunction& wfn, const ExcitationData& excitations,
                                                          int state_i, int state_j) {
  TransitionDipoleDecomposition out;
  partition_dipole(out, wfn, state_pair_density_matrices(wfn, excitations, state_i, state_j), electric_integrals(wfn));
  for (int k = 0; k < 3; ++k)
    out.total[static_cast<std::size_t>(k)] = out.basis_contribution.row(k).sum();
  out.norm = std::sqrt(out.total[0] * out.total[0] + out.total[1] * out.total[1] + out.total[2] * out.total[2]);
  const double de = std::abs(state_at(excitations, state_i).energy_ev - state_at(excitations, state_j).energy_ev);
  out.oscillator_strength = 2.0 / 3.0 * de / kAu2eV * out.norm * out.norm;
  out.report = " Transition dipole moment between excited states" + detail::fmt_I(state_i, 5) + " and" +
               detail::fmt_I(state_j, 5) + " in X/Y/Z:" + detail::fmt_F(out.total[0], 12, 6) +
               detail::fmt_F(out.total[1], 12, 6) + detail::fmt_F(out.total[2], 12, 6) + " a.u.\n";
  return out;
}

namespace {

/// Mulliken-like contributions of the basis functions to hole and electron, not normalized. Products of coefficients
/// below 0.001 are ignored as in the original.
std::pair<Eigen::VectorXd, Eigen::VectorXd> basis_hole_electron(const Wavefunction& wfn,
                                                                const ExcitationData& excitations, int state_index) {
  const auto& state = state_at(excitations, state_index);
  const auto blocks = detail::excitation_spin_blocks(wfn);
  const Eigen::MatrixXd s = wfn.cell.dims > 0 ? detail::basis_overlap(wfn) : overlap(*wfn.basis, wfn.atoms);
  Eigen::VectorXd hole = Eigen::VectorXd::Zero(s.rows()), electron = Eigen::VectorXd::Zero(s.rows());
  std::vector<detail::ExcitationBlockPair> tb(state.transitions.size());
  for (std::size_t i = 0; i < state.transitions.size(); ++i) {
    const auto& t = state.transitions[i];
    tb[i] = detail::checked_excitation_blocks(t, blocks);
  }
  for (std::size_t il = 0; il < blocks.size(); ++il) {
    for (std::size_t ir = 0; ir < blocks.size(); ++ir) {
      const auto& left = blocks[il];
      const auto& right = blocks[ir];
      Eigen::MatrixXd h = Eigen::MatrixXd::Zero(left.nocc, left.nocc);
      Eigen::MatrixXd e = Eigen::MatrixXd::Zero(right.nvir, right.nvir);
      for (std::size_t i = 0; i < state.transitions.size(); ++i) {
        if (tb[i].left != static_cast<int>(il) || tb[i].right != static_cast<int>(ir))
          continue;
        const auto& ti = state.transitions[i];
        for (std::size_t j = 0; j < state.transitions.size(); ++j) {
          if (tb[j].left != static_cast<int>(il) || tb[j].right != static_cast<int>(ir))
            continue;
          const auto& tj = state.transitions[j];
          if (ti.direction != tj.direction)
            continue;
          const double prod = ti.coefficient * tj.coefficient;
          if (std::abs(prod) < 0.001)
            continue;
          const double sign = ti.direction == ExcitationDirection::Forward ? 1.0 : -1.0;
          if (ti.right == tj.right)
            h(ti.left - 1, tj.left - 1) += sign * prod;
          if (ti.left == tj.left)
            e(ti.right - right.vir_off - 1, tj.right - right.vir_off - 1) += sign * prod;
        }
      }
      const Eigen::MatrixXd cocc = detail::excitation_coefficient_block(wfn, left, true);
      const Eigen::MatrixXd cvir = detail::excitation_coefficient_block(wfn, right, false);
      const Eigen::MatrixXd dh = (cocc.transpose() * h * cocc).cwiseProduct(s);
      const Eigen::MatrixXd de = (cvir.transpose() * e * cvir).cwiseProduct(s);
      hole += 0.5 * left.factor * (dh.rowwise().sum() + dh.colwise().sum().transpose());
      electron += 0.5 * left.factor * (de.rowwise().sum() + de.colwise().sum().transpose());
    }
  }
  return {std::move(hole), std::move(electron)};
}

}  // namespace

HoleElectronComposition hole_electron_mulliken(const Wavefunction& wfn, const ExcitationData& excitations,
                                               int state_index) {
  const auto [hole, electron] = basis_hole_electron(wfn, excitations, state_index);
  const BasisLayout layout = basis_layout(wfn);
  HoleElectronComposition out{atomic_sums(hole, layout), atomic_sums(electron, layout), 0, 0};
  out.hole_sum = out.atom_hole.sum();
  out.electron_sum = out.atom_electron.sum();
  out.atom_hole /= out.hole_sum;
  out.atom_electron /= out.electron_sum;
  return out;
}

HoleElectronContributions hole_electron_basis(const Wavefunction& wfn, const ExcitationData& excitations,
                                              int state_index, double threshold_percent) {
  auto [hole, electron] = basis_hole_electron(wfn, excitations, state_index);
  const BasisLayout layout = basis_layout(wfn);
  const std::vector<int> types = detail::bastypes(*wfn.basis);
  HoleElectronContributions out;
  out.hole_sum = hole.sum();
  out.electron_sum = electron.sum();
  out.hole = hole / out.hole_sum;
  out.electron = electron / out.electron_sum;
  using detail::fmt_F, detail::fmt_I;
  std::ostringstream rep;
  rep << " Sum of hole contributions:    " << fmt_F(out.hole_sum, 10, 6)
      << "\n Sum of electron contributions:" << fmt_F(out.electron_sum, 10, 6)
      << "\n\n  Basis  Type    Atom    Shell     Hole      Electron     Overlap      Diff.\n";
  double sum_hole = 0, sum_electron = 0;
  for (Eigen::Index i = 0; i < out.hole.size(); ++i) {
    const double h = out.hole[i] * 100, e = out.electron[i] * 100;
    if (std::abs(h) <= threshold_percent && std::abs(e) <= threshold_percent)
      continue;
    const auto k = static_cast<std::size_t>(i);
    const int atom = layout.basis_atom[k];
    std::string symbol = wfn.atoms[static_cast<std::size_t>(atom)].symbol;
    symbol.resize(2, ' ');
    rep << fmt_I(i + 1, 6) << "    " << detail::type_name(types[k]) << fmt_I(atom + 1, 5) << "(" << symbol << ")"
        << fmt_I(layout.basis_shell[k] + 1, 5) << fmt_F(h, 10, 2) << " %" << fmt_F(e, 10, 2) << " %"
        << fmt_F(h > 0 && e > 0 ? std::sqrt(h * e) : 0.0, 10, 2) << " %" << fmt_F(e - h, 10, 2) << " %\n";
    sum_hole += h;
    sum_electron += e;
  }
  // The original prints hole - electron here, opposite to the Diff. column.
  rep << " Sum of above printed terms: " << fmt_F(sum_hole, 10, 2) << " %" << fmt_F(sum_electron, 10, 2) << " %"
      << std::string(12, ' ') << fmt_F(sum_electron - sum_hole, 10, 2) << " %\n";
  out.report = rep.str();
  return out;
}

HoleElectronContributions hole_electron_orbitals(const Wavefunction& wfn, const ExcitationData& excitations,
                                                 int state_index, double threshold_percent) {
  const auto& state = state_at(excitations, state_index);
  const auto blocks = detail::excitation_spin_blocks(wfn);
  HoleElectronContributions out;
  out.hole = Eigen::VectorXd::Zero(wfn.nmo());
  out.electron = Eigen::VectorXd::Zero(wfn.nmo());
  for (const auto& t : state.transitions) {
    const auto pair = detail::checked_excitation_blocks(t, blocks);
    const auto& left = blocks[static_cast<std::size_t>(pair.left)];
    const auto& right = blocks[static_cast<std::size_t>(pair.right)];
    const double w =
        (t.direction == ExcitationDirection::Forward ? 1 : -1) * left.factor * t.coefficient * t.coefficient;
    out.hole[global_orbital(left, t.left) - 1] += w;
    out.electron[global_orbital(right, t.right) - 1] += w;
  }
  out.hole_sum = out.hole.sum();
  out.electron_sum = out.electron.sum();
  using detail::fmt_F;
  std::ostringstream rep;
  const bool unrestricted = wfn.kind == WfnKind::UnrestrictedSD || wfn.kind == WfnKind::UnrestrictedMC;
  for (int k = 0; k < wfn.nmo(); ++k) {
    if (out.hole[k] < threshold_percent / 100 && out.electron[k] < threshold_percent / 100)
      continue;
    const int local = unrestricted && k >= wfn.basis->nbasis() ? k - wfn.basis->nbasis() + 1 : k + 1;
    const std::string suffix = unrestricted ? (k < wfn.basis->nbasis() ? "A" : "B") : "";
    rep << " MO" << detail::fmt_I(local, 5) << suffix << ", Occ:" << fmt_F(wfn.occ[static_cast<std::size_t>(k)], 10, 5)
        << "    Hole:" << fmt_F(out.hole[k] * 100, 9, 3) << " %    Electron:" << fmt_F(out.electron[k] * 100, 9, 3)
        << " %\n";
  }
  rep << " Sum of hole:" << fmt_F(out.hole_sum * 100, 9, 3)
      << " %    Sum of electron:" << fmt_F(out.electron_sum * 100, 9, 3) << " %\n";
  out.report = rep.str();
  return out;
}

HoleElectronComposition hole_electron_hirshfeld(const Wavefunction& wfn, const ExcitationData& excitations,
                                                int state_index, int nthreads) {
  const auto& state = state_at(excitations, state_index);
  const std::size_t n = static_cast<std::size_t>(wfn.natoms());
  constexpr double kCrossThreshold = 0.01;
  HoleElectronComposition out{Eigen::VectorXd::Zero(wfn.natoms()), Eigen::VectorXd::Zero(wfn.natoms()), 0, 0};
  std::vector<Vec3> points;
  std::vector<double> density;  // free-atom densities, atom index fastest
  const auto evaluate = [&](const auto& densities_at) {
    density.assign(points.size() * n, 0.0);
#pragma omp parallel for schedule(dynamic, 64) num_threads(nthreads)
    for (std::size_t q = 0; q < points.size(); ++q)
      densities_at(points[q], density.data() + q * n);
    return detail::hole_electron_values(wfn, state, points, kCrossThreshold, false, nthreads);
  };
  const auto accumulate = [&](std::size_t atom, std::size_t q, double weight, const detail::HoleElectronValues& v) {
    const double* d = density.data() + q * n;
    double promolecule = 0;
    for (std::size_t j = 0; j < n; ++j)
      promolecule += d[j];
    if (promolecule <= 0)
      return;
    const auto i = static_cast<Eigen::Index>(q), a = static_cast<Eigen::Index>(atom);
    out.atom_hole[a] += weight * d[atom] / promolecule * (v.hole_local[i] + v.hole_cross[i]);
    out.atom_electron[a] += weight * d[atom] / promolecule * (v.electron_local[i] + v.electron_cross[i]);
  };
  if (wfn.cell.dims > 0) {
    const GridSpec g = grid_pbc(wfn, 4, 0.35);
    for (int k = 0; k < g.nz; ++k)
      for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
          points.push_back(g.point(i, j, k));
    const auto v = evaluate([&](const Vec3& p, double* d) {
      std::vector<double> rho;
      detail::evengrid_atmrho(wfn, p, rho);
      std::copy(rho.begin(), rho.end(), d);
    });
    const double dvol = detail::evengrid_dvol(g);
    for (std::size_t q = 0; q < points.size(); ++q)
      for (std::size_t a = 0; a < n; ++a)
        accumulate(a, q, dvol, v);
  } else {
    const CentreGrid grid = centre_grid();
    const std::size_t first = static_cast<std::size_t>(grid.iradcut) * static_cast<std::size_t>(grid.sphpot);
    for (std::size_t a = 0; a < n; ++a) {
      const Vec3& c = wfn.atoms[a].xyz_bohr;
      points.clear();
      for (std::size_t q = first; q < grid.pts.size(); ++q)
        points.push_back({grid.pts[q][0] + c[0], grid.pts[q][1] + c[1], grid.pts[q][2] + c[2]});
      const auto v = evaluate([&](const Vec3& p, double* d) {
        double grad[3];
        for (std::size_t j = 0; j < n; ++j)
          detail::promol_atom(wfn, static_cast<int>(j), p, 1, d[j], grad);
      });
      for (std::size_t q = 0; q < points.size(); ++q)
        accumulate(a, q, grid.w[first + q], v);
    }
  }
  out.hole_sum = out.atom_hole.sum();
  out.electron_sum = out.atom_electron.sum();
  out.atom_hole /= out.hole_sum;
  out.atom_electron /= out.electron_sum;
  return out;
}

HoleElectronAtoms hole_electron_atoms(const Wavefunction& wfn, const HoleElectronComposition& composition,
                                      const std::vector<std::vector<int>>& fragments) {
  using detail::fmt_F, detail::fmt_I;
  const auto with_overlap = [](Eigen::MatrixXd& m) {
    for (Eigen::Index i = 0; i < m.rows(); ++i)
      m(i, 2) = m(i, 0) > 0 && m(i, 1) > 0 ? std::sqrt(m(i, 0) * m(i, 1)) : 0.0;
  };
  const auto row = [](const Eigen::MatrixXd& m, Eigen::Index i) {
    return "  Hole:" + fmt_F(m(i, 0) * 100, 6, 2) + " %  Electron:" + fmt_F(m(i, 1) * 100, 6, 2) +
           " %  Overlap:" + fmt_F(m(i, 2) * 100, 6, 2) + " %  Diff.:" + fmt_F((m(i, 1) - m(i, 0)) * 100, 7, 2) + " %\n";
  };
  const auto line = [](const Eigen::MatrixXd& m, Eigen::Index i) {
    return fmt_I(i + 1, 5) + fmt_F(m(i, 0) * 100, 10, 3) + fmt_F(m(i, 1) * 100, 10, 3) + fmt_F(m(i, 2) * 100, 10, 3) +
           "\n";
  };
  HoleElectronAtoms out;
  out.atoms.setZero(wfn.natoms(), 3);
  out.atoms.col(0) = composition.atom_hole;
  out.atoms.col(1) = composition.atom_electron;
  with_overlap(out.atoms);
  out.report = " Sum of hole:" + fmt_F(composition.hole_sum, 10, 7) +
               "   Sum of electron:" + fmt_F(composition.electron_sum, 10, 7) +
               "\n Contribution of each atom to hole and electron:\n";
  double hole = 0, electron = 0;
  for (Eigen::Index i = 0; i < out.atoms.rows(); ++i) {
    std::string symbol = wfn.atoms[static_cast<std::size_t>(i)].symbol;
    symbol.resize(2, ' ');
    out.report += fmt_I(i + 1, 5) + "(" + symbol + ")" + row(out.atoms, i);
    out.atom_text += line(out.atoms, i);
    if (wfn.atoms[static_cast<std::size_t>(i)].Z == 1)
      continue;
    out.heavy_atom_text += line(out.atoms, i);
    hole += out.atoms(i, 0) * 100;
    electron += out.atoms(i, 1) * 100;
  }
  out.report +=
      " Sum over non-hydrogen atoms: hole" + fmt_F(hole, 7, 2) + " %, electron" + fmt_F(electron, 7, 2) + " %\n";
  if (fragments.empty())
    return out;
  out.fragments.setZero(static_cast<Eigen::Index>(fragments.size()), 3);
  for (std::size_t f = 0; f < fragments.size(); ++f)
    for (int a : fragments[f]) {
      if (a < 1 || a > wfn.natoms())
        throw std::invalid_argument("fragment atom index out of range");
      out.fragments.row(static_cast<Eigen::Index>(f)).head(2) += out.atoms.row(a - 1).head(2);
    }
  with_overlap(out.fragments);
  out.report += " Contribution of each fragment to hole and electron:\n";
  for (Eigen::Index f = 0; f < out.fragments.rows(); ++f) {
    out.report += " #" + fmt_I(f + 1, 3) + " " + row(out.fragments, f);
    out.fragment_text += line(out.fragments, f);
  }
  return out;
}

IfctResult interfragment_charge_transfer(const Wavefunction& wfn, const ExcitationData& excitations, int state_index,
                                         const std::vector<std::vector<int>>& fragments) {
  if (fragments.empty())
    throw std::invalid_argument("at least one fragment is required");
  for (const auto& f : fragments) {
    if (f.empty())
      throw std::invalid_argument("empty fragment");
    for (int a : f)
      if (a < 1 || a > wfn.natoms())
        throw std::invalid_argument("fragment atom index out of range");
  }
  const auto comp = hole_electron_mulliken(wfn, excitations, state_index);
  IfctResult out;
  out.fragments = fragments;
  out.fragment_hole = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(fragments.size()));
  out.fragment_electron = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(fragments.size()));
  for (std::size_t i = 0; i < fragments.size(); ++i) {
    for (int a : fragments[i]) {
      out.fragment_hole[static_cast<Eigen::Index>(i)] += comp.atom_hole[a - 1];
      out.fragment_electron[static_cast<Eigen::Index>(i)] += comp.atom_electron[a - 1];
    }
  }
  for (Eigen::Index i = 0; i < out.fragment_hole.size(); ++i) {
    if (out.fragment_hole[i] < 0.0)
      out.fragment_hole[i] = 0.0;
    if (out.fragment_electron[i] < 0.0)
      out.fragment_electron[i] = 0.0;
  }
  const Eigen::Index nf = out.fragment_hole.size();
  out.ct_matrix = out.fragment_hole * out.fragment_electron.transpose();
  out.population_variation = out.ct_matrix.colwise().sum() - out.ct_matrix.rowwise().sum();
  for (Eigen::Index i = 0; i < nf; ++i) {
    out.intrinsic_le += out.ct_matrix(i, i);
    for (Eigen::Index j = 0; j < nf; ++j)
      if (i != j)
        out.intrinsic_ct += out.ct_matrix(i, j);
  }
  if (nf == 2) {
    out.apparent_ct = std::abs(out.population_variation[0]);
    out.apparent_le = 1.0 - *out.apparent_ct;
  }
  out.atom_ct_matrix = comp.atom_hole * comp.atom_electron.transpose();
  for (Eigen::Index i = 0; i < out.atom_ct_matrix.rows(); ++i)
    for (Eigen::Index j = 0; j < out.atom_ct_matrix.cols(); ++j)
      if (out.atom_ct_matrix(i, j) < 0.0)
        out.atom_ct_matrix(i, j) = 0.0;
  std::ostringstream report;
  report << "Contribution of each fragment to hole and electron:\n";
  for (Eigen::Index i = 0; i < nf; ++i) {
    report << " " << (i + 1) << "  Hole:" << detail::fmt_F(out.fragment_hole[i] * 100.0, 7, 2)
           << " %     Electron:" << detail::fmt_F(out.fragment_electron[i] * 100.0, 7, 2) << " %\n";
  }
  report << "\n Variation of population number of each fragment:\n";
  for (Eigen::Index i = 0; i < nf; ++i)
    report << " " << (i + 1) << ": " << detail::fmt_F(out.population_variation[i], 10, 5) << "\n";
  report << "\n Intrafragment electron redistribution:\n";
  for (Eigen::Index i = 0; i < nf; ++i)
    report << " " << (i + 1) << ": " << detail::fmt_F(out.ct_matrix(i, i), 10, 5) << "\n";
  report << "\n Intrinsic charge transfer percentage, CT(%): " << detail::fmt_F(out.intrinsic_ct * 100.0, 10, 3)
         << " %\n";
  report << " Intrinsic local excitation percentage, LE(%): " << detail::fmt_F(out.intrinsic_le * 100.0, 10, 3)
         << " %\n";
  if (out.apparent_ct) {
    report << " Apparent charge transfer percentage, CT(%):  " << detail::fmt_F(*out.apparent_ct * 100.0, 10, 3)
           << " %\n";
    report << " Apparent local excitation percentage, LE(%): " << detail::fmt_F(*out.apparent_le * 100.0, 10, 3)
           << " %\n";
  }
  out.report = report.str();
  return out;
}

CtsResult charge_transfer_spectrum(const Wavefunction& wfn, const ExcitationData& excitations,
                                   const std::vector<std::vector<int>>& fragments) {
  if (fragments.size() < 2)
    throw std::invalid_argument("charge-transfer spectrum requires at least two fragments");
  CtsResult out;
  out.states.reserve(excitations.states.size());
  for (std::size_t i = 0; i < excitations.states.size(); ++i)
    out.states.push_back(interfragment_charge_transfer(wfn, excitations, static_cast<int>(i) + 1, fragments));

  std::ostringstream data;
  data << "state ";
  for (std::size_t i = 0; i < fragments.size(); ++i)
    data << " hole(" << (i + 1) << ") ele(" << (i + 1) << ") ";
  for (std::size_t i = 0; i < fragments.size(); ++i)
    data << " redis(" << (i + 1) << ")";
  for (std::size_t i = 0; i < fragments.size(); ++i)
    for (std::size_t j = i + 1; j < fragments.size(); ++j)
      data << "  " << (i + 1) << "->" << (j + 1) << "   " << (i + 1) << "<-" << (j + 1) << " ";
  data << "\n";
  for (std::size_t i = 0; i < out.states.size(); ++i) {
    const auto& st = out.states[i];
    data << detail::fmt_I(static_cast<long long>(i + 1), 4) << " ";
    for (Eigen::Index j = 0; j < st.fragment_hole.size(); ++j)
      data << detail::fmt_F(st.fragment_hole[j], 8, 4) << detail::fmt_F(st.fragment_electron[j], 8, 4);
    for (Eigen::Index j = 0; j < st.fragment_hole.size(); ++j)
      data << detail::fmt_F(st.ct_matrix(j, j), 9, 4);
    data << " ";
    for (Eigen::Index j = 0; j < st.fragment_hole.size(); ++j)
      for (Eigen::Index k = j + 1; k < st.fragment_hole.size(); ++k)
        data << detail::fmt_F(st.ct_matrix(j, k), 7, 4) << detail::fmt_F(st.ct_matrix(k, j), 7, 4);
    data << "\n";
  }
  out.ifct_data = data.str();

  std::ostringstream major;
  major << " Contribution of IFCT terms larger than 5% are shown below\n\nstate    f     nm\n";
  for (std::size_t i = 0; i < out.states.size(); ++i) {
    const auto& st = out.states[i];
    const auto& ex = excitations.states[i];
    major << detail::fmt_I(static_cast<long long>(i + 1), 4) << " " << detail::fmt_F(ex.oscillator_strength, 7, 4)
          << detail::fmt_F(ex.wavelength_nm, 7, 1) << ":";
    for (Eigen::Index j = 0; j < st.fragment_hole.size(); ++j) {
      const double v = st.ct_matrix(j, j);
      if (v > 0.05)
        major << "  Redis(" << (j + 1) << ")" << detail::fmt_F(v * 100.0, 5, 1) << " %";
    }
    for (Eigen::Index j = 0; j < st.fragment_hole.size(); ++j)
      for (Eigen::Index k = j + 1; k < st.fragment_hole.size(); ++k) {
        const double fwd = st.ct_matrix(j, k), rev = st.ct_matrix(k, j);
        if (fwd > 0.05)
          major << "  " << (j + 1) << "->" << (k + 1) << detail::fmt_F(fwd * 100.0, 5, 1) << " %";
        if (rev > 0.05)
          major << "  " << (j + 1) << "<-" << (k + 1) << detail::fmt_F(rev * 100.0, 5, 1) << " %";
      }
    major << "\n";
  }
  out.ifct_major = major.str();

  std::ostringstream list;
  list << "\"CT_multiple/total_spectrum.txt\" UV-Vis\n";
  for (std::size_t i = 0; i < fragments.size(); ++i)
    list << "\"CT_multiple/Redis_" << (i + 1) << ".txt\" Redistribution " << (i + 1) << "\n";
  for (std::size_t i = 0; i < fragments.size(); ++i)
    for (std::size_t j = i + 1; j < fragments.size(); ++j) {
      list << "\"CT_multiple/ET_" << (i + 1) << "to" << (j + 1) << ".txt\" Electron transfer " << (i + 1) << "->"
           << (j + 1) << "\n";
      list << "\"CT_multiple/ET_" << (j + 1) << "to" << (i + 1) << ".txt\" Electron transfer " << (i + 1) << "<-"
           << (j + 1) << "\n";
    }
  out.files["CT_multiple/CT_multiple.txt"] = list.str();

  std::ostringstream total;
  total << excitations.states.size() << " 1\n";
  for (const auto& ex : excitations.states)
    total << detail::fmt_F(ex.energy_ev, 10, 5) << detail::fmt_F(ex.oscillator_strength, 10, 5) << "\n";
  out.files["CT_multiple/total_spectrum.txt"] = total.str();
  for (std::size_t i = 0; i < fragments.size(); ++i) {
    std::ostringstream redis;
    redis << excitations.states.size() << " 1\n";
    for (std::size_t j = 0; j < excitations.states.size(); ++j)
      redis << detail::fmt_F(excitations.states[j].energy_ev, 10, 5)
            << detail::fmt_F(excitations.states[j].oscillator_strength *
                                 out.states[j].ct_matrix(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(i)),
                             10, 5)
            << "\n";
    out.files["CT_multiple/Redis_" + std::to_string(i + 1) + ".txt"] = redis.str();
  }
  for (std::size_t i = 0; i < fragments.size(); ++i)
    for (std::size_t j = i + 1; j < fragments.size(); ++j) {
      std::ostringstream fwd, rev;
      fwd << excitations.states.size() << " 1\n";
      rev << excitations.states.size() << " 1\n";
      for (std::size_t k = 0; k < excitations.states.size(); ++k) {
        const auto& st = out.states[k];
        fwd << detail::fmt_F(excitations.states[k].energy_ev, 10, 5)
            << detail::fmt_F(excitations.states[k].oscillator_strength *
                                 st.ct_matrix(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)),
                             10, 5)
            << "\n";
        rev << detail::fmt_F(excitations.states[k].energy_ev, 10, 5)
            << detail::fmt_F(excitations.states[k].oscillator_strength *
                                 st.ct_matrix(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i)),
                             10, 5)
            << "\n";
      }
      out.files["CT_multiple/ET_" + std::to_string(i + 1) + "to" + std::to_string(j + 1) + ".txt"] = fwd.str();
      out.files["CT_multiple/ET_" + std::to_string(j + 1) + "to" + std::to_string(i + 1) + ".txt"] = rev.str();
    }
  out.report =
      "Charge-transfer spectrum data generated for " + std::to_string(excitations.states.size()) + " excited states.\n";
  return out;
}

}  // namespace openmtf
