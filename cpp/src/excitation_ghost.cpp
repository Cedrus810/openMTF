// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>

#include "excitation_analysis_internal.hpp"
#include "fortran_fmt.hpp"
#include "fuzzy_evengrid.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "orbeval.hpp"

namespace openmtf {
namespace {

const ExcitationState& state_at(const ExcitationData& data, int state_index) {
  if (state_index < 1 || state_index > static_cast<int>(data.states.size()))
    throw std::invalid_argument("excited-state index out of range");
  return data.states.at(static_cast<std::size_t>(state_index - 1));
}

struct PairCoefficients {
  Eigen::MatrixXd forward, backward, forward_cross, backward_cross;
  Eigen::VectorXd hole_local_weight, electron_local_weight;
  Eigen::VectorXd hole_cross_forward, hole_cross_backward;
  Eigen::VectorXd electron_cross_forward, electron_cross_backward;
};

PairCoefficients coefficient_matrices(const ExcitationState& state, const detail::ExcitationSpinBlock& left,
                                      const detail::ExcitationSpinBlock& right,
                                      const std::vector<detail::ExcitationSpinBlock>& blocks, double cross_threshold) {
  PairCoefficients c;
  c.forward = Eigen::MatrixXd::Zero(left.nocc, right.nvir);
  c.backward = Eigen::MatrixXd::Zero(left.nocc, right.nvir);
  c.forward_cross = Eigen::MatrixXd::Zero(left.nocc, right.nvir);
  c.backward_cross = Eigen::MatrixXd::Zero(left.nocc, right.nvir);
  c.hole_local_weight = Eigen::VectorXd::Zero(left.nocc);
  c.electron_local_weight = Eigen::VectorXd::Zero(right.nvir);
  c.hole_cross_forward = Eigen::VectorXd::Zero(left.nocc);
  c.hole_cross_backward = Eigen::VectorXd::Zero(left.nocc);
  c.electron_cross_forward = Eigen::VectorXd::Zero(right.nvir);
  c.electron_cross_backward = Eigen::VectorXd::Zero(right.nvir);
  for (const auto& t : state.transitions) {
    const auto pair = detail::checked_excitation_blocks(t, blocks);
    if (blocks[static_cast<std::size_t>(pair.left)].spin != left.spin ||
        blocks[static_cast<std::size_t>(pair.right)].spin != right.spin)
      continue;
    const int i = t.left - 1, j = t.right - right.vir_off - 1;
    const double w = t.coefficient * t.coefficient;
    if (t.direction == ExcitationDirection::Forward) {
      c.forward(i, j) += t.coefficient;
      c.hole_local_weight[i] += w;
      c.electron_local_weight[j] += w;
      if (std::abs(t.coefficient) >= cross_threshold) {
        c.forward_cross(i, j) += t.coefficient;
        c.hole_cross_forward[i] += w;
        c.electron_cross_forward[j] += w;
      }
    } else {
      c.backward(i, j) += t.coefficient;
      c.hole_local_weight[i] -= w;
      c.electron_local_weight[j] -= w;
      if (std::abs(t.coefficient) >= cross_threshold) {
        c.backward_cross(i, j) += t.coefficient;
        c.hole_cross_backward[i] += w;
        c.electron_cross_backward[j] += w;
      }
    }
  }
  c.hole_cross_forward = c.forward_cross.cwiseAbs2().rowwise().sum();
  c.hole_cross_backward = c.backward_cross.cwiseAbs2().rowwise().sum();
  c.electron_cross_forward = c.forward_cross.cwiseAbs2().colwise().sum().transpose();
  c.electron_cross_backward = c.backward_cross.cwiseAbs2().colwise().sum().transpose();
  return c;
}

/// 18 -> 1 -> 18: sum of Cele(p) Chole(q) / |p - q| over pairs of different grid points, Cele below 1E-6 skipped.
/// Chole is a product of one-dimensional Gaussians, so its potential is contracted one axis after another instead of
/// summing over all pairs.
double coulomb_attraction(const GridSpec& grid, const Eigen::VectorXd& cele, const Eigen::VectorXd& chole) {
  const Eigen::Index nx = grid.nx, ny = grid.ny, nz = grid.nz, nxy = nx * ny;
  Eigen::Index top = 0;
  const double peak = chole.maxCoeff(&top);
  const Eigen::Index ix = top % nx, iy = top / nx % ny, iz = top / nxy;
  Eigen::VectorXd fx(nx), fy(ny), fz(nz);  // chole(i,j,k) = peak * fx(i) * fy(j) * fz(k)
  for (Eigen::Index i = 0; i < nx; ++i)
    fx[i] = chole[i + nx * (iy + ny * iz)] / peak;
  for (Eigen::Index j = 0; j < ny; ++j)
    fy[j] = chole[ix + nx * (j + ny * iz)] / peak;
  for (Eigen::Index k = 0; k < nz; ++k)
    fz[k] = chole[ix + nx * (iy + ny * k)] / peak;
  const auto toeplitz = [](const Eigen::VectorXd& f) {
    Eigen::MatrixXd folded = Eigen::MatrixXd::Zero(f.size(), f.size());  // (p, d): weight of the distance d from p
    for (Eigen::Index p = 0; p < f.size(); ++p)
      for (Eigen::Index i = 0; i < f.size(); ++i)
        folded(p, std::abs(i - p)) += f[i];
    return folded;
  };
  Eigen::MatrixXd v(nx, ny * nz);
  for (Eigen::Index k = 0; k < nz; ++k)
    for (Eigen::Index j = 0; j < ny; ++j)
      for (Eigen::Index i = 0; i < nx; ++i) {
        const double x = static_cast<double>(i) * grid.dx, y = static_cast<double>(j) * grid.dy,
                     z = static_cast<double>(k) * grid.dz;
        v(i, j + ny * k) = i + j + k ? 1.0 / std::sqrt(x * x + y * y + z * z) : 0.0;
      }
  v = (toeplitz(fx) * v).eval();
  const Eigen::MatrixXd wy = toeplitz(fy), wz = toeplitz(fz);
  for (Eigen::Index k = 0; k < nz; ++k)
    v.middleCols(ny * k, ny) = (v.middleCols(ny * k, ny) * wy.transpose()).eval();
  const Eigen::MatrixXd potential = Eigen::Map<const Eigen::MatrixXd>(v.data(), nxy, nz) * wz.transpose();
  double sum = 0;
  for (Eigen::Index q = 0; q < cele.size(); ++q)
    if (cele[q] >= 1e-6)
      sum += cele[q] * potential.data()[q];
  return sum * peak;
}

}  // namespace

namespace detail {

HoleElectronValues hole_electron_values(const Wavefunction& wfn, const ExcitationState& state,
                                        std::span<const Vec3> points, double cross_threshold, bool magnetic,
                                        int nthreads) {
  const auto blocks = excitation_spin_blocks(wfn);
  const Eigen::Index np = static_cast<Eigen::Index>(points.size());
  HoleElectronValues out;
  for (Eigen::VectorXd* v :
       {&out.hole_local, &out.hole_cross, &out.electron_local, &out.electron_cross, &out.transition})
    *v = Eigen::VectorXd::Zero(np);
  if (magnetic)
    out.magnetic = Eigen::MatrixXd::Zero(np, 3);
  std::vector<PairCoefficients> coefficients;
  for (const auto& left : blocks)
    for (const auto& right : blocks)
      coefficients.push_back(coefficient_matrices(state, left, right, blocks, cross_threshold));
  std::vector<int> orbitals;
  for (int i = 0; i < wfn.nmo(); ++i)
    orbitals.push_back(i);
  constexpr Eigen::Index chunk_size = 512;
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
  for (Eigen::Index first = 0; first < np; first += chunk_size) {
    const Eigen::Index count = std::min(chunk_size, np - first);
    const auto chunk = points.subspan(static_cast<std::size_t>(first), static_cast<std::size_t>(count));
    const EvalOptions opt;  // one thread: the chunks are shared out
    const Eigen::MatrixXd phi = orbital_values(wfn, chunk, orbitals, opt);
    for (std::size_t il = 0; il < blocks.size(); ++il) {
      for (std::size_t ir = 0; ir < blocks.size(); ++ir) {
        const auto& left = blocks[il];
        const auto& right = blocks[ir];
        const auto& c = coefficients[il * blocks.size() + ir];
        const auto occ = phi.middleCols(left.offset, left.nocc);
        const auto vir = phi.middleCols(right.offset + right.vir_off, right.nvir);
        const Eigen::MatrixXd occ2 = occ.cwiseAbs2(), vir2 = vir.cwiseAbs2();
        const auto square = [](const Eigen::MatrixXd& m) -> Eigen::VectorXd { return m.cwiseAbs2().rowwise().sum(); };
        out.hole_local.segment(first, count) += left.factor * (occ2 * c.hole_local_weight);
        out.electron_local.segment(first, count) += left.factor * (vir2 * c.electron_local_weight);
        out.hole_cross.segment(first, count) +=
            left.factor * (square(occ * c.forward_cross) - occ2 * c.hole_cross_forward -
                           square(occ * c.backward_cross) + occ2 * c.hole_cross_backward);
        out.electron_cross.segment(first, count) +=
            left.factor * (square(vir * c.forward_cross.transpose()) - vir2 * c.electron_cross_forward -
                           square(vir * c.backward_cross.transpose()) + vir2 * c.electron_cross_backward);
        if (il == ir) {
          const Eigen::MatrixXd total = c.forward + c.backward;
          out.transition.segment(first, count) += left.factor * (occ * total).cwiseProduct(vir).rowwise().sum();
        }
        if (magnetic && il == ir) {
          // sum over i -> a of c phi_i (r x grad phi_a), de-excitations with a minus sign
          const Eigen::MatrixXd amplitude = occ * (c.forward - c.backward);
          const Eigen::MatrixXd weight = amplitude * wfn.gtf.coef.middleRows(left.offset + left.vir_off, left.nvir);
          Eigen::MatrixXd g;
          for (Eigen::Index q = 0; q < count; ++q) {
            const Vec3& p = chunk[static_cast<std::size_t>(q)];
            gtf_block(wfn, p, 1, opt.expcutoff, g);
            const Eigen::RowVector3d d = weight.row(q) * g.middleCols(1, 3);
            out.magnetic(first + q, 0) += left.factor * (p[1] * d[2] - p[2] * d[1]);
            out.magnetic(first + q, 1) += left.factor * (p[2] * d[0] - p[0] * d[2]);
            out.magnetic(first + q, 2) += left.factor * (p[0] * d[1] - p[1] * d[0]);
          }
        }
      }
    }
  }
  return out;
}

}  // namespace detail

HoleElectronResult hole_electron_analysis(const Wavefunction& wfn, const ExcitationData& excitations, int state_index,
                                          const HoleElectronOptions& options) {
  const auto& state = state_at(excitations, state_index);
  if (options.cross_threshold < 0.0)
    throw std::invalid_argument("cross threshold must be non-negative");
  const auto blocks = detail::excitation_spin_blocks(wfn);
  const bool periodic = wfn.cell.dims > 0;
  if (periodic && options.coulomb)
    throw std::invalid_argument("the hole-electron Coulomb energy is not available for periodic systems");
  const GridSpec grid =
      periodic ? grid_pbc(wfn, options.grid_quality) : grid_quality(wfn, options.grid_quality, options.aug3d);
  if (periodic)
    wfn.pbc_neigh = true;
  const Eigen::Index np = static_cast<Eigen::Index>(grid.size());
  std::vector<Vec3> points(grid.size());
  for (std::size_t q = 0; q < points.size(); ++q) {
    const std::size_t nx = static_cast<std::size_t>(grid.nx), ny = static_cast<std::size_t>(grid.ny);
    points[q] = grid.point(static_cast<int>(q % nx), static_cast<int>(q / nx % ny), static_cast<int>(q / (nx * ny)));
  }
  detail::HoleElectronValues values =
      detail::hole_electron_values(wfn, state, points, options.cross_threshold, options.magnetic, options.nthreads);
  HoleElectronResult out;
  out.grid = grid;
  out.hole = (values.hole_local + values.hole_cross).cwiseMax(0.0);
  out.electron = (values.electron_local + values.electron_cross).cwiseMax(0.0);
  out.hole_cross = std::move(values.hole_cross);
  out.electron_cross = std::move(values.electron_cross);
  out.hole_local = std::move(values.hole_local);
  out.electron_local = std::move(values.electron_local);
  out.transition_density = std::move(values.transition);
  out.magnetic_density = std::move(values.magnetic);
  out.sm = out.hole.cwiseMin(out.electron);
  out.sr = out.hole.cwiseProduct(out.electron).cwiseSqrt();

  const double dvol = grid.vectors ? detail::evengrid_dvol(grid) : std::abs(grid.dx * grid.dy * grid.dz);
  out.hole_integral = out.hole.sum() * dvol;
  out.electron_integral = out.electron.sum() * dvol;
  out.transition_integral = out.transition_density.sum() * dvol;
  out.sm_index = out.sm.sum() * dvol;
  out.sr_index = out.sr.sum() * dvol;
  if (options.magnetic)
    for (int c = 0; c < 3; ++c)
      out.transition_magnetic_dipole[static_cast<std::size_t>(c)] = out.magnetic_density.col(c).sum() * dvol;
  if (out.hole_integral == 0.0 || out.electron_integral == 0.0)
    throw std::invalid_argument("hole or electron distribution has zero integral");
  Vec3 hole_centroid{}, electron_centroid{}, hole_second{}, electron_second{};
  for (Eigen::Index q = 0; q < np; ++q) {
    const Vec3& p = points[static_cast<std::size_t>(q)];
    for (int c = 0; c < 3; ++c) {
      hole_centroid[static_cast<std::size_t>(c)] += out.hole[q] * p[static_cast<std::size_t>(c)];
      electron_centroid[static_cast<std::size_t>(c)] += out.electron[q] * p[static_cast<std::size_t>(c)];
      out.transition_dipole[static_cast<std::size_t>(c)] -= p[static_cast<std::size_t>(c)] * out.transition_density[q];
    }
  }
  for (int c = 0; c < 3; ++c) {
    hole_centroid[static_cast<std::size_t>(c)] *= dvol / out.hole_integral;
    electron_centroid[static_cast<std::size_t>(c)] *= dvol / out.electron_integral;
    out.transition_dipole[static_cast<std::size_t>(c)] *= dvol;
  }
  out.hole_centroid_bohr = hole_centroid;
  out.electron_centroid_bohr = electron_centroid;
  for (int c = 0; c < 3; ++c)
    out.distance_bohr +=
        std::pow(electron_centroid[static_cast<std::size_t>(c)] - hole_centroid[static_cast<std::size_t>(c)], 2);
  out.distance_bohr = std::sqrt(out.distance_bohr);
  out.distance_angstrom = out.distance_bohr * kBohrToAngstrom;
  const double avg = (out.electron_integral + out.hole_integral) / 2.0;
  for (int c = 0; c < 3; ++c) {
    out.dipole_variation[static_cast<std::size_t>(c)] =
        -(electron_centroid[static_cast<std::size_t>(c)] - hole_centroid[static_cast<std::size_t>(c)]) * avg;
    out.dipole_variation_norm +=
        out.dipole_variation[static_cast<std::size_t>(c)] * out.dipole_variation[static_cast<std::size_t>(c)];
  }
  out.dipole_variation_norm = std::sqrt(out.dipole_variation_norm);

  for (Eigen::Index q = 0; q < np; ++q) {
    const Vec3& p = points[static_cast<std::size_t>(q)];
    for (int c = 0; c < 3; ++c) {
      const double dh = p[static_cast<std::size_t>(c)] - hole_centroid[static_cast<std::size_t>(c)];
      const double de = p[static_cast<std::size_t>(c)] - electron_centroid[static_cast<std::size_t>(c)];
      hole_second[static_cast<std::size_t>(c)] += out.hole[q] * dh * dh;
      electron_second[static_cast<std::size_t>(c)] += out.electron[q] * de * de;
    }
  }
  for (int c = 0; c < 3; ++c) {
    out.hole_rmsd_bohr[static_cast<std::size_t>(c)] =
        std::sqrt(hole_second[static_cast<std::size_t>(c)] * dvol / out.hole_integral);
    out.electron_rmsd_bohr[static_cast<std::size_t>(c)] =
        std::sqrt(electron_second[static_cast<std::size_t>(c)] * dvol / out.electron_integral);
    out.hole_rmsd_norm +=
        out.hole_rmsd_bohr[static_cast<std::size_t>(c)] * out.hole_rmsd_bohr[static_cast<std::size_t>(c)];
    out.electron_rmsd_norm +=
        out.electron_rmsd_bohr[static_cast<std::size_t>(c)] * out.electron_rmsd_bohr[static_cast<std::size_t>(c)];
    out.delta_sigma_bohr[static_cast<std::size_t>(c)] =
        out.electron_rmsd_bohr[static_cast<std::size_t>(c)] - out.hole_rmsd_bohr[static_cast<std::size_t>(c)];
    out.delta_sigma_norm +=
        out.delta_sigma_bohr[static_cast<std::size_t>(c)] * out.delta_sigma_bohr[static_cast<std::size_t>(c)];
    out.h_bohr[static_cast<std::size_t>(c)] =
        (out.electron_rmsd_bohr[static_cast<std::size_t>(c)] + out.hole_rmsd_bohr[static_cast<std::size_t>(c)]) / 2.0;
  }
  out.hole_rmsd_norm = std::sqrt(out.hole_rmsd_norm);
  out.electron_rmsd_norm = std::sqrt(out.electron_rmsd_norm);
  out.delta_sigma_norm = out.electron_rmsd_norm - out.hole_rmsd_norm;
  double hct2 = 0.0;
  for (int c = 0; c < 3; ++c) {
    const double d = electron_centroid[static_cast<std::size_t>(c)] - hole_centroid[static_cast<std::size_t>(c)];
    hct2 += std::pow(out.h_bohr[static_cast<std::size_t>(c)] * d, 2);
  }
  out.h_ct_bohr = std::sqrt(hct2) / out.distance_bohr;
  out.h_index_bohr = (out.electron_rmsd_norm + out.hole_rmsd_norm) / 2.0;
  out.t_index_bohr = out.distance_bohr - out.h_ct_bohr;
  out.hdi = std::sqrt(out.hole.cwiseAbs2().sum() * dvol) * 100.0;
  out.edi = std::sqrt(out.electron.cwiseAbs2().sum() * dvol) * 100.0;

  double sum_csqr = 0.0, first = 0.0;
  for (const auto& t : state.transitions) {
    if (t.direction != ExcitationDirection::Forward)
      continue;
    const auto pair = detail::checked_excitation_blocks(t, blocks);
    const auto& left = blocks[static_cast<std::size_t>(pair.left)];
    const auto& right = blocks[static_cast<std::size_t>(pair.right)];
    const double w = t.coefficient * t.coefficient;
    sum_csqr += w;
    const int il = left.offset + t.left, ir = right.offset + t.right;
    first += w * (wfn.energy[static_cast<std::size_t>(ir - 1)] - wfn.energy[static_cast<std::size_t>(il - 1)]);
  }
  if (sum_csqr == 0.0)
    throw std::invalid_argument("cannot calculate ghost-hunter index without forward coefficients");
  first /= sum_csqr;
  constexpr double au2ev = 27.2113838;
  const double second = 1.0 / out.distance_bohr;
  out.ghost_first_ev = first * au2ev;
  out.ghost_second_ev = second * au2ev;
  out.ghost_index_ev = out.ghost_first_ev - out.ghost_second_ev;
  out.excitation_energy_ev = state.energy_ev;
  out.probable_ghost = state.energy_ev < out.ghost_index_ev;

  std::ostringstream report;
  report << " Integral of hole:    " << detail::fmt_F(out.hole_integral, 12, 6) << "\n"
         << " Integral of electron:" << detail::fmt_F(out.electron_integral, 12, 6) << "\n"
         << " Integral of transition density:" << detail::fmt_F(out.transition_integral, 12, 6) << "\n"
         << " Transition dipole moment in X/Y/Z:" << detail::fmt_F(out.transition_dipole[0], 11, 6)
         << detail::fmt_F(out.transition_dipole[1], 11, 6) << detail::fmt_F(out.transition_dipole[2], 11, 6)
         << " a.u.\n";
  if (options.magnetic)
    report << " Transition magnetic dipole moment in X/Y/Z:" << detail::fmt_F(out.transition_magnetic_dipole[0], 10, 6)
           << detail::fmt_F(out.transition_magnetic_dipole[1], 10, 6)
           << detail::fmt_F(out.transition_magnetic_dipole[2], 10, 6) << " a.u.\n";
  report << " Sm index (integral of Sm function):" << detail::fmt_F(out.sm_index, 10, 5) << " a.u.\n"
         << " Sr index (integral of Sr function):" << detail::fmt_F(out.sr_index, 10, 5) << " a.u.\n"
         << " Centroid of hole in X/Y/Z:    " << detail::fmt_F(hole_centroid[0] * kBohrToAngstrom, 12, 6)
         << detail::fmt_F(hole_centroid[1] * kBohrToAngstrom, 12, 6)
         << detail::fmt_F(hole_centroid[2] * kBohrToAngstrom, 12, 6) << " Angstrom\n"
         << " Centroid of electron in X/Y/Z:" << detail::fmt_F(electron_centroid[0] * kBohrToAngstrom, 12, 6)
         << detail::fmt_F(electron_centroid[1] * kBohrToAngstrom, 12, 6)
         << detail::fmt_F(electron_centroid[2] * kBohrToAngstrom, 12, 6) << " Angstrom\n"
         << " D_x:" << detail::fmt_F(std::abs(electron_centroid[0] - hole_centroid[0]) * kBohrToAngstrom, 8, 3)
         << "  D_y:" << detail::fmt_F(std::abs(electron_centroid[1] - hole_centroid[1]) * kBohrToAngstrom, 8, 3)
         << "  D_z:" << detail::fmt_F(std::abs(electron_centroid[2] - hole_centroid[2]) * kBohrToAngstrom, 8, 3)
         << "    D index:" << detail::fmt_F(out.distance_angstrom, 8, 3) << " Angstrom\n"
         << " Variation of dipole moment with respect to ground state:\n"
         << " X:" << detail::fmt_F(out.dipole_variation[0], 12, 6)
         << "  Y:" << detail::fmt_F(out.dipole_variation[1], 12, 6)
         << "  Z:" << detail::fmt_F(out.dipole_variation[2], 12, 6)
         << "    Norm:" << detail::fmt_F(out.dipole_variation_norm, 12, 6) << " a.u.\n"
         << " RMSD of hole in X/Y/Z:    " << detail::fmt_F(out.hole_rmsd_bohr[0] * kBohrToAngstrom, 8, 3)
         << detail::fmt_F(out.hole_rmsd_bohr[1] * kBohrToAngstrom, 8, 3)
         << detail::fmt_F(out.hole_rmsd_bohr[2] * kBohrToAngstrom, 8, 3)
         << "   Norm:" << detail::fmt_F(out.hole_rmsd_norm * kBohrToAngstrom, 8, 3) << " Angstrom\n"
         << " RMSD of electron in X/Y/Z:" << detail::fmt_F(out.electron_rmsd_bohr[0] * kBohrToAngstrom, 8, 3)
         << detail::fmt_F(out.electron_rmsd_bohr[1] * kBohrToAngstrom, 8, 3)
         << detail::fmt_F(out.electron_rmsd_bohr[2] * kBohrToAngstrom, 8, 3)
         << "   Norm:" << detail::fmt_F(out.electron_rmsd_norm * kBohrToAngstrom, 8, 3) << " Angstrom\n"
         << " Difference between RMSD of hole and electron (delta sigma):\n"
         << " X:" << detail::fmt_F(out.delta_sigma_bohr[0] * kBohrToAngstrom, 7, 3)
         << "  Y:" << detail::fmt_F(out.delta_sigma_bohr[1] * kBohrToAngstrom, 7, 3)
         << "  Z:" << detail::fmt_F(out.delta_sigma_bohr[2] * kBohrToAngstrom, 7, 3)
         << "    Overall:" << detail::fmt_F(out.delta_sigma_norm * kBohrToAngstrom, 7, 3) << " Angstrom\n"
         << " H_x:" << detail::fmt_F(out.h_bohr[0] * kBohrToAngstrom, 7, 3)
         << "  H_y:" << detail::fmt_F(out.h_bohr[1] * kBohrToAngstrom, 7, 3)
         << "  H_z:" << detail::fmt_F(out.h_bohr[2] * kBohrToAngstrom, 7, 3)
         << "  H_CT:" << detail::fmt_F(out.h_ct_bohr * kBohrToAngstrom, 7, 3)
         << "  H index:" << detail::fmt_F(out.h_index_bohr * kBohrToAngstrom, 7, 3) << " Angstrom\n"
         << " t index:" << detail::fmt_F(out.t_index_bohr * kBohrToAngstrom, 7, 3) << " Angstrom\n"
         << " Hole delocalization index (HDI):    " << detail::fmt_F(out.hdi, 7, 2) << "\n"
         << " Electron delocalization index (EDI):" << detail::fmt_F(out.edi, 7, 2) << "\n"
         << " Ghost-hunter index:" << detail::fmt_F(out.ghost_index_ev, 11, 3)
         << " eV, 1st term:" << detail::fmt_F(out.ghost_first_ev, 7, 3)
         << " eV, 2nd term:" << detail::fmt_F(out.ghost_second_ev, 10, 3) << " eV\n"
         << " Excitation energy of this state:" << detail::fmt_F(out.excitation_energy_ev, 10, 3) << " eV\n";
  if (out.probable_ghost)
    report << " Note: Probably this is a ghost state, because excitation energy is lower than ghost-hunter index\n";

  // Gaussian functions with the centroids and RMSDs of the two distributions, normalized on the grid
  const auto gaussian = [&](const Vec3& centre, const std::array<double, 3>& sigma, double integral) {
    Eigen::VectorXd v(np);
    for (Eigen::Index q = 0; q < np; ++q) {
      double e = 0;
      for (std::size_t c = 0; c < 3; ++c)
        e -= std::pow(points[static_cast<std::size_t>(q)][c] - centre[c], 2) / (2 * sigma[c] * sigma[c]);
      v[q] = std::exp(e);
    }
    return Eigen::VectorXd(v * (integral / (v.sum() * dvol)));
  };
  out.cele = gaussian(electron_centroid, out.electron_rmsd_bohr, out.electron_integral);
  out.chole = gaussian(hole_centroid, out.hole_rmsd_bohr, out.hole_integral);
  if (options.coulomb) {
    out.coulomb_hartree = coulomb_attraction(grid, out.cele, out.chole) * dvol * dvol;
    report << "\n Coulomb attractive energy:" << detail::fmt_F(*out.coulomb_hartree, 12, 6) << " a.u.  ("
           << detail::fmt_F(*out.coulomb_hartree * au2ev, 12, 6) << " eV )\n";
  }
  if (periodic)
    report
        << "\n Note: RMSD, t, H and ghost-hunter indices, as well as Cele and Chole, may be meaningless if your system "
           "is periodic!\n";
  out.report = report.str();
  return out;
}

const std::vector<std::string>& hole_electron_grid_names() {
  static const std::vector<std::string> names = {
      "hole", "hole-local", "hole-cross", "electron",   "electron-local", "electron-cross", "sm",
      "sr",   "transdens",  "transdip-x", "transdip-y", "transdip-z",     "transdip-norm",  "cdd",
      "cele", "chole",      "magdip-x",   "magdip-y",   "magdip-z",       "magdip-norm"};
  return names;
}

Eigen::VectorXd HoleElectronResult::values(const std::string& name) const {
  if (name == "hole")
    return hole;
  if (name == "hole-local")
    return hole_local;
  if (name == "hole-cross")
    return hole_cross;
  if (name == "electron")
    return electron;
  if (name == "electron-local")
    return electron_local;
  if (name == "electron-cross")
    return electron_cross;
  if (name == "sm")
    return sm;
  if (name == "sr")
    return sr;
  if (name == "transdens")
    return transition_density;
  if (name == "cdd")
    return electron - hole;
  if (name == "cele")
    return cele;
  if (name == "chole")
    return chole;
  const std::string kind = name.substr(0, name.find('-') + 1), part = name.substr(kind.size());
  const int axis = part == "x" ? 0 : part == "y" ? 1 : part == "z" ? 2 : part == "norm" ? 3 : -1;
  if (kind == "magdip-" && axis >= 0) {
    if (!magnetic_density.size())
      throw std::invalid_argument(name + " needs the transition magnetic dipole density (magnetic option)");
    return axis < 3 ? Eigen::VectorXd(magnetic_density.col(axis)) : Eigen::VectorXd(magnetic_density.rowwise().norm());
  }
  if (kind != "transdip-" || axis < 0)
    throw std::invalid_argument("unknown hole-electron grid: " + name);
  Eigen::VectorXd v = transition_density;
  for (Eigen::Index q = 0; q < v.size(); ++q) {
    const Eigen::Index nx = grid.nx, ny = grid.ny;
    const Vec3 p = grid.point(static_cast<int>(q % nx), static_cast<int>(q / nx % ny), static_cast<int>(q / (nx * ny)));
    v[q] = axis < 3 ? -p[static_cast<std::size_t>(axis)] * v[q]
                    : std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) * std::abs(v[q]);
  }
  return v;
}

std::string hole_electron_cube_name(const std::string& name) {
  static const std::map<std::string, std::string> special = {
      {"sm", "Sm"}, {"sr", "Sr"}, {"cdd", "CDD"}, {"cele", "Cele"}, {"chole", "Chole"}};
  if (const auto it = special.find(name); it != special.end())
    return it->second + ".cub";
  const std::size_t dash = name.find('-');
  if (dash == std::string::npos)
    return name + ".cub";
  const std::string kind = name.substr(0, dash);
  return (kind == "transdip" ? "transdipdens"
          : kind == "magdip" ? "magtrdipdens"
                             : kind) +
         "_" + name.substr(dash + 1) + ".cub";
}

GhostHunterResult ghost_hunter_index(const Wavefunction& wfn, const ExcitationData& excitations, int state_index,
                                     int quality, double aug3d, double cross_threshold, int nthreads, bool with_cubes) {
  HoleElectronOptions o;
  o.grid_quality = quality;
  o.aug3d = aug3d;
  o.cross_threshold = cross_threshold;
  o.nthreads = nthreads;
  GhostHunterResult out = hole_electron_analysis(wfn, excitations, state_index, o);
  if (with_cubes) {
    out.cubes["hole.cub"] = cube_text(wfn, out.grid, out.hole);
    out.cubes["electron.cub"] = cube_text(wfn, out.grid, out.electron);
    out.cubes["transdens.cub"] = cube_text(wfn, out.grid, out.transition_density);
  }
  return out;
}

}  // namespace openmtf
