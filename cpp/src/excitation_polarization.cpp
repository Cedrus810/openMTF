// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include <algorithm>
#include <cmath>
#include <sstream>

#include "excitation_analysis_internal.hpp"
#include "fortran_fmt.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/excitation_analysis.hpp"

namespace openmtf {
namespace {

constexpr double kAu2eV = 27.2113838;
constexpr double kAu2KJ = 2625.5;

Eigen::MatrixXd transition_coefficients(const ExcitationState& state, const detail::ExcitationSpinBlock& left,
                                        const detail::ExcitationSpinBlock& right,
                                        const std::vector<detail::ExcitationSpinBlock>& blocks) {
  Eigen::MatrixXd c = Eigen::MatrixXd::Zero(left.nocc, right.nvir);
  for (const auto& t : state.transitions) {
    const auto pair = detail::checked_excitation_blocks(t, blocks);
    if (blocks[static_cast<std::size_t>(pair.left)].spin != left.spin ||
        blocks[static_cast<std::size_t>(pair.right)].spin != right.spin)
      continue;
    c(t.left - 1, t.right - right.vir_off - 1) += t.coefficient;
  }
  return c;
}

}  // namespace

DensityPolarizationResult density_polarization(const Wavefunction& wfn, const ExcitationData& excitations,
                                               const std::vector<PointCharge>& charges, const GridSpec& grid,
                                               int selected_state, int nthreads, bool with_cubes) {
  if (charges.empty())
    throw std::invalid_argument("density polarization requires at least one point charge");
  if (selected_state < 1 || selected_state > static_cast<int>(excitations.states.size()))
    throw std::invalid_argument("excited-state index out of range");
  if (wfn.cell.dims > 0)
    throw std::invalid_argument("density polarization does not support periodic systems");
  const auto blocks = detail::excitation_spin_blocks(wfn);
  const Eigen::Index np = static_cast<Eigen::Index>(grid.size());
  DensityPolarizationResult out;
  out.grid = grid;
  out.charges = charges;
  out.selected_state = selected_state;
  out.external_potential = Eigen::VectorXd::Zero(np);
  out.states.reserve(excitations.states.size());
  std::vector<Eigen::VectorXd> transition_densities;
  transition_densities.reserve(excitations.states.size());

  std::vector<int> orbitals;
  orbitals.reserve(static_cast<std::size_t>(wfn.nmo()));
  for (int i = 0; i < wfn.nmo(); ++i)
    orbitals.push_back(i);
  std::vector<std::vector<Eigen::MatrixXd>> coefficients;
  coefficients.reserve(excitations.states.size());
  for (const auto& state : excitations.states) {
    std::vector<Eigen::MatrixXd> state_coefficients;
    state_coefficients.reserve(blocks.size() * blocks.size());
    for (const auto& left : blocks)
      for (const auto& right : blocks)
        state_coefficients.push_back(transition_coefficients(state, left, right, blocks));
    coefficients.push_back(std::move(state_coefficients));
    transition_densities.push_back(Eigen::VectorXd::Zero(np));
  }

  constexpr Eigen::Index chunk_size = 4096;
  for (Eigen::Index first = 0; first < np; first += chunk_size) {
    const Eigen::Index count = std::min(chunk_size, np - first);
    std::vector<Vec3> points(static_cast<std::size_t>(count));
    for (Eigen::Index q = 0; q < count; ++q) {
      const Eigen::Index index = first + q;
      const int i = static_cast<int>(index % grid.nx);
      const int j = static_cast<int>((index / grid.nx) % grid.ny);
      const int k = static_cast<int>(index / (grid.nx * grid.ny));
      const Vec3 p = grid.point(i, j, k);
      points[static_cast<std::size_t>(q)] = p;
      for (const auto& charge : charges) {
        const double r = std::sqrt(std::pow(p[0] - charge.xyz_bohr[0], 2) + std::pow(p[1] - charge.xyz_bohr[1], 2) +
                                   std::pow(p[2] - charge.xyz_bohr[2], 2));
        out.external_potential[first + q] -= charge.value / r;
      }
    }
    EvalOptions opt;
    opt.nthreads = nthreads;
    const Eigen::MatrixXd phi = orbital_values(wfn, points, orbitals, opt);
    for (std::size_t il = 0; il < blocks.size(); ++il) {
      for (std::size_t ir = 0; ir < blocks.size(); ++ir) {
        if (il != ir)
          continue;  // a spin-flip transition has zero spin-diagonal transition density
        const auto& b = blocks[il];
        const auto occ = phi.block(0, b.offset, count, b.nocc);
        const auto vir = phi.block(0, b.offset + b.vir_off, count, b.nvir);
        for (std::size_t istate = 0; istate < excitations.states.size(); ++istate) {
          const auto& c = coefficients[istate][il * blocks.size() + ir];
          const Eigen::VectorXd transition = (occ * c).cwiseProduct(vir).rowwise().sum();
          transition_densities[istate].segment(first, count) += b.factor * transition;
        }
      }
    }
  }

  const double dvol = std::abs(grid.dx * grid.dy * grid.dz);
  out.density_polarization = Eigen::VectorXd::Zero(np);
  for (std::size_t i = 0; i < excitations.states.size(); ++i) {
    const auto& state = excitations.states[i];
    PolarizationStateContribution c;
    c.state_index = state.index;
    c.energy_hartree = state.energy_ev / kAu2eV;
    c.integral = transition_densities[i].cwiseProduct(out.external_potential).sum() * dvol;
    c.c_k = c.integral / (-c.energy_hartree);
    c.e2_hartree = c.c_k * c.c_k * (-c.energy_hartree);
    c.e2_kj_mol = c.e2_hartree * kAu2KJ;
    out.total_e2_hartree += c.e2_hartree;
    out.density_polarization += 2.0 * c.c_k * transition_densities[i];
    out.states.push_back(c);
  }
  out.total_e2_ev = out.total_e2_hartree * kAu2eV;
  out.total_e2_kj_mol = out.total_e2_hartree * kAu2KJ;
  out.integral = out.density_polarization.sum() * dvol;
  out.amount_electrons = out.density_polarization.cwiseAbs().sum() * dvol / 2.0;
  out.selected_transition_density = transition_densities[static_cast<std::size_t>(selected_state - 1)];
  out.sorted_states.resize(out.states.size());
  for (std::size_t i = 0; i < out.states.size(); ++i)
    out.sorted_states[i] = static_cast<int>(i);
  std::stable_sort(out.sorted_states.begin(), out.sorted_states.end(), [&](int a, int b) {
    return std::abs(out.states[static_cast<std::size_t>(a)].c_k) >
           std::abs(out.states[static_cast<std::size_t>(b)].c_k);
  });

  auto contribution_lines = [&](const std::vector<int>& order) {
    std::ostringstream text;
    text << " State #    Exc. Ene (Ha)       c_k          E2(kJ/mol)\n";
    for (int index : order) {
      const auto& c = out.states[static_cast<std::size_t>(index)];
      text << detail::fmt_I(c.state_index, 8) << detail::fmt_F(c.energy_hartree, 16, 6) << detail::fmt_F(c.c_k, 16, 8)
           << detail::fmt_F(c.e2_kj_mol, 16, 8) << "\n";
    }
    return text.str();
  };
  std::vector<int> original_order(out.states.size());
  for (std::size_t i = 0; i < out.states.size(); ++i)
    original_order[i] = static_cast<int>(i);
  std::ostringstream report;
  report << "Excited state contributions:\n"
         << contribution_lines(original_order) << "\nExcited state contributions sorted by |c_k|:\n"
         << contribution_lines(out.sorted_states) << "\n"
         << " Total E2:" << detail::fmt_F(out.total_e2_ev, 12, 6) << " eV ("
         << detail::fmt_F(out.total_e2_kj_mol, 10, 4) << " kJ/mol)\n"
         << " Integral of density polarization:" << detail::fmt_1PE(out.integral, 18, 8, 2) << "\n"
         << " Amount of electrons polarized:" << detail::fmt_F(out.amount_electrons, 12, 8) << "\n";
  out.report = report.str();

  if (with_cubes) {
    Wavefunction cube_wfn = wfn;
    for (const auto& charge : charges) {
      Atom atom;
      atom.Z = 0;
      atom.symbol = "Bq";
      atom.nuclear_charge = 0.0;
      atom.xyz_bohr = charge.xyz_bohr;
      cube_wfn.atoms.push_back(atom);
    }
    out.cubes["denspolar.cub"] = cube_text(cube_wfn, grid, out.density_polarization);
    out.cubes["transdens.cub"] = cube_text(cube_wfn, grid, out.selected_transition_density);
    out.cubes["extpot.cub"] = cube_text(cube_wfn, grid, out.external_potential);
  }
  return out;
}

}  // namespace openmtf
