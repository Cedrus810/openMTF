// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>

#include "excitation_analysis_internal.hpp"
#include "fortran_fmt.hpp"
#include "openmtf/density.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/intgrid.hpp"

namespace openmtf {
namespace {

const ExcitationState& state_at(const ExcitationData& data, int state_index) {
  if (state_index < 1 || state_index > static_cast<int>(data.states.size()))
    throw std::invalid_argument("excited-state index out of range");
  return data.states.at(static_cast<std::size_t>(state_index - 1));
}

}  // namespace

LambdaResult lambda_index(const Wavefunction& wfn, const ExcitationData& excitations, int state_index,
                          double threshold) {
  const auto& state = state_at(excitations, state_index);
  const auto blocks = detail::excitation_spin_blocks(wfn);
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

  LambdaResult out;
  out.threshold = threshold;
  for (double c : combined)
    out.coefficient_sum_squares += c * c;
  if (out.coefficient_sum_squares == 0.0)
    throw std::invalid_argument("cannot calculate lambda for a state with zero configuration coefficients");

  const MolecularGrid grid = becke_grid(wfn, 15, 170, 18.0, 1);
  std::vector<int> orbitals;
  orbitals.reserve(static_cast<std::size_t>(wfn.nmo()));
  for (int i = 0; i < wfn.nmo(); ++i)
    orbitals.push_back(i);
  Eigen::MatrixXd phi = orbital_values(wfn, grid.pts, orbitals).cwiseAbs();
  Eigen::VectorXd weights(static_cast<Eigen::Index>(grid.pts.size()));
  for (std::size_t i = 0; i < grid.pts.size(); ++i)
    weights[static_cast<Eigen::Index>(i)] = grid.w_grid[i] * grid.w_becke[i];

  std::vector<Eigen::MatrixXd> overlap;
  overlap.reserve(blocks.size());
  for (const auto& b : blocks) {
    const auto occ = phi.block(0, b.offset, phi.rows(), b.nocc);
    const auto vir = phi.block(0, b.offset + b.nocc, phi.rows(), b.nvir);
    overlap.push_back(occ.transpose() * weights.asDiagonal() * vir);
  }

  for (std::size_t i = 0; i < transitions.size(); ++i) {
    const auto& t = transitions[i];
    const int ib = detail::excitation_block_for_transition(t, blocks);
    const auto& b = blocks[static_cast<std::size_t>(ib)];
    if (t.left < 1 || t.left > b.nocc || t.right <= b.nocc || t.right > b.nocc + b.nvir)
      throw std::invalid_argument("excitation orbital index is outside the occupied/virtual range");
    if (t.direction != ExcitationDirection::Forward)
      continue;
    LambdaContribution c;
    c.pair = static_cast<int>(i) + 1;
    c.left = b.offset + t.left;
    c.right = b.offset + t.right;
    c.left_spin = t.left_spin;
    c.right_spin = t.right_spin;
    c.coefficient = combined[i];
    c.overlap = overlap[static_cast<std::size_t>(ib)](t.left - 1, t.right - b.nocc - 1);
    c.contribution = combined[i] * combined[i] / out.coefficient_sum_squares * c.overlap;
    out.value += c.contribution;
    out.contributions.push_back(c);
  }

  char buffer[256];
  std::snprintf(buffer, sizeof buffer, " Excited state%5d:   lambda =%12.6f\n", state.index, out.value);
  out.report = buffer;
  std::ostringstream file;
  file << " Note: The configuration coefficients shown below have combined both excitation and de-excitation parts\n"
       << " Sum of square of configuration coefficients:" << detail::fmt_F(out.coefficient_sum_squares, 12, 6) << "\n"
       << "    #Pair     Orbitals      Coefficient     Contribution\n";
  for (const auto& c : out.contributions) {
    if (c.contribution < threshold)
      continue;
    if (blocks.size() == 1) {
      file << detail::fmt_I(c.pair, 8) << detail::fmt_I(c.left, 7) << detail::fmt_I(c.right, 7)
           << detail::fmt_F(c.coefficient, 16, 7) << "   " << detail::fmt_F(c.contribution, 16, 7) << "\n";
    } else {
      const int nb = wfn.basis->nbasis();
      const int left = c.left > nb ? c.left - nb : c.left;
      const int right = c.right > nb ? c.right - nb : c.right;
      file << detail::fmt_I(c.pair, 8) << detail::fmt_I(left, 6) << (c.left > nb ? 'B' : 'A') << detail::fmt_I(right, 6)
           << (c.right > nb ? 'B' : 'A') << detail::fmt_F(c.coefficient, 16, 7) << "   "
           << detail::fmt_F(c.contribution, 16, 7) << "\n";
    }
  }
  out.file_text = file.str();
  return out;
}

}  // namespace openmtf
