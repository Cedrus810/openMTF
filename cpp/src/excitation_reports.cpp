// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

#include "excitation_analysis_internal.hpp"
#include "fortran_fmt.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/matrix_analysis.hpp"

namespace openmtf {
namespace {

const ExcitationState& state_at(const ExcitationData& data, int state_index) {
  if (state_index < 1 || state_index > static_cast<int>(data.states.size()))
    throw std::invalid_argument("excited-state index out of range");
  return data.states.at(static_cast<std::size_t>(state_index - 1));
}

std::string charge_file(const Wavefunction& w, const Eigen::VectorXd& charges) {
  std::ostringstream out;
  for (int i = 0; i < w.natoms(); ++i) {
    const std::string& symbol = w.atoms[static_cast<std::size_t>(i)].symbol;
    out << " " << std::left << std::setw(2) << symbol << std::right;
    for (int k = 0; k < 3; ++k)
      out << detail::fmt_F(w.atoms[static_cast<std::size_t>(i)].xyz_bohr[static_cast<std::size_t>(k)] * kBohrToAngstrom,
                           12, 6);
    out << detail::fmt_F(charges[i], 12, 6) << "\n";
  }
  return out.str();
}

std::string orbital_label(int orbital, int homo, int vir_off, bool virtual_orbital, Spin spin, bool open_shell) {
  std::string out = virtual_orbital ? "L" : "H";
  if (open_shell)
    out += spin == Spin::Beta ? "b" : "a";
  const int offset = orbital - (virtual_orbital ? vir_off + 1 : homo);
  if (offset != 0) {
    if (virtual_orbital)
      out += "+" + std::to_string(offset);
    else
      out += std::to_string(offset);
  }
  return out;
}

}  // namespace

AtomicTransitionCharges mulliken_transition_charges(const Wavefunction& wfn, const ExcitationData& excitations,
                                                    int state_index) {
  state_at(excitations, state_index);
  const auto blocks = detail::excitation_spin_blocks(wfn);
  ExcitationData spin_conserving = excitations;
  auto& filtered = spin_conserving.states.at(static_cast<std::size_t>(state_index - 1));
  filtered.transitions.erase(std::remove_if(filtered.transitions.begin(), filtered.transitions.end(),
                                            [&](const auto& t) {
                                              const auto p = detail::checked_excitation_blocks(t, blocks);
                                              return p.left != p.right;
                                            }),
                             filtered.transitions.end());
  const auto tdm = transition_density_matrices(wfn, spin_conserving, state_index, TransitionDensityType::Electric);
  const Eigen::MatrixXd s = overlap(*wfn.basis, wfn.atoms);
  const BasisLayout layout = basis_layout(wfn);
  auto atom_charges = [&](const Eigen::MatrixXd& matrix) {
    const Eigen::MatrixXd m = matrix.cwiseProduct(s);
    const Eigen::VectorXd basis = 0.5 * (m.rowwise().sum() + m.colwise().sum().transpose());
    Eigen::VectorXd atoms = Eigen::VectorXd::Zero(wfn.natoms());
    for (std::size_t i = 0; i < layout.atom_start.size(); ++i) {
      if (layout.atom_start[i] < 0)
        continue;
      atoms[static_cast<Eigen::Index>(i)] =
          -basis.segment(layout.atom_start[i], layout.atom_end[i] - layout.atom_start[i]).sum();
    }
    return atoms;
  };
  AtomicTransitionCharges out;
  out.open_shell = tdm.beta.size() != 0;
  out.alpha = atom_charges(tdm.alpha);
  if (out.open_shell) {
    out.beta = atom_charges(tdm.beta);
    out.alpha_file = charge_file(wfn, out.alpha);
    out.beta_file = charge_file(wfn, out.beta);
    out.report =
        " Done! Mulliken atomic transition charges for alpha and beta electrons have been outputted to atmtrchga.chg "
        "and atmtrchgb.chg, respectively\n";
  } else {
    out.alpha_file = charge_file(wfn, out.alpha);
    out.report = " Done! Mulliken atomic transition charges have been outputted to atmtrchg.chg in current folder\n";
  }
  return out;
}

MajorTransitionsResult major_mo_transitions(const Wavefunction& wfn, const ExcitationData& excitations,
                                            double threshold_percent) {
  if (threshold_percent < 0.0)
    throw std::invalid_argument("threshold must be non-negative");
  const auto blocks = detail::excitation_spin_blocks(wfn);
  const bool open_shell = blocks.size() > 1;
  MajorTransitionsResult out;
  out.threshold_percent = threshold_percent;
  out.states.reserve(excitations.states.size());
  std::ostringstream report;
  report << " Only MO transitions with absolute contribution >=" << detail::fmt_F(threshold_percent, 5, 1)
         << " % are shown below. It corresponds to 10 times of \"compthres\" parameter in settings.ini\n\n";
  for (const auto& state : excitations.states) {
    std::vector<MajorTransition> selected;
    for (std::size_t i = 0; i < state.transitions.size(); ++i) {
      const auto& t = state.transitions[i];
      const auto pair = detail::checked_excitation_blocks(t, blocks);
      const auto& left = blocks[static_cast<std::size_t>(pair.left)];
      MajorTransition m;
      m.pair = static_cast<int>(i) + 1;
      m.left = t.left;
      m.right = t.right;
      m.left_spin = t.left_spin;
      m.right_spin = t.right_spin;
      m.coefficient = t.coefficient;
      m.contribution_percent = t.coefficient * t.coefficient * left.factor * 100.0;
      m.direction = t.direction;
      if (m.contribution_percent > threshold_percent)
        selected.push_back(m);
    }
    std::stable_sort(selected.begin(), selected.end(),
                     [](const auto& a, const auto& b) { return std::abs(a.coefficient) > std::abs(b.coefficient); });
    out.states.push_back(selected);
    report << " #" << detail::fmt_I(state.index, 4) << detail::fmt_F(state.energy_ev, 9, 4) << " eV"
           << detail::fmt_F(1239.842 / state.energy_ev, 10, 2)
           << " nm   f=" << detail::fmt_F(state.oscillator_strength, 9, 5)
           << "   Spin multiplicity=" << (state.multiplicity > 0 ? detail::fmt_I(state.multiplicity, 2) : " ?")
           << ":\n   ";
    for (std::size_t i = 0; i < selected.size(); ++i) {
      const auto& m = selected[i];
      const auto pair =
          detail::checked_excitation_blocks(state.transitions[static_cast<std::size_t>(m.pair - 1)], blocks);
      const auto& left = blocks[static_cast<std::size_t>(pair.left)];
      const auto& right = blocks[static_cast<std::size_t>(pair.right)];
      if (i)
        report << ", ";
      report << orbital_label(m.left, left.nocc, left.vir_off, false, m.left_spin, open_shell) << " "
             << (m.direction == ExcitationDirection::Forward ? "->" : "<-") << " "
             << orbital_label(m.right, right.nocc, right.vir_off, true, m.right_spin, open_shell) << " "
             << (m.direction == ExcitationDirection::Backward ? "-" : "");
      std::string percent = detail::fmt_F(m.contribution_percent, 5, 1);
      const auto first = percent.find_first_not_of(' ');
      if (first != std::string::npos)
        percent.erase(0, first);
      report << percent << "%";
    }
    report << "\n";
  }
  out.report = report.str();
  out.file_text = out.report.substr(out.report.find("\n\n") + 2);
  return out;
}

}  // namespace openmtf
