// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include "openmtf/excitation_analysis.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "excitation_analysis_internal.hpp"
#include "gtf_build.hpp"

extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);

namespace openmtf {
namespace {

Eigen::MatrixXd mo_transition(const ExcitationData& data, int state_index,
                              const std::vector<detail::ExcitationSpinBlock>& blocks, int block, bool forward_only) {
  const auto& b = blocks[static_cast<std::size_t>(block)];
  Eigen::MatrixXd t = Eigen::MatrixXd::Zero(b.nocc, b.nvir);
  const auto& state = data.states.at(static_cast<std::size_t>(state_index - 1));
  for (const auto& tr : state.transitions) {
    const auto pair = detail::excitation_blocks_for_transition(tr, blocks);
    if (pair.left != block)
      continue;
    if (forward_only && tr.direction != ExcitationDirection::Forward)
      continue;
    (void)detail::checked_excitation_blocks(tr, blocks);
    const int i = tr.left - 1;
    const int j = tr.right - b.vir_off - 1;
    double sign = 1.0;
    if (!forward_only && tr.direction == ExcitationDirection::Backward)
      sign = -1.0;
    t(i, j) += sign * tr.coefficient;
  }
  return t;
}

Eigen::VectorXd diagonalize_symmetric(const Eigen::MatrixXd& input, Eigen::MatrixXd& vectors) {
  const int n = static_cast<int>(input.rows());
  std::vector<double> a(static_cast<std::size_t>(n) * static_cast<std::size_t>(n)), e(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      a[static_cast<std::size_t>(i + n * j)] = input(i, j);
  const int info = LAPACKE_dsyev(102, 'V', 'U', n, a.data(), n, e.data());
  if (info != 0)
    throw std::runtime_error("NTO diagonalization failed");
  vectors.resize(n, n);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      vectors(i, j) = a[static_cast<std::size_t>(i + n * j)];
  return Eigen::Map<Eigen::VectorXd>(e.data(), n);
}

}  // namespace

TransitionDensityMatrices transition_density_matrices(const Wavefunction& wfn, const ExcitationData& excitations,
                                                      int state_index, TransitionDensityType type) {
  if (state_index < 1 || state_index > static_cast<int>(excitations.states.size()))
    throw std::invalid_argument("excited-state index out of range");
  const auto blocks = detail::excitation_spin_blocks(wfn);
  const int nb = wfn.basis->nbasis();
  TransitionDensityMatrices out;
  const auto& state = excitations.states.at(static_cast<std::size_t>(state_index - 1));
  for (const auto& tr : state.transitions) {
    const auto pair = detail::checked_excitation_blocks(tr, blocks);
    if (pair.left != pair.right)
      throw std::invalid_argument("spin-flip transition density matrices are not defined");
  }
  for (std::size_t ib = 0; ib < blocks.size(); ++ib) {
    const auto& b = blocks[ib];
    const Eigen::MatrixXd cocc = detail::excitation_coefficient_block(wfn, b, true);
    const Eigen::MatrixXd cvir = detail::excitation_coefficient_block(wfn, b, false);
    Eigen::MatrixXd td = Eigen::MatrixXd::Zero(nb, nb);
    for (int i = 0; i < b.nocc; ++i) {
      Eigen::VectorXd tmp = Eigen::VectorXd::Zero(nb);
      for (const auto& tr : state.transitions) {
        const auto pair = detail::checked_excitation_blocks(tr, blocks);
        if (pair.left != static_cast<int>(ib) || tr.left != i + 1)
          continue;
        const double sign =
            type == TransitionDensityType::Electric || tr.direction == ExcitationDirection::Forward ? 1.0 : -1.0;
        tmp += sign * tr.coefficient * cvir.row(tr.right - b.vir_off - 1).transpose();
      }
      for (int a = 0; a < nb; ++a)
        for (int c = 0; c < nb; ++c)
          td(a, c) += cocc(i, a) * tmp(c);
    }
    td *= b.factor;
    if (ib == 0)
      out.alpha = std::move(td);
    else
      out.beta = std::move(td);
  }
  return out;
}

NtoResult natural_transition_orbitals(const Wavefunction& input, const ExcitationData& excitations, int state_index) {
  if (state_index < 1 || state_index > static_cast<int>(excitations.states.size()))
    throw std::invalid_argument("excited-state index out of range");
  // The alpha and beta NTOs of a ROHF reference differ, so they need two sets of orbitals.
  const Wavefunction wfn =
      input.basis && input.kind == WfnKind::RestrictedOpenShell ? detail::rohf_as_unrestricted(input) : input;
  const auto blocks = detail::excitation_spin_blocks(wfn);
  for (const auto& tr : excitations.states.at(static_cast<std::size_t>(state_index - 1)).transitions) {
    const auto pair = detail::checked_excitation_blocks(tr, blocks);
    if (pair.left != pair.right)
      throw std::invalid_argument("spin-flip natural transition orbitals are not defined");
  }
  NtoResult out;
  out.orbitals = wfn;
  out.orbitals.orbital_sym.clear();
  std::ostringstream report;
  report << "Generating natural transition orbitals (NTOs)...\n";
  double total_alpha = 0.0, total_beta = 0.0;
  for (std::size_t ib = 0; ib < blocks.size(); ++ib) {
    const auto& b = blocks[ib];
    const int nocc = b.nocc;
    const Eigen::MatrixXd t = mo_transition(excitations, state_index, blocks, static_cast<int>(ib), true);
    Eigen::MatrixXd vocc, vvir;
    const Eigen::VectorXd eocc = diagonalize_symmetric(t * t.transpose(), vocc);
    const Eigen::VectorXd evir = diagonalize_symmetric(t.transpose() * t, vvir);
    const Eigen::MatrixXd cocc = wfn.basis_coef.block(b.offset, 0, nocc, wfn.basis->nbasis());
    const Eigen::MatrixXd cvir = detail::excitation_coefficient_block(wfn, b, false);
    const Eigen::MatrixXd occ_new = vocc.transpose() * cocc;
    Eigen::MatrixXd vir_new = vvir.transpose() * cvir;
    for (int i = 0; i < b.nvir / 2; ++i)
      vir_new.row(i).swap(vir_new.row(b.nvir - 1 - i));
    Eigen::VectorXd pair = evir * b.factor;
    std::reverse(pair.data(), pair.data() + pair.size());
    for (int i = 0; i < nocc; ++i) {
      out.orbitals.basis_coef.row(b.offset + i) = occ_new.row(i);
      out.orbitals.energy[static_cast<std::size_t>(b.offset + i)] = b.factor * eocc[static_cast<std::size_t>(i)];
    }
    for (int i = 0; i < b.nvir; ++i) {
      out.orbitals.basis_coef.row(b.offset + b.vir_off + i) = vir_new.row(i);
      out.orbitals.energy[static_cast<std::size_t>(b.offset + b.vir_off + i)] = pair[static_cast<std::size_t>(i)];
    }
    if (ib == 0) {
      out.occupied_eigenvalues_alpha = eocc * b.factor;
      out.pair_eigenvalues_alpha = pair;
      out.occupied_vectors_alpha = vocc;
      out.virtual_vectors_alpha = vvir;
      total_alpha = pair.head(std::min(10, b.nvir)).sum();
      report << (blocks.size() == 1 ? "Eigenvalues of NTO pairs:\n" : "Eigenvalues of alpha NTO pairs:\n");
    } else {
      out.occupied_eigenvalues_beta = eocc * b.factor;
      out.pair_eigenvalues_beta = pair;
      out.occupied_vectors_beta = vocc;
      out.virtual_vectors_beta = vvir;
      total_beta = pair.head(std::min(10, b.nvir)).sum();
      report << "Eigenvalues of beta NTO pairs:\n";
    }
    char buffer[256];
    const int nshow = std::min(10, b.nvir);
    std::snprintf(buffer, sizeof buffer, " Highest %d NTO-pair eigenvalues:", nshow);
    report << buffer;
    for (int i = 0; i < nshow; ++i) {
      std::snprintf(buffer, sizeof buffer, " %12.6f", pair[static_cast<std::size_t>(i)]);
      report << buffer;
    }
    report << "\n";
  }
  char buffer[256];
  if (blocks.size() == 1) {
    std::snprintf(buffer, sizeof buffer, " Sum of all eigenvalues:%10.6f\n", total_alpha);
  } else {
    std::snprintf(buffer, sizeof buffer, " Sum of all alpha eigenvalues:%10.6f\n", total_alpha);
    report << buffer;
    std::snprintf(buffer, sizeof buffer, " Sum of all beta eigenvalues:%10.6f\n", total_beta);
    report << buffer;
    std::snprintf(buffer, sizeof buffer, " Sum of all alpha and beta NTO eigenvalues:%10.6f\n",
                  total_alpha + total_beta);
  }
  report << buffer;
  detail::regenerate_gtf_coef(out.orbitals);
  out.report = report.str();
  return out;
}

}  // namespace openmtf
