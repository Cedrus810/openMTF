// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#pragma once

#include <span>
#include <stdexcept>
#include <vector>

#include "openmtf/excitation.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

struct ExcitationSpinBlock {
  int offset = 0;
  int nocc = 0;
  int nvir = 0;
  double factor = 1.0;
  Spin spin = Spin::AlphaBeta;
};

inline std::vector<ExcitationSpinBlock> excitation_spin_blocks(const Wavefunction& w) {
  if (!w.basis)
    throw std::invalid_argument("excitation analysis requires basis-function information");
  const int nb = w.basis->nbasis();
  const int kind = static_cast<int>(w.kind);
  if (kind == 2)
    throw std::invalid_argument("ROHF excitation analysis is not implemented yet");
  if (w.basis_coef.rows() < (kind == 0 || kind == 3 ? nb : 2 * nb))
    throw std::invalid_argument("wavefunction has incomplete orbital coefficients");
  std::vector<ExcitationSpinBlock> blocks;
  if (kind == 0 || kind == 3) {
    ExcitationSpinBlock b;
    b.offset = 0;
    b.nocc = static_cast<int>(std::lround(w.n_alpha()));
    b.nvir = nb - b.nocc;
    b.factor = 2.0;
    b.spin = Spin::AlphaBeta;
    blocks.push_back(b);
  } else {
    ExcitationSpinBlock a;
    a.offset = 0;
    a.nocc = static_cast<int>(std::lround(w.n_alpha()));
    a.nvir = nb - a.nocc;
    a.spin = Spin::Alpha;
    blocks.push_back(a);
    ExcitationSpinBlock b;
    b.offset = nb;
    b.nocc = static_cast<int>(std::lround(w.n_beta()));
    b.nvir = nb - b.nocc;
    b.spin = Spin::Beta;
    blocks.push_back(b);
  }
  for (const auto& b : blocks)
    if (b.nocc < 0 || b.nocc > nb)
      throw std::invalid_argument("invalid occupied-orbital count");
  return blocks;
}

inline int excitation_block_for_transition(const ExcitationTransition& t,
                                           const std::vector<ExcitationSpinBlock>& blocks) {
  if (blocks.size() == 1)
    return 0;
  if (t.left_spin != t.right_spin)
    throw std::invalid_argument("spin-flip excitations are not supported");
  if (t.left_spin == Spin::Beta)
    return 1;
  if (t.left_spin == Spin::Alpha)
    return 0;
  throw std::invalid_argument("unrestricted excitation has no spin label");
}

inline Eigen::MatrixXd excitation_coefficient_block(const Wavefunction& w, const ExcitationSpinBlock& b,
                                                    bool occupied) {
  const int nb = w.basis->nbasis();
  const int first = b.offset + (occupied ? 0 : b.nocc);
  const int n = occupied ? b.nocc : b.nvir;
  return w.basis_coef.block(first, 0, n, nb);
}

/// Local and cross terms of hole and electron, transition density and (npoints x 3, on request) transition magnetic
/// dipole density at the points. Coefficients below cross_threshold are left out of the cross terms.
struct HoleElectronValues {
  Eigen::VectorXd hole_local, hole_cross, electron_local, electron_cross, transition;
  Eigen::MatrixXd magnetic;
};
HoleElectronValues hole_electron_values(const Wavefunction& wfn, const ExcitationState& state,
                                        std::span<const Vec3> points, double cross_threshold, bool magnetic,
                                        int nthreads);

}  // namespace openmtf::detail
