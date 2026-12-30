// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#pragma once

#include <algorithm>
#include <cmath>
#include <span>
#include <stdexcept>
#include <vector>

#include "openmtf/excitation.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

struct ExcitationSpinBlock {
  int offset = 0;
  int nocc = 0;
  int vir_off = 0;  ///< local 1-based index of the first virtual orbital
  int nvir = 0;
  double factor = 1.0;
  Spin spin = Spin::AlphaBeta;
};

struct ExcitationBlockPair {
  int left = 0;
  int right = 0;
};

inline std::vector<ExcitationSpinBlock> excitation_spin_blocks(const Wavefunction& w) {
  if (!w.basis)
    throw std::invalid_argument("excitation analysis requires basis-function information");
  const int nb = w.basis->nbasis();
  const int kind = static_cast<int>(w.kind);
  const bool restricted = kind == 0 || kind == 2 || kind == 3;
  if (w.basis_coef.rows() < (restricted ? nb : 2 * nb))
    throw std::invalid_argument("wavefunction has incomplete orbital coefficients");
  std::vector<ExcitationSpinBlock> blocks;
  if (kind == 0 || kind == 3) {
    ExcitationSpinBlock b;
    b.offset = 0;
    b.nocc = static_cast<int>(std::lround(w.n_alpha()));
    b.vir_off = b.nocc;
    b.nvir = nb - b.nocc;
    b.factor = 2.0;
    b.spin = Spin::AlphaBeta;
    blocks.push_back(b);
  } else if (kind == 2) {
    const int na = static_cast<int>(std::lround(w.n_alpha()));
    const int nb_e = static_cast<int>(std::lround(w.n_beta()));
    ExcitationSpinBlock a;
    a.offset = 0;
    a.nocc = na;
    a.vir_off = na;
    a.nvir = nb - na;
    a.spin = Spin::Alpha;
    blocks.push_back(a);
    ExcitationSpinBlock b;
    b.offset = 0;
    b.nocc = nb_e;
    b.vir_off = nb_e;  // the singly occupied orbitals are virtual for beta
    b.nvir = nb - nb_e;
    b.spin = Spin::Beta;
    blocks.push_back(b);
  } else {
    ExcitationSpinBlock a;
    a.offset = 0;
    a.nocc = static_cast<int>(std::lround(w.n_alpha()));
    a.vir_off = a.nocc;
    a.nvir = nb - a.nocc;
    a.spin = Spin::Alpha;
    blocks.push_back(a);
    ExcitationSpinBlock b;
    b.offset = nb;
    b.nocc = static_cast<int>(std::lround(w.n_beta()));
    b.vir_off = b.nocc;
    b.nvir = nb - b.nocc;
    b.spin = Spin::Beta;
    blocks.push_back(b);
  }
  for (const auto& b : blocks)
    if (b.nocc < 0 || b.vir_off < b.nocc || b.vir_off > nb)
      throw std::invalid_argument("invalid occupied-orbital count");
  return blocks;
}

inline int excitation_block_for_spin(Spin spin, const std::vector<ExcitationSpinBlock>& blocks) {
  if (blocks.size() == 1)
    return 0;
  if (spin == Spin::Beta)
    return 1;
  if (spin == Spin::Alpha)
    return 0;
  throw std::invalid_argument("open-shell excitation has no spin label");
}

inline ExcitationBlockPair excitation_blocks_for_transition(const ExcitationTransition& t,
                                                            const std::vector<ExcitationSpinBlock>& blocks) {
  if (blocks.size() == 1)
    return {0, 0};
  return {excitation_block_for_spin(t.left_spin, blocks), excitation_block_for_spin(t.right_spin, blocks)};
}

inline ExcitationBlockPair checked_excitation_blocks(const ExcitationTransition& t,
                                                     const std::vector<ExcitationSpinBlock>& blocks) {
  const auto pair = excitation_blocks_for_transition(t, blocks);
  const auto& left = blocks[static_cast<std::size_t>(pair.left)];
  const auto& right = blocks[static_cast<std::size_t>(pair.right)];
  if (t.left < 1 || t.left > left.nocc || t.right <= right.vir_off || t.right > right.vir_off + right.nvir)
    throw std::invalid_argument("excitation orbital index is outside the occupied/virtual range");
  return pair;
}

inline Eigen::MatrixXd excitation_coefficient_block(const Wavefunction& w, const ExcitationSpinBlock& b,
                                                    bool occupied) {
  const int nb = w.basis->nbasis();
  const int first = b.offset + (occupied ? 0 : b.vir_off);
  const int n = occupied ? b.nocc : b.nvir;
  return w.basis_coef.block(first, 0, n, nb);
}

/// A ROHF wavefunction with its spatial orbitals written out as separate alpha and beta sets.
inline Wavefunction rohf_as_unrestricted(const Wavefunction& w) {
  const int nb = w.basis->nbasis();
  const auto n = static_cast<std::size_t>(nb);
  const auto na = static_cast<std::size_t>(std::lround(w.n_alpha())),
             nbeta = static_cast<std::size_t>(std::lround(w.n_beta()));
  Wavefunction out = w;
  out.kind = WfnKind::UnrestrictedSD;
  out.orbital_sym.clear();
  out.basis_coef.conservativeResize(2 * nb, nb);
  out.basis_coef.bottomRows(nb) = w.basis_coef.topRows(nb);
  out.gtf.coef.conservativeResize(2 * nb, w.gtf.coef.cols());
  out.gtf.coef.bottomRows(nb) = w.gtf.coef.topRows(nb);
  out.occ.assign(2 * n, 0.0);
  out.energy.resize(2 * n, 0.0);
  out.spin.assign(2 * n, Spin::Alpha);
  for (std::size_t i = 0; i < n; ++i) {
    out.occ[i] = i < na ? 1.0 : 0.0;
    out.occ[n + i] = i < nbeta ? 1.0 : 0.0;
    out.energy[n + i] = w.energy[i];
    out.spin[n + i] = Spin::Beta;
  }
  return out;
}

inline bool excitation_rohf(const std::vector<ExcitationSpinBlock>& blocks) {
  return blocks.size() == 2 && blocks[0].offset == blocks[1].offset;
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
