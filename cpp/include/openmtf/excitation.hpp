// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#pragma once

#include <array>
#include <string>
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

enum class ExcitationProgram { Gaussian, Orca, PlainText, Gamess, Firefly, Bdf };
enum class ExcitationDirection { Forward = 1, Backward = 2 };

struct ExcitationTransition {
  int left = 0;   ///< 1-based orbital index within its spin block
  int right = 0;  ///< 1-based orbital index within its spin block
  double coefficient = 0.0;
  ExcitationDirection direction = ExcitationDirection::Forward;
  Spin left_spin = Spin::AlphaBeta;
  Spin right_spin = Spin::AlphaBeta;
};

struct ExcitationState {
  int index = 0;         ///< 1-based excited-state index
  int multiplicity = 0;  ///< 0 = undefined/open-shell reference
  double energy_ev = 0.0;
  double energy_hartree = 0.0;
  double wavelength_nm = 0.0;
  double oscillator_strength = 0.0;
  std::string label;
  std::array<double, 3> electric_dipole{};  ///< a.u.; ORCA absorption table when available
  std::vector<ExcitationTransition> transitions;
};

struct ExcitationData {
  ExcitationProgram program = ExcitationProgram::PlainText;
  std::string source_path;
  std::vector<ExcitationState> states;
};

/// Read Gaussian, ORCA, GAMESS-US, Firefly, BDF or Multiwfn plain-text excitation information. For Gaussian and ORCA
/// files with repeated excitation sections the last section is used, for GAMESS-US and Firefly the first, matching
/// Multiwfn. Orbital indices remain 1-based; spin suffixes are kept explicitly. Closed-shell coefficients are
/// normalized to 0.5 as in Gaussian. BDF states are numbered in the order printed; with symmetry their orbitals are
/// renumbered by energy using the active orbital list of the output.
ExcitationData read_excitations(const std::string& path);

/// "gaussian", "orca", "gamess", "firefly", "bdf" or "plain_text".
const char* excitation_program_name(ExcitationProgram program);

/// Multiwfn-style summary of state energies, multiplicities and numbers of MO pairs.
std::string format_excitation_summary(const ExcitationData& data);

}  // namespace openmtf
