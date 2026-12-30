#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <fstream>

#include "example_guard.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/io.hpp"

using namespace openmtf;

namespace {
bool has(const std::string& s, const std::string& t) {
  return s.find(t) != std::string::npos;
}
ExcitationData written(const std::string& name, const std::string& text) {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/" + name;
  std::ofstream(path) << text;
  return read_excitations(path);
}
}  // namespace

TEST_CASE("Hole-electron grid analysis matches Multiwfn 4-nitroaniline reference", "[excitation]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  HoleElectronOptions o;
  o.nthreads = 4;
  o.magnetic = o.coulomb = true;
  const auto r = hole_electron_analysis(w, ex, 1, o);
  CHECK(std::abs(r.transition_magnetic_dipole[0] - 0.043691) < 1e-6);
  CHECK(std::abs(r.transition_magnetic_dipole[1] + 0.593374) < 1e-6);
  REQUIRE(r.coulomb_hartree);
  CHECK(std::abs(*r.coulomb_hartree - 0.306977) < 1e-6);
  CHECK(has(r.report, "Coulomb attractive energy:    0.306977 a.u.  (    8.353267 eV )"));
  // Local and cross terms add up to the distribution, also where it is cut off at zero
  CHECK(((r.hole_local + r.hole_cross).cwiseMax(0.0) - r.hole).cwiseAbs().maxCoeff() < 1e-15);
  const double dvol = r.grid.dx * r.grid.dy * r.grid.dz;
  CHECK(std::abs(r.values("transdip-y").sum() * dvol - r.transition_dipole[1]) < 1e-9);
  CHECK(std::abs(r.values("cele").sum() * dvol - r.electron_integral) < 1e-9);
  for (const auto& name : hole_electron_grid_names())
    CHECK(r.values(name).size() == r.hole.size());
  CHECK(hole_electron_cube_name("transdip-x") == "transdipdens_x.cub");
  CHECK_THROWS_AS(r.values("transdip-w"), std::invalid_argument);
  o.magnetic = o.coulomb = false;
  CHECK_THROWS_AS(hole_electron_analysis(w, ex, 1, o).values("magdip-x"), std::invalid_argument);
}

TEST_CASE("Atom, fragment and basis contributions to hole and electron match Multiwfn", "[excitation]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  const std::vector<std::vector<int>> fragments{{1, 2, 3, 4, 5, 6, 7, 8, 9}, {10, 11, 12, 13, 14, 15, 16}};
  const auto a = hole_electron_atoms(w, hole_electron_mulliken(w, ex, 1), fragments);
  CHECK(has(a.report, "   14(N )  Hole:  3.51 %  Electron: 31.68 %  Overlap: 10.55 %  Diff.:  28.17 %"));
  CHECK(has(a.report, " #  1   Hole:  2.41 %  Electron: 18.97 %  Overlap:  6.76 %  Diff.:  16.56 %"));
  // Atom 6 has a negative hole contribution; the original leaves its overlap unassigned
  CHECK(a.atoms(5, 0) < 0);
  CHECK(a.atoms(5, 2) == 0.0);
  const auto h = hole_electron_hirshfeld(w, ex, 1, 4);
  CHECK(std::abs(h.atom_hole.sum() - 1) < 1e-12);
  CHECK(std::abs(h.atom_hole[14] - 0.43872) < 1e-5);
  CHECK(std::abs(h.atom_electron[13] - 0.28943) < 1e-5);
  const auto b = hole_electron_basis(w, ex, 1);
  CHECK(has(b.report, "   160    D-1     14(N )   82      1.19 %      0.00 %      0.00 %     -1.19 %"));
  CHECK(has(b.report, "97.58 %     97.77 %                  0.19 %"));  // electron - hole, as in the column above
  CHECK(has(hole_electron_orbitals(w, ex, 1).report,
            " MO   37, Occ:   0.00000    Hole:    0.000 %    Electron:   95.760 %"));
}

TEST_CASE("Orbital contributions of unrestricted excitations are numbered within each spin", "[excitation]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/O2.fch");
  const auto ex = written("o2_he.txt",
                          "Excited State   1     0   6.0000\n   8A -> 10A   0.80000\n   7B ->  8B   0.60000\n"
                          "   7B <-  8B   0.10000\n\n");
  const auto m = hole_electron_orbitals(w, ex, 1);
  CHECK(has(m.report, " MO    8A, Occ:   1.00000    Hole:   64.000 %"));
  CHECK(has(m.report, " MO    7B, Occ:   1.00000    Hole:   35.000 %"));
  CHECK(std::abs(m.electron_sum - 0.99) < 1e-12);
}

TEST_CASE("Hole-electron analysis of a periodic system covers the cell", "[excitation]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/graphene.fch");
  const auto ex = written("graphene_he.txt",
                          "Excited State   1     1   5.0000\n    6 ->  7   0.60000\n    5 ->  7   0.25000\n"
                          "    5 ->  8  -0.20000\n    6 ->  9   0.15000\n    4 ->  7   0.10000\n    6 <-  7   0.08000\n"
                          "    5 <-  7   0.05000\n\n");
  const auto h = hole_electron_hirshfeld(w, ex, 1);
  CHECK(std::abs(h.hole_sum - 0.5341967) < 1e-7);
  CHECK(std::abs(h.electron_sum - 0.5359967) < 1e-7);
  const auto r = hole_electron_analysis(w, ex, 1);
  CHECK(std::abs(r.hole_integral - 0.520452) < 1e-6);
  CHECK(std::abs(hole_electron_basis(w, ex, 1).electron_sum - 2.334001) < 1e-6);
  HoleElectronOptions o;
  o.coulomb = true;
  CHECK_THROWS_AS(hole_electron_analysis(w, ex, 1, o), std::invalid_argument);
}

TEST_CASE("ROHF hole-electron analysis combines shared spatial orbitals", "[excitation][rohf]") {
  const auto w = read_wavefunction(OPENMTF_TEST_DATA_DIR "/rohf_o2.mwfn");
  const auto ex = read_excitations(OPENMTF_TEST_DATA_DIR "/rohf_o2_excited.txt");
  HoleElectronOptions o;
  o.nthreads = 2;
  const auto r = hole_electron_analysis(w, ex, 1, o);
  CHECK(std::abs(r.hole_integral - 1.0) < 1e-3);
  CHECK(std::abs(r.electron_integral - 1.0) < 5e-3);
  CHECK(r.transition_density.allFinite());
  CHECK(std::abs(r.transition_integral) < 1e-3);
  CHECK(((r.hole_local + r.hole_cross).cwiseMax(0.0) - r.hole).cwiseAbs().maxCoeff() < 1e-14);
  CHECK(((r.electron_local + r.electron_cross).cwiseMax(0.0) - r.electron).cwiseAbs().maxCoeff() < 1e-14);
}

TEST_CASE("Spin-flip hole-electron analysis has zero transition density", "[excitation][spinflip]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/O2.fch");
  const auto ex = read_excitations(OPENMTF_TEST_DATA_DIR "/spinflip_o2_excited.txt");
  HoleElectronOptions o;
  o.nthreads = 2;
  const auto r = hole_electron_analysis(w, ex, 1, o);
  CHECK(std::abs(r.hole_integral - 1.0) < 1e-3);
  CHECK(std::abs(r.electron_integral - 1.0) < 5e-3);
  CHECK(r.transition_density.isZero(0.0));
  CHECK(r.transition_integral == 0.0);
  const int nb = w.basis->nbasis();
  const double expected = (w.energy[size_t(nb + 9)] - w.energy[size_t(7)]) * 27.2113838;
  CHECK(std::abs(r.ghost_first_ev - expected) < 1e-10);
}
