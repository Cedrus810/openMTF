#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <fstream>

#include "example_guard.hpp"
#include "openmtf/dos.hpp"

using namespace openmtf;

namespace {
std::string write_file(const std::string& name, const std::string& text) {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/" + name;
  std::ofstream(path) << text;
  return path;
}
bool has(const std::string& s, const std::string& t) {
  return s.find(t) != std::string::npos;
}
}  // namespace

TEST_CASE("DOS level files keep their unit and widths and can be read back", "[dos]") {
  const auto in = read_dos_input(write_file("dos_ev.txt", "2 4\n-10 2 1 0.5\n1 0 2 0.4\n"));
  CHECK(in.ev);
  const auto r = compute_dos(in);
  CHECK(r.unit == DosUnit::Ev);
  CHECK(r.fwhm == std::vector<double>{0.5, 0.4});  // the original divides them by 27.2114
  CHECK(std::abs(r.energy[0] + 10) < 1e-12);
  const auto again = compute_dos(read_dos_input(write_file("dos_ev2.txt", r.levels_text)));
  CHECK(again.curve_text == r.curve_text);
  CHECK_THROWS_AS(read_dos_input(write_file("dos_bad.txt", "2 1\n-1 2\n")), std::runtime_error);
}

TEST_CASE("DOS overrides, shift and invalid options", "[dos]") {
  const auto in = read_dos_input(write_file("dos_au.txt", "3 1\n-0.5 2\n-0.3 2\n0.1 0\n"));
  DosOptions o;
  o.overrides = {dos_override_from_string("energy:2:-0.25"), dos_override_from_string("strength:1,3:2")};
  o.shift_homo = true;
  const auto r = compute_dos(in, o);
  CHECK(std::abs(r.energy[1]) < 1e-15);
  CHECK(std::abs(r.energy[0] + 0.25) < 1e-15);
  CHECK(r.strength == std::vector<double>{2, 1, 2});
  CHECK(std::abs(r.xlow + 0.55) < 1e-15);
  CHECK_THROWS_AS(dos_override_from_string("energy:2"), std::invalid_argument);
  CHECK_THROWS_AS(dos_override_from_string("mass:2:1"), std::invalid_argument);
  o.spin = DosSpin::Beta;
  CHECK_THROWS_AS(compute_dos(in, o), std::invalid_argument);
  CHECK_THROWS_AS(compute_cohp(in), std::invalid_argument);
}

TEST_CASE("PDOS and OPDOS match Multiwfn acetamide reference", "[dos]") {
  require_examples();
  const auto in = read_dos_input(OPENMTF_EXAMPLES_DIR "/CH3CONH2.fch");
  DosOptions o;
  o.atom_fragments = {{1}, {2, 3}};
  const auto r = compute_dos(in, o);
  CHECK(has(r.report, " Center of TDOS:   -0.238361 a.u.\n"));
  CHECK(has(r.report, " Center of PDOS  1:   -0.450775 a.u.\n"));
  CHECK(has(r.report, " Center of PDOS  2:   -0.059290 a.u.\n"));
  CHECK(r.opdos.size() == 3000);
  // All curves of a pseudo-Voigt function mix the two parts in the same way (the original only did so for the TDOS)
  o.gaussian_weight = 0.3;
  auto curve = [&](BroadeningFunction b) {
    o.broadening = b;
    return compute_dos(in, o);
  };
  const auto l = curve(BroadeningFunction::Lorentzian), g = curve(BroadeningFunction::Gaussian),
             v = curve(BroadeningFunction::PseudoVoigt);
  CHECK((v.tdos - 0.7 * l.tdos - 0.3 * g.tdos).cwiseAbs().maxCoeff() < 1e-10);
  CHECK((v.pdos - 0.7 * l.pdos - 0.3 * g.pdos).cwiseAbs().maxCoeff() < 1e-10);
  CHECK((v.opdos - 0.7 * l.opdos - 0.3 * g.opdos).cwiseAbs().maxCoeff() < 1e-10);
}

TEST_CASE("COHP matches Multiwfn acetamide reference", "[dos]") {
  require_examples();
  const auto in = read_dos_input(OPENMTF_EXAMPLES_DIR "/CH3CONH2.fch");
  DosOptions o;
  o.atom_fragments = {{1}, {2, 3}};
  const auto r = compute_cohp(in, o);
  CHECK(has(r.report, " Sum of COHP of occupied levels:           -9.7130 eV\n"));
  CHECK(has(r.report, " Sum of COHP of unoccupied levels:        260.8589 eV\n"));
  o.unit = DosUnit::Hartree;
  CHECK_THROWS_AS(compute_cohp(in, o), std::invalid_argument);
}

TEST_CASE("Degenerate MO-PDOS matches Multiwfn N2 reference", "[dos]") {
  require_examples();
  const auto in = read_dos_input(OPENMTF_EXAMPLES_DIR "/N2.fch");
  DosOptions o;
  o.degeneracy_ev = 0.01;
  o.mo_fragments = {{1, 2, 3, 4, 5}, {6, 7, 8, 9, 10, 11, 12}};
  const auto r = compute_dos(in, o);
  CHECK(has(r.report, " Center of PDOS  1:   -0.516600 a.u.\n"));
  CHECK(has(r.report, " Center of PDOS  2:   -0.231869 a.u.\n"));
  CHECK(r.line_tdos.maxCoeff() == 2);
}

TEST_CASE("Photoelectron spectrum uses the occupied levels of both spins", "[dos]") {
  require_examples();
  const auto in = read_dos_input(OPENMTF_EXAMPLES_DIR "/O2.fch");
  PesOptions p;
  p.xhigh = 40;
  const auto r = compute_pes(in, p);
  CHECK(r.binding_energy.size() == 16);
  CHECK(r.y.size() == 3000);
  p.xhigh = 1;
  CHECK_THROWS_AS(compute_pes(in, p), std::invalid_argument);
}
