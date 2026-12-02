#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <fstream>

#include "openmtf/elements.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/io.hpp"
#include "openmtf/intgrid.hpp"
#include "wfn_writer.hpp"

using namespace openmtf;
static const std::string kTmp = OPENMTF_TEST_TMPDIR;

TEST_CASE("plane ESP dispatches old and LIBRETA electronic codes", "[grids]") {
  const std::string f = kTmp + "/plane_esp.wfn";
  write_wfn(f, {{"He", 0.0, 0.0, 0.0, 2.0}}, {{1, 1, 1.2}}, {{2.0, -0.5, {0.7}}});
  const auto w = read_wavefunction(f);
  const PlaneSpec p = plane_vectors({0.4, -0.3, 0.2}, {0.1, 0.0, 0.0}, {0.0, 0.1, 0.0}, 2, 2);
  for (auto code : {EspCode::Old, EspCode::Libreta}) {
    FuncParams par;
    par.esp_code = code;
    const auto got = evaluate_plane_esp(w, p, code);
    const auto ref = evaluate(w, Func::EspTotal, plane_points(p), par);
    CHECK((got - ref).cwiseAbs().maxCoeff() < 1e-12);
  }
}

TEST_CASE("integration reports running accumulated values and ELF extras", "[intgrid]") {
  const std::string f = kTmp + "/integrate_two.wfn";
  write_wfn(f, {{"He", 0.0, 0.0, 0.0, 2.0}, {"He", 3.0, 0.0, 0.0, 2.0}},
            {{1, 1, 1.2}, {1, 1, 1.2}}, {{2.0, -0.5, {0.7, 0.7}}});
  const auto w = read_wavefunction(f);
  MolecularGrid g;
  g.atom = {0, 1};
  g.pts = {{0.5, 0.2, -0.3}, {-0.4, 0.6, 0.1}};
  g.w_grid = {0.25, 0.5};
  g.w_becke = {0.75, 0.25};
  for (auto fn : {Func::Rho, Func::ELF, Func::LOL}) {
    const auto v = evaluate(w, fn, g.pts);
    const double first = v(0) * g.w_becke[0] * g.w_grid[0];
    const double total = first + v(1) * g.w_becke[1] * g.w_grid[1];
    const IntegralResult r = integrate(w, fn, g);
    REQUIRE(r.accumulated.size() == 2);
    CHECK(r.accumulated[0] == first);
    CHECK(r.accumulated[1] == total);
    CHECK(r.total == total);
    CHECK(r.per_atom[0] == first);
    CHECK(r.per_atom[1] == total - first);
    if (fn != Func::Rho) {
      CHECK(std::isfinite(r.elf_sqr));
      CHECK(std::isfinite(r.elf_sqr_r2));
    }
  }
}

TEST_CASE("cube headers consume one record and accept Fortran real spellings", "[grids]") {
  const std::string f = kTmp + "/cube_header_extra.cub";
  {
    std::ofstream o(f);
    o << "title one\ntitle two\n"
         " 1 0D0 0.0 0.0 99\n"
         " 2 1D0 0.0 0.0 99\n"
         " 1 0.0 1D0 0.0 99\n"
         " 2 0.0 0.0 1D0 99\n"
         " 1 1.0D0 0.0 0.0 0.0 99\n"
         "1.0D-05 2.0-100 3.0D+00 4.0\n";
  }
  const Cube c = read_cube(f);
  REQUIRE(c.atoms.size() == 1);
  CHECK(c.atoms[0].Z == 1);
  CHECK(c.atoms[0].nuclear_charge == 1.0);
  CHECK(c.nx == 2);
  CHECK(c.nz == 2);
  CHECK(c.values[0] == 1.0e-5);
  CHECK(c.values[2] == 2.0e-100);
  CHECK(c.values[1] == 3.0);
  CHECK(c.values[3] == 4.0);
}

TEST_CASE("cube falls back to CP2K fixed-width packed fields", "[grids]") {
  const std::string f = kTmp + "/cube_cp2k.cub";
  {
    std::ofstream o(f);
    o << "title one\ntitle two\n"
         " 1 0.0 0.0 0.0\n"
         " 2 1.0 0.0 0.0\n"
         " 1 0.0 1.0 0.0\n"
         " 2 0.0 0.0 1.0\n"
         " 1 1.0 0.0 0.0 0.0\n";
    o << "  1.00000E+00 -2.00000E+00\n";
    o << "  3.00000E+00 -4.00000E+00\n";
    o << "  5.00000E+00 -6.00000E+00\n";
    o << "  7.00000E+00 -8.00000E+00\n";
  }
  const Cube c = read_cube(f);
  CHECK(c.values[0] == 1.0);
  CHECK(c.values[2] == -2.0);
  CHECK(c.values[1] == 3.0);
  CHECK(c.values[3] == -4.0);
}

TEST_CASE("plane type 8 fits and offsets a parallel plane", "[grids]") {
  Wavefunction w;
  w.atoms = {{6, "C", 6.0, {-1.0, -1.0, 0.0}}, {6, "C", 6.0, {1.0, -1.0, 0.0}},
             {6, "C", 6.0, {1.0, 1.0, 0.0}}, {6, "C", 6.0, {-1.0, 1.0, 0.0}}};
  const PlaneSpec p = plane_parallel(w, {0, 1, 2, 3}, 1.0, 5.5, 10, 12);
  CHECK(p.type == 5);
  CHECK(p.n1 == 10);
  CHECK(p.n2 == 12);
  const auto pts = plane_points(p);
  CHECK(pts.size() == 120);
  for (const auto& x : pts) CHECK(std::abs(x[2] - 1.0 / kBohrToAngstrom) < 1e-12);
  CHECK_THROWS(plane_parallel(w, {0}, 1.0, 5.5, 10, 12));
}
