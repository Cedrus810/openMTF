#include <catch2/catch_test_macros.hpp>
#include <fstream>

#include "openmtf/modwfn.hpp"

using namespace openmtf;

namespace {

Wavefunction sp_wavefunction(WfnKind kind = WfnKind::RestrictedSD) {
  Wavefunction w;
  w.kind = kind;
  w.basis = BasisSet{};
  Shell s;
  s.center = 0;
  s.l = 0;
  s.pure = false;
  s.exps = {1.0};
  s.coefs = {1.0};
  s.cart_types = {1};
  Shell p;
  p.center = 0;
  p.l = 1;
  p.pure = false;
  p.exps = {1.0};
  p.coefs = {1.0};
  p.cart_types = {2, 3, 4};
  w.basis->shells = {s, p};
  return w;
}

void write_orca(const std::string& path) {
  std::ofstream out(path);
  out << "O   R   C   A\n"
      << "Fock matrix for operator 0\n"
      << "     1     2     3     4\n"
      << "  1  1.0 2.0 3.0 4.0\n"
      << "  2  2.0 5.0 6.0 7.0\n"
      << "  3  3.0 6.0 8.0 9.0\n"
      << "  4  4.0 7.0 9.0 10.0\n";
}

void write_orca_unrestricted(const std::string& path) {
  write_orca(path);
  std::ofstream out(path, std::ios::app);
  out << "Fock matrix for operator 1\n"
      << "     1     2     3     4\n"
      << "  1  11.0 12.0 13.0 14.0\n"
      << "  2  12.0 15.0 16.0 17.0\n"
      << "  3  13.0 16.0 18.0 19.0\n"
      << "  4  14.0 17.0 19.0 20.0\n";
}

}  // namespace

TEST_CASE("ORCA Fock reader parses and reorders P shells", "[modwfn]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/orca_fock.out";
  write_orca(path);
  const auto w = sp_wavefunction();
  const auto f = load_fock_file(w, path);
  REQUIRE(f.alpha.rows() == 4);
  CHECK(f.alpha(0, 0) == 1.0);
  CHECK(f.alpha(1, 1) == 8.0);   // old px, index 2
  CHECK(f.alpha(2, 2) == 10.0);  // old py, index 3
  CHECK(f.alpha(3, 3) == 5.0);   // old pz, index 1
  CHECK(f.alpha(1, 2) == 9.0);
  CHECK(f.alpha(1, 3) == 6.0);
}

TEST_CASE("ORCA Fock reader loads both spin operators", "[modwfn]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/orca_fock_u.out";
  write_orca_unrestricted(path);
  const auto w = sp_wavefunction(WfnKind::UnrestrictedSD);
  const auto f = load_fock_file(w, path);
  CHECK(f.alpha(1, 1) == 8.0);
  CHECK(f.beta(1, 1) == 18.0);
  CHECK(f.beta(1, 3) == 16.0);
}

TEST_CASE("CP2K CSR Fock reader parses and reorders P shells", "[modwfn]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/cp2k_fock.csr";
  {
    std::ofstream out(path);
    out << "1 1 1.0\n1 2 2.0\n1 3 3.0\n1 4 4.0\n"
        << "2 2 5.0\n2 3 6.0\n2 4 7.0\n"
        << "3 3 8.0\n3 4 9.0\n4 4 10.0\n";
  }
  const auto w = sp_wavefunction();
  const auto f = load_fock_file(w, path);
  REQUIRE(f.alpha.rows() == 4);
  CHECK(f.alpha(0, 0) == 1.0);
  CHECK(f.alpha(1, 1) == 10.0);  // CP2K old X, index 2
  CHECK(f.alpha(2, 2) == 5.0);   // CP2K old Y, index 0 within P
  CHECK(f.alpha(3, 3) == 8.0);   // CP2K old Z, index 1 within P
  CHECK(f.alpha(1, 2) == 7.0);
  CHECK(f.alpha(1, 3) == 9.0);
}

TEST_CASE("CP2K CSR Fock reader accepts a separate beta matrix", "[modwfn]") {
  const std::string alpha = std::string(OPENMTF_TEST_TMPDIR) + "/cp2k_alpha.csr";
  const std::string beta = std::string(OPENMTF_TEST_TMPDIR) + "/cp2k_beta.csr";
  {
    std::ofstream out(alpha);
    out << "1 1 1.0\n1 2 2.0\n1 3 3.0\n1 4 4.0\n"
        << "2 2 5.0\n2 3 6.0\n2 4 7.0\n"
        << "3 3 8.0\n3 4 9.0\n4 4 10.0\n";
  }
  {
    std::ofstream out(beta);
    out << "1 1 11.0\n1 2 12.0\n1 3 13.0\n1 4 14.0\n"
        << "2 2 15.0\n2 3 16.0\n2 4 17.0\n"
        << "3 3 18.0\n3 4 19.0\n4 4 20.0\n";
  }
  const auto w = sp_wavefunction(WfnKind::UnrestrictedSD);
  const auto f = load_fock_file(w, alpha, nullptr, beta);
  CHECK(f.alpha(1, 1) == 10.0);
  CHECK(f.beta(1, 1) == 20.0);
  CHECK(f.beta(1, 3) == 19.0);
}
