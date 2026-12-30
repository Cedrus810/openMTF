#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <fstream>

#include "example_guard.hpp"
#include "openmtf/spectrum.hpp"

using namespace openmtf;

TEST_CASE("Plain-text spectrum Lorentzian broadening matches the analytic peak", "[spectrum]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/spectrum_plain.txt";
  {
    std::ofstream out(path);
    out << "1\n2\n100 1 10\n";
  }
  const auto data = read_spectrum(path, SpectrumType::IR);
  REQUIRE(data.lines.size() == 1);
  CHECK(data.program == SpectrumProgram::PlainText);
  CHECK(std::abs(data.lines[0].position - 100.0) < 1e-12);
  CHECK(std::abs(data.lines[0].strength - 1.0) < 1e-12);
  CHECK(std::abs(data.lines[0].fwhm - 10.0) < 1e-12);

  SpectrumOptions options;
  options.broadening = BroadeningFunction::Lorentzian;
  options.scale = 2.0;
  options.npoints = 3;
  options.auto_range = false;
  options.xlow = 90.0;
  options.xhigh = 110.0;
  const auto result = compute_spectrum(data, options);
  CHECK(std::abs(result.y[1] - 2.0 * 0.5 / std::acos(-1.0) * 10.0 / 25.0) < 1e-14);
  CHECK(result.curve_text.find("   90.00000") != std::string::npos);
  CHECK(result.curve_text.find("E") != std::string::npos);
  CHECK(result.line_text.ends_with(" \n"));
}

TEST_CASE("Plain-text spectrum accepts simple two-column data", "[spectrum]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/spectrum_columns.txt";
  {
    std::ofstream out(path);
    out << "100 1.0\n200 2.0\n";
  }
  const auto data = read_spectrum(path, SpectrumType::IR);
  REQUIRE(data.lines.size() == 2);
  CHECK(std::abs(data.lines[0].position - 100.0) < 1e-12);
  CHECK(std::abs(data.lines[1].strength - 2.0) < 1e-12);
}

TEST_CASE("Gaussian IR spectrum matches Multiwfn NH3BF3 reference", "[spectrum]") {
  require_examples();
  const auto data = read_spectrum(OPENMTF_EXAMPLES_DIR "/spectra/NH3BF3_freq.out", SpectrumType::IR);
  REQUIRE(data.program == SpectrumProgram::Gaussian);
  REQUIRE(data.lines.size() == 18);
  CHECK(std::abs(data.lines.front().position - 131.4514) < 1e-10);
  CHECK(std::abs(data.lines.front().strength - 0.0001) < 1e-10);
  CHECK(std::abs(data.lines.back().position - 3577.9697) < 1e-10);
  CHECK(std::abs(data.lines.back().strength - 37.4829) < 1e-10);

  auto options = default_spectrum_options(SpectrumType::IR);
  options.npoints = 1001;
  options.auto_range = false;
  options.xlow = 0.0;
  options.xhigh = 4000.0;
  const auto result = compute_spectrum(data, options);
  CHECK(std::abs(result.y[0] - 1.92105107e-1) < 5e-9);
  CHECK(std::abs(result.y[500] - 3.65824312e-1) < 5e-9);
  CHECK(std::abs(result.y[1000] - 8.16838632e-2) < 5e-9);
}

TEST_CASE("Gaussian UV-Vis spectrum matches Multiwfn 4-nitroaniline reference", "[spectrum]") {
  require_examples();
  const auto data = read_spectrum(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out", SpectrumType::UVVis);
  REQUIRE(data.program == SpectrumProgram::Gaussian);
  REQUIRE(data.lines.size() == 3);
  CHECK(std::abs(data.lines[0].position - 4.0557) < 1e-12);
  CHECK(std::abs(data.lines[1].strength - 0.3372) < 1e-12);

  auto options = default_spectrum_options(SpectrumType::UVVis);
  options.unit = SpectrumUnit::Ev;
  options.npoints = 1001;
  options.auto_range = false;
  options.xlow = 2.0;
  options.xhigh = 8.0;
  const auto result = compute_spectrum(data, options);
  CHECK(std::abs(result.y[0] - 1.25246808e-10) < 5e-18);
  CHECK(std::abs(result.y[500] - 5.20630923e2) < 5e-7);
  CHECK(std::abs(result.y[1000] - 1.01136305e-31) < 5e-39);
}

TEST_CASE("ORCA UV-Vis spectrum reader loads the absorption table", "[spectrum]") {
  require_examples();
  const auto data = read_spectrum(OPENMTF_EXAMPLES_DIR "/excit/g_factor/TDDFT_S0geom_ORCA.out", SpectrumType::UVVis);
  REQUIRE(data.program == SpectrumProgram::Orca);
  REQUIRE(data.lines.size() == 30);
  CHECK(std::abs(data.lines[0].position - 3.649183) < 1e-5);
  CHECK(std::abs(data.lines[0].strength - 0.002576269) < 1e-12);
}

TEST_CASE("Gaussian Raman VCD ECD and ROA readers load their strength tables", "[spectrum]") {
  require_examples();
  const auto raman = read_spectrum(OPENMTF_EXAMPLES_DIR "/spectra/2-methyloxirane_Raman.out", SpectrumType::Raman);
  REQUIRE(raman.lines.size() == 24);
  CHECK(std::abs(raman.lines[0].strength - 0.1552) < 1e-12);

  const auto vcd = read_spectrum(OPENMTF_EXAMPLES_DIR "/spectra/S-methyloxirane_VCD.out", SpectrumType::VCD);
  REQUIRE(vcd.lines.size() == 24);
  CHECK(std::abs(vcd.lines[0].strength - -3.8548) < 1e-12);

  const auto ecd = read_spectrum(OPENMTF_EXAMPLES_DIR "/spectra/Asn_TDDFT.out", SpectrumType::ECD, 2);
  REQUIRE(ecd.lines.size() == 30);
  CHECK(std::abs(ecd.lines[0].strength - 13.0085) < 1e-12);

  const auto roa = read_spectrum(OPENMTF_EXAMPLES_DIR "/spectra/S-methyloxirane_ROA.out", SpectrumType::ROA, 2, 2, 1);
  REQUIRE(roa.lines.size() == 24);
  CHECK(std::abs(roa.lines[0].strength - -0.245) < 1e-12);
}

TEST_CASE("Pseudo-Voigt spectrum is the weighted Lorentzian/Gaussian sum", "[spectrum]") {
  SpectrumData data;
  data.type = SpectrumType::IR;
  data.lines.push_back({1, 100.0, 2.0, 10.0});
  SpectrumOptions lorentz;
  lorentz.broadening = BroadeningFunction::Lorentzian;
  lorentz.scale = 3.0;
  lorentz.npoints = 11;
  lorentz.auto_range = false;
  lorentz.xlow = 80.0;
  lorentz.xhigh = 120.0;
  SpectrumOptions gaussian = lorentz;
  gaussian.broadening = BroadeningFunction::Gaussian;
  SpectrumOptions pseudo = lorentz;
  pseudo.broadening = BroadeningFunction::PseudoVoigt;
  pseudo.gaussian_weight = 0.3;
  const auto a = compute_spectrum(data, lorentz);
  const auto b = compute_spectrum(data, gaussian);
  const auto c = compute_spectrum(data, pseudo);
  for (int i = 0; i < c.y.size(); ++i)
    CHECK(std::abs(c.y[i] - (0.7 * a.y[i] + 0.3 * b.y[i])) < 1e-14);
}

TEST_CASE("Gaussian NMR reader loads isotropic shielding tensors", "[spectrum]") {
  require_examples();
  const auto data = read_spectrum(OPENMTF_EXAMPLES_DIR "/spectra/NMR/Acetaldehyde.out", SpectrumType::NMR);
  REQUIRE(data.program == SpectrumProgram::Gaussian);
  REQUIRE(data.lines.size() == 7);
  CHECK(data.lines[0].label == "C");
  CHECK(data.lines[0].atom_index == 1);
  CHECK(std::abs(data.lines[0].position - 157.2138) < 1e-12);
  CHECK(std::abs(data.lines[1].position - 29.0931) < 1e-12);
  CHECK(std::abs(data.lines[5].position - -316.3933) < 1e-12);
}

TEST_CASE("Plain-text NMR reader accepts element shielding pairs", "[spectrum]") {
  require_examples();
  const auto data = read_spectrum(OPENMTF_EXAMPLES_DIR "/spectra/NMR/general.txt", SpectrumType::NMR);
  REQUIRE(data.program == SpectrumProgram::PlainText);
  REQUIRE(data.lines.size() == 19);
  CHECK(data.lines.front().label == "N");
  CHECK(std::abs(data.lines.front().position - 212.213) < 1e-12);
  CHECK(std::abs(data.lines.back().position - 28.562) < 1e-12);
}

TEST_CASE("Plain-text NMR reader accepts indexed element shielding triples", "[spectrum]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/spectrum_nmr_indexed.txt";
  {
    std::ofstream out(path);
    out << "1 C 12.3456\n2 H 1.2345\n";
  }
  const auto data = read_spectrum(path, SpectrumType::NMR);
  REQUIRE(data.lines.size() == 2);
  CHECK(data.lines[0].atom_index == 1);
  CHECK(data.lines[0].label == "C");
  CHECK(std::abs(data.lines[0].position - 12.3456) < 1e-12);
  CHECK(data.lines[1].atom_index == 2);
}

TEST_CASE("NMR spectrum merges degenerate terms and applies reference shifts", "[spectrum]") {
  SpectrumData data;
  data.type = SpectrumType::NMR;
  data.lines.push_back({1, 100.0, 1.0, 0.2, "C", 1});
  data.lines.push_back({2, 100.02, 1.0, 0.2, "C", 2});
  data.lines.push_back({3, 30.0, 1.0, 0.02, "H", 3});
  auto options = default_spectrum_options(SpectrumType::NMR);
  options.nmr_element = "C";
  options.nmr_shift_mode = 1;
  options.nmr_reference = 186.8707;
  options.auto_range = false;
  options.xlow = 84.8707;
  options.xhigh = 88.8707;
  options.npoints = 3;
  const auto result = compute_spectrum(data, options);
  REQUIRE(result.data.lines.size() == 1);
  CHECK(result.data.lines[0].atom_indices == std::vector<int>{1, 2});
  CHECK(std::abs(result.data.lines[0].position - 86.8707) < 1e-12);
  CHECK(std::abs(result.data.lines[0].strength - 2.0) < 1e-12);
  const double peak = 2.0 * 0.5 / std::acos(-1.0) * 0.2 / (0.25 * 0.2 * 0.2);
  CHECK(std::abs(result.y[1] - peak) < 1e-12);
}

TEST_CASE("Directional UV-Vis uses Gaussian transition dipole components", "[spectrum]") {
  require_examples();
  const auto data = read_spectrum(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out", SpectrumType::UVVis);
  REQUIRE(data.lines.size() == 3);
  REQUIRE(data.lines[1].has_transition_dipole);
  CHECK(std::abs(data.lines[1].transition_dipole[1] - -1.7940) < 1e-12);
  auto options = default_spectrum_options(SpectrumType::UVVis);
  options.uv_direction = 2;
  const auto result = compute_spectrum(data, options);
  const double expected = 2.0 / 3.0 * 1.7940 * 1.7940 * data.lines[1].position / 27.2113838;
  CHECK(std::abs(result.data.lines[1].strength - expected) < 1e-12);
}

TEST_CASE("Individual transition contributions sum to the total curve", "[spectrum]") {
  SpectrumData data;
  data.type = SpectrumType::IR;
  data.lines.push_back({1, 100.0, 1.0, 10.0});
  data.lines.push_back({2, 140.0, 0.5, 8.0});
  SpectrumOptions options;
  options.auto_range = false;
  options.xlow = 80.0;
  options.xhigh = 160.0;
  options.npoints = 17;
  options.individual_contributions = true;
  const auto result = compute_spectrum(data, options);
  REQUIRE(result.contributions.rows() == 17);
  REQUIRE(result.contributions.cols() == 2);
  for (int i = 0; i < result.y.size(); ++i)
    CHECK(std::abs(result.y[i] - result.contributions.row(i).sum()) < 1e-14);
  CHECK(result.contribution_text.find("E") != std::string::npos);
}

TEST_CASE("Individual contribution threshold filters columns", "[spectrum]") {
  SpectrumData data;
  data.type = SpectrumType::IR;
  data.lines.push_back({1, 100.0, 1.0, 10.0});
  data.lines.push_back({2, 140.0, 0.5, 8.0});
  SpectrumOptions options;
  options.auto_range = false;
  options.xlow = 80.0;
  options.xhigh = 160.0;
  options.npoints = 5;
  options.individual_contributions = true;
  options.contribution_threshold = 0.6;
  const auto result = compute_spectrum(data, options);
  REQUIRE(result.contributions.cols() == 1);
  REQUIRE(result.contribution_indices == std::vector<int>{1});
}

TEST_CASE("Mixed spectra produce weighted total and individual curves", "[spectrum]") {
  SpectrumData a, b;
  a.type = b.type = SpectrumType::IR;
  a.lines.push_back({1, 100.0, 1.0, 10.0});
  b.lines.push_back({1, 140.0, 2.0, 8.0});
  SpectrumOptions options;
  options.auto_range = false;
  options.xlow = 80.0;
  options.xhigh = 160.0;
  options.npoints = 17;
  const auto mixed = compute_mixed_spectrum({a, b}, {0.25, 0.75}, options);
  REQUIRE(mixed.curves.size() == 2);
  for (int i = 0; i < mixed.total.y.size(); ++i)
    CHECK(std::abs(mixed.total.y[i] - (0.25 * mixed.curves[0][i] + 0.75 * mixed.curves[1][i])) < 1e-14);
  CHECK(mixed.curve_all_text.find("E") != std::string::npos);
}

TEST_CASE("Mixed NMR spectra average shielding by atom", "[spectrum]") {
  SpectrumData a, b;
  a.type = b.type = SpectrumType::NMR;
  a.lines.push_back({1, 100.0, 1.0, 0.2, "C", 1});
  b.lines.push_back({1, 120.0, 1.0, 0.2, "C", 1});
  SpectrumOptions options = default_spectrum_options(SpectrumType::NMR);
  options.auto_range = false;
  options.xlow = 90.0;
  options.xhigh = 130.0;
  options.npoints = 5;
  const auto mixed = compute_mixed_spectrum({a, b}, {0.25, 0.75}, options);
  CHECK(std::abs(mixed.total.data.lines[0].position - 115.0) < 1e-12);
  REQUIRE(mixed.curves.size() == 2);
}

TEST_CASE("ORCA NMR reader loads nucleus element shielding table", "[spectrum]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/spectrum_orca_nmr.out";
  {
    std::ofstream out(path);
    out << "O   R   C   A\n"
        << "  Nucleus  Element\n"
        << "  --------  ------\n"
        << "  ---------------\n"
        << "  0  C  12.3456\n"
        << "  1  H   1.2345\n\n";
  }
  const auto data = read_spectrum(path, SpectrumType::NMR);
  REQUIRE(data.program == SpectrumProgram::Orca);
  REQUIRE(data.lines.size() == 2);
  CHECK(data.lines[0].atom_index == 1);
  CHECK(data.lines[0].label == "C");
  CHECK(std::abs(data.lines[0].position - 12.3456) < 1e-12);
}

TEST_CASE("BDF NMR reader loads isotropic shielding constants", "[spectrum]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/spectrum_bdf_nmr.out";
  {
    std::ofstream out(path);
    out << " BDF \n"
        << "Number of atoms\n"
        << "Number of atoms: 2\n"
        << "Nuclear Magnetic shielding result in PPM\n"
        << "NMR shielding tensor and constant of nucleus\n"
        << "atom C\n"
        << "NMR shielding tensor and constant of nucleus\n"
        << "atom H\n"
        << "Isotropic/anisotropic constant by atom order\n"
        << "header\n"
        << "12.3456 1.0\n"
        << "1.2345 2.0\n";
  }
  const auto data = read_spectrum(path, SpectrumType::NMR);
  REQUIRE(data.program == SpectrumProgram::Bdf);
  REQUIRE(data.lines.size() == 2);
  CHECK(data.lines[0].label == "C");
  CHECK(std::abs(data.lines[0].position - 12.3456) < 1e-12);
  CHECK(data.lines[1].label == "H");
}

TEST_CASE("CP2K NMR reader loads isotropic shielding entries", "[spectrum]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/spectrum_cp2k_nmr.data";
  {
    std::ofstream out(path);
    out << "CP2K|\n"
        << "Shielding atom at atomic positions\n"
        << "1 C\n"
        << "ISOTROPY = 12.3456\n"
        << "2 H\n"
        << "ISOTROPY = 1.2345\n";
  }
  const auto data = read_spectrum(path, SpectrumType::NMR);
  REQUIRE(data.program == SpectrumProgram::Cp2k);
  REQUIRE(data.lines.size() == 2);
  CHECK(data.lines[0].label == "C");
  CHECK(std::abs(data.lines[0].position - 12.3456) < 1e-12);
  CHECK(data.lines[1].label == "H");
}
