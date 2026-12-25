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
