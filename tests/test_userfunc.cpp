// User-defined real-space functions (function 100, iuserfunc) and the energetic information project (main menu 2000).
// Reference values: official Multiwfn 2026.11.29 binary, single-threaded (experiments/2026-12-29_P2R_userfunc).
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "example_guard.hpp"
#include "openmtf/io.hpp"
#include "openmtf/orbtools.hpp"
#include "openmtf/otherfunc.hpp"
#include "openmtf/point_report.hpp"
#include "openmtf/realspace.hpp"
#include "userfunc.hpp"

using namespace openmtf;

namespace {

const std::string kExamples = OPENMTF_EXAMPLES_DIR "/";
using Table = std::vector<std::pair<int, double>>;

double user(const Wavefunction& w, int id, const Vec3& p, const std::vector<std::string>& settings = {}) {
  FuncParams par;
  par.user.id = id;
  for (const auto& s : settings)
    set_user_parameter(par, s);
  return evaluate(w, Func::User, std::span<const Vec3>(&p, 1), par)(0);
}

/// One unit of the last digit printed by the original (E20.10)
bool close(double value, double reference) {
  return std::abs(value - reference) <= std::pow(10.0, std::floor(std::log10(std::abs(reference))) - 9);
}
bool close(double value, double reference, double relative) {
  return std::abs(value - reference) <= relative * std::abs(reference);
}

const Vec3 kWater{0.31, 0.22, 0.095257}, kMethyl{0.31, 0.22, -0.13}, kBorane{0.31, 0.22, 0.21845};

}  // namespace

TEST_CASE("user-defined functions reproduce the original", "[userfunc]") {
  require_examples();
  const Wavefunction water = read_wavefunction(kExamples + "H2O.fch"),
                     methyl = read_wavefunction(kExamples + "EI_BPI/CH3.fch"),
                     borane = read_wavefunction(kExamples + "COBH3_CCSD.wfn");
  const Table closed{
      {-2, 0.1590273181E+01},   {1, 0.8029648866E+00},    {4, -0.9660163725E+01},  {5, 0.6501084041E+01},
      {7, 0.9995451443E+01},    {8, 0.5292162320E+01},    {9, 0.1605929773E+00},   {10, -0.2614135062E+02},
      {11, -0.2063361022E+01},  {-11, -0.2079507347E+01}, {12, -0.3380258431E+02}, {13, 0.1499317716E+02},
      {14, -0.1254976575E+02},  {15, 0.1823707549E-01},   {16, 0.1723399882E+01},  {17, -0.1284838887E+01},
      {18, -0.5840092590E+00},  {19, 0.1181102570E+02},   {20, 0.9109509141E+00},  {24, -0.1043404316E+00},
      {25, 0.2845408425E+01},   {26, 0.6323334715E+01},   {27, -0.1634884450E+01}, {28, 0.3165518500E+01},
      {29, 0.4800402950E+01},   {30, 0.7458719452E-01},   {31, 0.1806545520E+00},  {33, -0.1038084172E+02},
      {34, -0.9596474261E+01},  {36, 0.1289505218E+01},   {37, 0.3597522383E+00},  {39, 0.8498841033E+01},
      {40, 0.6501084041E+01},   {41, -0.9659814277E+01},  {42, -0.1158347628E+03}, {43, 0.5965467561E+02},
      {44, -0.7253638514E+01},  {46, 0.4479151151E+02},   {47, -0.8698535720E+02}, {50, -0.7607335695E+00},
      {51, 0.5200867233E+02},   {52, -0.4171357244E+02},  {53, 0.1322693210E+02},  {54, 0.1175527347E+02},
      {56, 0.4141709645E+01},   {60, 0.1925663799E+02},   {68, -0.1364854185E+02}, {69, -0.6034058229E+01},
      {-69, 0.1598057035E+02},  {70, 0.4819981716E+00},   {79, 0.1696119914E+02},  {81, -0.4638957833E+01},
      {86, 0.4020724046E+01},   {92, 0.5583202944E+14},   {94, -0.4210895240E+07}, {95, 0.4017009981E-01},
      {96, 0.2839373564E+00},   {97, 0.1620537281E+00},   {98, -0.2437672565E+00}, {99, 0.5427526515E+01},
      {110, -0.1318151604E+02}, {115, 0.1681153031E+00},  {116, 0.2352975946E+01}, {118, 0.4299407283E-01},
      {802, 0.4859583985E+01},  {819, 0.3998469347E+02},  {820, 0.2703688408E+01}, {821, 0.2057789315E+00}};
  for (const auto& [id, reference] : closed) {
    const double v = user(water, id, kWater);
    CAPTURE(id, v, reference);
    CHECK(close(v, reference));
  }
  for (const auto& [id, reference] : Table{{45, 0.6994990745E+02}, {80, -0.5024205023E+03}, {103, 0.3631170245E+02}}) {
    const double v = user(water, id, kWater);  // finite differences of the original, same steps
    CAPTURE(id, v, reference);
    CHECK(close(v, reference, 1e-7));
  }
  for (const auto& [id, reference] : Table{{1, 0.7192127975E+00},
                                           {2, 0.6910717617E+00},
                                           {8, 0.4916912885E+01},
                                           {18, -0.6072525703E+00},
                                           {36, 0.9940553100E+00},
                                           {54, 0.1026689791E+02},
                                           {71, 0.5098916219E+01},
                                           {72, 0.3606647895E+01},
                                           {73, -0.2151143215E+01},
                                           {77, -0.3700720753E-02},
                                           {116, 0.5124215103E+01}}) {
    const double v = user(methyl, id, kMethyl);
    CAPTURE(id, v, reference);
    CHECK(close(v, reference));
  }
  for (const auto& [id, reference] : Table{{87, 0.2511974842E-01},
                                           {88, 0.1883592751E-01},
                                           {89, 0.6283820914E-02},
                                           {90, 0.1285525184E-01},
                                           {36, 0.8499315960E+00}}) {
    const double v = user(borane, id, kBorane);
    CAPTURE(id, v, reference);
    CHECK(close(v, reference));
  }
  // Settings
  CHECK(close(user(water, 39, kWater, {"skipnuc=1"}), -0.1141422354E+02));
  CHECK(close(user(water, 91, kWater, {"frag1=1", "frag2=2-3"}), 0.6427910871E-03));
  const std::vector<std::pair<int, double>> weights{{910, 0.9881202186E+00},
                                                    {911, 0.9999999992E+00},
                                                    {912, 0.9999999127E+00},
                                                    {913, 0.9418508604E+00},
                                                    {914, 0.9935254624E+00}};
  for (const auto& [id, reference] : weights)
    CHECK(close(user(water, id, kWater, {"uservar=1"}), reference));
  // LIBRETA of the original uses single-precision constants here (relative error 3-5e-8)
  CHECK(close(user(water, 999, kWater), -0.1511180137E+01, 1e-7));
  CHECK(close(user(read_wavefunction(kExamples + "H2CO.wfn"), 49, kMethyl, {"atomwfn=" + kExamples + "atomwfn"}),
              0.6213357588E-01));
  CHECK(user(water, 10009, kWater) == evaluate(water, Func::ELF, std::span<const Vec3>(&kWater, 1))(0));
  CHECK(user(water, 10012, kWater) == evaluate(water, Func::EspTotal, std::span<const Vec3>(&kWater, 1))(0));
}

TEST_CASE("kinetic energy densities and exchange-correlation functionals of the user-defined functions", "[userfunc]") {
  require_examples();
  const Wavefunction water = read_wavefunction(kExamples + "H2O.fch"),
                     methyl = read_wavefunction(kExamples + "EI_BPI/CH3.fch");
  const std::vector<double> ked_closed{0.2063361022E+01, 0.2407798960E+02, 0.6323334715E+01,
                                       0.6501084041E+01, 0.7045677387E+01, 0.7623551524E+01,
                                       0.1282441876E+02, 0.7094074345E+01, 0.6987245658E+01,
                                       0.6908354447E+01, 0.7113286343E+01, 0.7077398132E+01,
                                       0.7118075992E+01, 0.7092087128E+01, 0.7125515926E+01,
                                       0.7127262209E+01, 0.7116156012E+01, 0.7063221878E+01,
                                       0.7211006161E+01, 0.7086668301E+01, 0,
                                       0.8680153600E+01, 0.8531880328E+01, 0.7353501403E+01};
  const std::vector<double> ked_open{-0.3444562250E+00, 0.2084394935E+02, 0.5093416980E+01,
                                     0.1548224933E+02,  0.6813666906E+01, 0.8189866846E+01,
                                     0.2057566631E+02,  0.6928923651E+01, 0.5639712357E+01,
                                     0.5338048721E+01,  0.5787358990E+01, 0.6469213042E+01,
                                     0.6913898898E+01,  0.6851829704E+01, 0.6693693421E+01,
                                     0.6617721370E+01,  0.6529429113E+01, 0.6365813796E+01,
                                     0.6619955533E+01,  0.6453655177E+01, 0,
                                     0.1711815912E+02,  0.1698876776E+02, 0.6867525514E+01};
  for (int k = 1; k <= 24; ++k) {
    if (k == 21)
      continue;  // LG94: the original multiplies by 6 where the functional has a 6th power
    const std::string s = "ked=" + std::to_string(k);
    CAPTURE(k);
    CHECK(close(user(water, 1200, kWater, {s}), ked_closed[static_cast<size_t>(k - 1)]));
    CHECK(close(user(methyl, 1200, kMethyl, {s}), ked_open[static_cast<size_t>(k - 1)]));
  }
  const Table energy_closed{{0, -0.1388951636E+01},  {1, -0.1558325525E+01},  {2, -0.1549920688E+01},
                            {3, -0.1556621621E+01},  {30, -0.1213829854E+00}, {31, -0.5070375485E-01},
                            {32, -0.6643238189E-01}, {33, -0.5277527907E-01}, {34, -0.4641452134E-01},
                            {70, -0.1309511569E+01}, {71, -0.1596683825E+01}};
  const Table energy_open{{0, -0.1168151450E+01},  {1, -0.1491110612E+01},  {2, -0.1480209017E+01},
                          {3, -0.1480194926E+01},  {30, -0.1050272822E+00}, {31, -0.1736548644E-01},
                          {32, -0.3508336122E-01}, {33, -0.1965004502E-01}, {34, -0.1429882620E-01},
                          {70, -0.1244635114E+01}, {71, -0.1502660311E+01}};
  const Table potential_closed{{1, -0.1135159268E+01}, {2, -0.1120199215E+01},  {3, -0.1149323948E+01},
                               {31, 0.1685290316E-01}, {32, -0.6797264925E-01}, {33, 0.3449900245E-02},
                               {34, 0.2256598812E-01}, {70, -0.8603684732E+00}, {71, -0.1027581606E+01}};
  // The original differentiates numerically for open shells
  const Table potential_open{{1, -0.1158552880E+01},  {2, -0.1155367178E+01},  {3, -0.1163672738E+01},
                             {31, -0.2357091260E-01}, {32, -0.4658457232E-01}, {33, -0.3648844232E-01},
                             {34, -0.2997297273E-01}, {70, -0.9477705240E+00}, {71, -0.1143340862E+01}};
  auto check = [](const Wavefunction& w, const Vec3& p, int id, const Table& t, double relative = 0) {
    for (const auto& [xc, reference] : t) {
      const double v = user(w, id, p, {"xc=" + std::to_string(xc)});
      CAPTURE(id, xc, v, reference);
      CHECK((relative > 0 ? close(v, reference, relative) : close(v, reference)));
    }
  };
  check(water, kWater, 1000, energy_closed);
  check(methyl, kMethyl, 1000, energy_open);
  check(water, kWater, 1100, potential_closed);
  check(methyl, kMethyl, 1101, potential_open, 1e-7);
  // Pairs are sums of exchange and correlation
  for (const auto& [pair, x, c] :
       std::vector<std::array<int, 3>>{{80, 0, 30}, {81, 1, 31}, {82, 1, 32}, {83, 1, 33}, {84, 2, 34}, {85, 3, 33}}) {
    auto v = [&](int xc) { return user(water, 1000, kWater, {"xc=" + std::to_string(xc)}); };
    CHECK(close(v(pair), v(x) + v(c), 1e-14));
  }
  // The LDA potentials of the original use derivatives it never sets; v = (4/3) e / rho for Slater exchange
  const double rho = evaluate(water, Func::Rho, std::span<const Vec3>(&kWater, 1))(0);
  CHECK(close(user(water, 1100, kWater, {"xc=0"}), 4.0 / 3.0 * user(water, 1000, kWater, {"xc=0"}) / rho, 1e-13));
  // Densities around the threshold of the functionals give finite values
  for (int xc : {30, 31, 32, 33, 34, 84}) {
    CHECK(std::isfinite(user(water, 1000, {6.4, -7.6, 4.0}, {"xc=" + std::to_string(xc)})));
    CHECK(std::isfinite(user(water, 1100, {6.4, -7.6, 4.0}, {"xc=" + std::to_string(xc)})));
  }
}

TEST_CASE("corrected and extended user-defined functions", "[userfunc]") {
  require_examples();
  const Wavefunction w = read_wavefunction(kExamples + "EI_BPI/CH3.fch");
  const Vec3 p = kMethyl;
  auto norm = [&](int first) { return std::hypot(user(w, first, p), user(w, first + 1, p), user(w, first + 2, p)); };
  CHECK(close(user(w, 74, p), norm(71), 1e-14));  // the original gives the square
  CHECK(close(user(w, 78, p), norm(75), 1e-14));
  // Fractional calculus (1303): integer orders are G(r) and rho/2
  CHECK(
      close(user(w, 1303, p, {"p=1", "alpha=1"}), evaluate(w, Func::KineticG, std::span<const Vec3>(&p, 1))(0), 1e-12));
  CHECK(
      close(user(w, 1303, p, {"p=0", "alpha=0"}), evaluate(w, Func::Rho, std::span<const Vec3>(&p, 1))(0) / 2, 1e-12));
  // 1/Gamma(3/4) int_0^1 (1-t)^(-1/4) t^2 exp(-20 t^2) dt (mpmath)
  CHECK(std::abs(detail::fractional_integral(2, -20, 0.75) - 0.00436286) < 5e-9);
  CHECK(detail::fractional_integral(1, -2.5, 0) == std::exp(-2.5));
  // The core density of a pseudopotential enters the steric charge as it enters the steric potential
  const Wavefunction cl = read_wavefunction(kExamples + "Cl_lanl2.wfx");
  const double h = 1e-3, v0 = user(cl, 41, p);
  double lapl = 0;
  for (size_t c = 0; c < 3; ++c) {
    Vec3 a = p, b = p;
    a[c] += h, b[c] -= h;
    lapl += (user(cl, 41, a) - 2 * v0 + user(cl, 41, b)) / (h * h);
  }
  CHECK(close(user(cl, 42, p), -lapl / (16 * std::atan(1.0)), 1e-3));
}

TEST_CASE("user-defined functions reject what they cannot evaluate", "[userfunc]") {
  require_examples();
  const Wavefunction water = read_wavefunction(kExamples + "H2O.fch"),
                     methyl = read_wavefunction(kExamples + "EI_BPI/CH3.fch");
  CHECK(is_real_space_func(100));
  CHECK_FALSE(is_real_space_func(26));
  CHECK_FALSE(is_user_function(48));
  CHECK_FALSE(is_user_function(200));
  CHECK(is_user_function(10044));
  CHECK_FALSE(is_user_function(10026));
  CHECK_THROWS_AS(user(water, 0, kWater), std::invalid_argument);
  CHECK_THROWS_AS(user(water, 1101, kWater), std::invalid_argument);
  CHECK_THROWS_AS(user(methyl, 1100, kMethyl), std::invalid_argument);
  CHECK_THROWS_AS(user(methyl, 24, kMethyl), std::invalid_argument);
  CHECK_THROWS_AS(user(water, 1200, kWater), std::invalid_argument);
  CHECK_THROWS_AS(user(water, 1210, kWater, {"ked=8"}), std::invalid_argument);
  CHECK_THROWS_AS(user(water, 910, kWater, {"uservar=4"}), std::invalid_argument);
  CHECK_THROWS_AS(user(water, 49, kWater), std::invalid_argument);
  FuncParams par;
  CHECK_THROWS_AS(set_user_parameter(par, "ked"), std::invalid_argument);
  CHECK_THROWS_AS(set_user_parameter(par, "ked=x"), std::invalid_argument);
  CHECK_THROWS_AS(set_user_parameter(par, "unknown=1"), std::invalid_argument);
  set_user_parameter(par, "plane=1,-2,0.5");
  CHECK(par.user.plane == std::array<double, 3>{1, -2, 0.5});
}

TEST_CASE("derivatives of the information functions agree with finite differences", "[userfunc][point-report]") {
  require_examples();
  const Wavefunction w = read_wavefunction(kExamples + "H2CO.wfn");
  const Vec3 p{0.31, 0.22, -0.43};
  const double h = 1e-4;
  for (int id : {0, 49, 50, 51, 52, 99}) {  // 0: function 11
    FuncParams par;
    par.user.id = id;
    par.user.atomwfn = kExamples + "atomwfn";
    const Func f = id == 0 ? Func::InfoEntropy : Func::User;
    const FunctionDerivatives d = function_derivatives(w, f, p, par);
    CHECK(close(d.value, evaluate(w, f, std::span<const Vec3>(&p, 1), par)(0), 1e-10));
    for (int c = 0; c < 3; ++c) {
      Vec3 a = p, b = p;
      a[static_cast<size_t>(c)] += h, b[static_cast<size_t>(c)] -= h;
      const FunctionDerivatives da = function_derivatives(w, f, a, par), db = function_derivatives(w, f, b, par);
      CAPTURE(id, c);
      CHECK(std::abs((da.value - db.value) / (2 * h) - d.grad[c]) < 1e-6 * (1 + d.grad.norm()));
      CHECK(((da.grad - db.grad) / (2 * h) - d.hess.col(c)).norm() < 1e-5 * (1 + d.hess.norm()));
    }
  }
}

TEST_CASE("energetic information project reproduces the original", "[userfunc][energy-info]") {
  require_examples();
  const Wavefunction w = read_wavefunction(kExamples + "LiF.wfn");
  Wavefunction atoms = w;
  promolecular_wavefunction(atoms, kExamples + "atomwfn", true);
  auto result = [&](int info, int density) {
    EnergyInfoOptions o;
    o.info = info;
    o.density = density;
    o.scaled = true;
    if (info >= 4)
      o.reference = &atoms;
    const std::string t = energy_information_text(w, o, nullptr, 2);
    return std::stod(t.substr(t.rfind("Result is") + 9));
  };
  CHECK(close(result(1, -2), -7.9963090875E-01, 2e-10));
  CHECK(close(result(3, 5), 3.4621316512E+02, 2e-10));
  CHECK(close(result(5, 4), 2.5368860084E-02, 2e-10));

  EnergyInfoOptions o;
  o.info = 2;
  o.density = -2;
  o.grid = "4:6,6,6";
  std::map<std::string, std::string> files;
  CHECK(energy_information_text(w, o, &files, 1).find("ITA.cub") != std::string::npos);
  CHECK(files.count("ITA.cub") == 1);
  o.info = 4;
  CHECK_THROWS_AS(energy_information_text(w, o, nullptr, 1), std::invalid_argument);
  o.info = 1;
  o.density = 8;
  CHECK_THROWS_AS(energy_information_text(w, o, nullptr, 1), std::invalid_argument);
}
