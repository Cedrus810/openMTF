// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
//
// Main menu 24: hyper_polar.f90 (parseGauPolar, vis_hypol, hyper_polar_dens). The SOS part is in polar_sos.cpp.
// Corrected bug of the original: the polarizability volume in Angstrom^3 was computed from the value in the output
// unit, so it was meaningless for SI and esu.
#include "openmtf/polar.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <stdexcept>

#include "fortran_fmt.hpp"
#include "fortran_io.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/io.hpp"
#include "unitsphere.hpp"

namespace openmtf {
namespace {

using detail::fmt_1PE;
using detail::fmt_F;
using detail::fmt_I;

constexpr double kAu2Ev = 27.2113838, kAu2Debye = 2.5417462, kPi = 3.141592653589793;
constexpr char kAxis[] = "XYZ";
const std::array<std::array<int, 2>, 6> kPairs{{{0, 0}, {1, 0}, {1, 1}, {2, 0}, {2, 1}, {2, 2}}};  // lower triangle

size_t U(int i) {
  return static_cast<size_t>(i);
}
std::string E16(double x) {
  return fmt_1PE(x, 16, 6, 2);
}

template <class F>
void each3(Tensor3& t, F f) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k)
        f(t[i][j][k], i, j, k);
}
template <class F>
void each4(Tensor4& t, F f) {
  for (int i = 0; i < 3; ++i)
    each3(t[i], [&](double& x, int j, int k, int l) { f(x, i, j, k, l); });
}

/// The Gaussian output as lines, with the searches of loclabel.
class Output {
 public:
  explicit Output(const std::string& path) : path_(path) {
    std::ifstream f(path);
    if (!f)
      throw ParseError(path, 0, "cannot open file");
    for (std::string s; std::getline(f, s);) {
      if (!s.empty() && s.back() == '\r')
        s.pop_back();
      lines_.push_back(s);
    }
  }
  size_t size() const {
    return lines_.size();
  }
  const std::string& operator[](size_t i) const {
    if (i >= lines_.size())
      throw ParseError(path_, static_cast<long>(lines_.size()), "unexpected end of file");
    return lines_[i];
  }
  std::optional<size_t> find(const std::string& label, size_t from = 0) const {
    for (size_t i = from; i < lines_.size(); ++i)
      if (lines_[i].find(label) != std::string::npos)
        return i;
    return std::nullopt;
  }
  size_t need(const std::string& label, size_t from = 0) const {
    const auto i = find(label, from);
    if (!i)
      throw ParseError(path_, static_cast<long>(from) + 1,
                       "cannot find \"" + label + "\"; check the kind of the task and that #P was used");
    return *i;
  }
  /// The n-th (1-based) line holding the label.
  size_t nth(const std::string& label, int n) const {
    size_t i = need(label);
    for (int k = 1; k < n; ++k)
      i = need(label, i + 1);
    return i;
  }
  /// The first n numbers after the leading row label of line i.
  std::vector<double> row(size_t i, int n) const {
    const auto t = detail::tokens((*this)[i]);
    std::vector<double> v;
    for (size_t k = 1; k < t.size() && v.size() < U(n); ++k) {
      double x;
      if (!detail::parse_fortran_real(t[k], x))
        break;
      v.push_back(x);
    }
    if (v.size() != U(n))
      throw ParseError(path_, static_cast<long>(i) + 1, "expected " + std::to_string(n) + " numbers");
    return v;
  }
  const std::string& path() const {
    return path_;
  }

 private:
  std::string path_;
  std::vector<std::string> lines_;
};

Tensor2 symmetric(const std::vector<double>& v) {  // XX XY YY XZ YZ ZZ
  Tensor2 t;
  for (size_t k = 0; k < 6; ++k)
    t[kPairs[k][0]][kPairs[k][1]] = t[kPairs[k][1]][kPairs[k][0]] = v[k];
  return t;
}

/// "Polar=" of the archive section (input orientation).
Tensor2 archive_alpha(const Output& f) {
  auto start = f.find("1\\1\\");
  const std::string sep = start ? "\\" : "|";
  if (!start)
    start = f.need("1|1|");
  std::string all;
  for (size_t i = *start; i < f.size(); ++i)
    all += f[i].size() > 1 ? f[i].substr(1, 70) : "";
  const size_t p = all.find(sep + "Polar=");
  if (p == std::string::npos)
    throw ParseError(f.path(), static_cast<long>(*start) + 1, "no Polar= in the archive section");
  const std::string s = all.substr(p + 7, all.find(sep, p + 1) - p - 7);
  std::vector<double> v;
  for (auto t : detail::tokens(s)) {
    double x;
    if (detail::parse_fortran_real(t, x))
      v.push_back(x);
  }
  if (v.size() < 6)
    throw ParseError(f.path(), static_cast<long>(*start) + 1, "cannot read Polar= in the archive section");
  return symmetric(v);
}

Tensor3 static_beta(const Output& f, size_t label) {
  Tensor3 b;
  size_t i = label + 3;  // label, "K= 1 block:", column header
  for (int k = 0; k < 3; ++k, i += 2)
    for (int r = 0; r <= k; ++r, ++i) {
      const auto v = f.row(i, r + 1);
      for (int c = 0; c <= r; ++c) {
        std::array<int, 3> x{c, r, k};
        do
          b[x[0]][x[1]][x[2]] = -v[U(c)];
        while (std::next_permutation(x.begin(), x.end()));
      }
    }
  return b;
}

/// 18 rows after the label and one header line; symmetric in the first two (-w;w,0) or last two (-2w;w,w) indices.
Tensor3 dynamic_beta(const Output& f, size_t label, bool shg) {
  Tensor3 b;
  size_t i = label + 2;
  for (int a = 0; a < 3; ++a)
    for (const auto& p : kPairs) {
      const double v = -f.row(i++, 1)[0];
      if (shg)
        b[a][p[0]][p[1]] = b[a][p[1]][p[0]] = v;
      else
        b[p[0]][p[1]][a] = b[p[1]][p[0]][a] = v;
    }
  return b;
}

std::string label4(int i, int j, int k, int l) {
  return {kAxis[i], kAxis[j], kAxis[k], kAxis[l]};
}

/// Writes the lines " XYXX=XXYX=value".
void component(std::string& o, const std::vector<std::string>& names, double v) {
  o += " ";
  for (const auto& n : names)
    o += n + "=";
  o += E16(v) + "\n";
}

struct Units {
  double dipole = 1, alpha = 1, beta = 1, gamma = 1;
};
Units units_of(PolarUnit u) {
  if (u == PolarUnit::Si)
    return {8.47835e-30, 1.6488e-41, 3.20636e-53, 6.23538e-65};
  if (u == PolarUnit::Esu)
    return {2.54175e-18, 1.4819e-25, 8.63922e-33, 5.03670e-40};
  return {};
}

/// Hyper-Rayleigh scattering quantities without Kleinman symmetry (PCCP 10, 6223 (2008), Eqs. 4 and 5).
std::array<double, 2> hrs_averages(const Tensor3& b) {
  double t1 = 0, t2 = 0, t3 = 0, t4 = 0, t5 = 0, t6 = 0, t7 = 0, t8 = 0, t9 = 0, t10 = 0, t11 = 0;
  double u1 = 0, u2 = 0, u3 = 0, u4 = 0, u5 = 0, u6 = 0, u7 = 0, u8 = 0, u9 = 0, u10 = 0, u11 = 0;
  for (int i = 0; i < 3; ++i)
    t1 = t1 + b[i][i][i] * b[i][i][i];
  u1 = t1;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      if (j == i)
        continue;
      t2 = t2 + b[i][i][j] * b[i][i][j];
      t3 = t3 + b[i][i][i] * b[i][j][j];
      t4 = t4 + b[j][i][i] * b[i][i][j];
      t5 = t5 + b[i][i][i] * b[j][j][i];
      t6 = t6 + b[j][i][i] * b[j][i][i];
      u2 = u2 + b[i][i][i] * b[i][j][j];
      u3 = u3 + b[i][i][i] * b[j][j][i];
      u4 = u4 + b[i][i][j] * b[i][i][j];
      u5 = u5 + b[i][j][j] * b[i][j][j];
      u6 = u6 + b[i][i][j] * b[j][i][i];
      const int k = 3 - i - j;
      t7 = t7 + b[i][i][j] * b[j][k][k];
      t8 = t8 + b[j][i][i] * b[j][k][k];
      t9 = t9 + b[i][i][j] * b[k][k][j];
      t10 = t10 + b[i][j][k] * b[i][j][k];
      t11 = t11 + b[i][j][k] * b[j][i][k];
      u7 = u7 + b[i][j][j] * b[i][k][k];
      u8 = u8 + b[i][i][k] * b[j][j][k];
      u9 = u9 + b[i][i][j] * b[j][k][k];
      u10 = u10 + b[i][j][k] * b[i][j][k];
      u11 = u11 + b[i][j][k] * b[j][i][k];
    }
  const double zzz = t1 * (1.0 / 7) + t2 * (4.0 / 35) + t3 * (2.0 / 35) + t4 * (4.0 / 35) + t5 * (4.0 / 35) +
                     t6 * (1.0 / 35) + t7 * (4.0 / 105) + t8 * (1.0 / 105) + t9 * (4.0 / 105) + t10 * (2.0 / 105) +
                     t11 * (4.0 / 105);
  const double xzz = u1 * (1.0 / 35) + u2 * (4.0 / 105) - u3 * (2.0 / 35) + u4 * (8.0 / 105) + u5 * (3.0 / 35) -
                     u6 * (2.0 / 35) + u7 * (1.0 / 35) - u8 * (2.0 / 105) - u9 * (2.0 / 105) + u10 * (2.0 / 35) -
                     u11 * (2.0 / 105);
  return {zzz, xzz};
}

template <class T>
T scaled(T t, double f) {
  for (auto& x : t.c)
    if constexpr (std::is_same_v<std::decay_t<decltype(x)>, double>)
      x = x * f;
    else
      x = scaled(x, f);
  return t;
}

}  // namespace

AlphaSummary summarize(const Tensor2& a) {
  AlphaSummary s;
  auto sq = [](double x) { return x * x; };
  s.isotropic = (a[0][0] + a[1][1] + a[2][2]) / 3.0;
  const double t1 = sq(a[0][0] - a[1][1]) + sq(a[0][0] - a[2][2]) + sq(a[1][1] - a[2][2]);
  const double t2 = 6 * (sq(a[0][1]) + sq(a[0][2]) + sq(a[1][2]));
  s.anisotropy1 = std::sqrt((t1 + t2) / 2.0);
  Eigen::Matrix3d m;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      m(i, j) = a[i][j];
  const Eigen::Vector3d e = Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d>(m, Eigen::EigenvaluesOnly).eigenvalues();
  s.eigenvalues = {e[0], e[1], e[2]};
  s.anisotropy2 = e[2] - (e[0] + e[1]) / 2.0;
  return s;
}

BetaSummary summarize(const Tensor3& b, const std::array<double, 3>& d) {
  BetaSummary s;
  double* v[3] = {&s.x, &s.y, &s.z};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      *v[i] = *v[i] + (b[i][j][j] + b[j][j][i] + b[j][i][j]) / 3;
  s.magnitude = std::sqrt(s.x * s.x + s.y * s.y + s.z * s.z);
  s.projection = (s.x * d[0] + s.y * d[1] + s.z * d[2]) / std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
  s.parallel = s.projection * 3.0 / 5.0;
  s.parallel_z = s.z * 3.0 / 5.0;
  for (int j = 0; j < 3; ++j)
    s.perpendicular_z = s.perpendicular_z + (2 * b[2][j][j] + 2 * b[j][j][2] - 3 * b[j][2][j]) / 5;
  return s;
}

GammaSummary summarize(const Tensor4& g) {
  GammaSummary s;
  double* v[3] = {&s.x, &s.y, &s.z};
  for (int a = 0; a < 3; ++a) {
    for (int i = 0; i < 3; ++i)
      *v[a] = *v[a] + g[a][i][i][a] + g[a][i][a][i] + g[a][a][i][i];
    *v[a] = *v[a] / 15;
  }
  s.magnitude = std::sqrt(s.x * s.x + s.y * s.y + s.z * s.z);
  s.average1 = s.x + s.y + s.z;
  s.average2 = (g[0][0][0][0] + g[1][1][1][1] + g[2][2][2][2] + g[0][0][1][1] + g[0][0][2][2] + g[1][1][2][2] +
                g[1][1][0][0] + g[2][2][0][0] + g[2][2][1][1]) /
               5;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      s.perpendicular = s.perpendicular + 2 * g[i][j][j][i] - g[i][i][j][j];
  s.perpendicular = s.perpendicular / 15;
  return s;
}

std::string tensor_text(const Tensor2& t) {
  std::string o;
  for (const auto& a : t.c)
    for (double x : a.c)
      o += fmt_1PE(x, 18, 8, 3) + "\n";
  return o;
}
std::string tensor_text(const Tensor3& t) {
  std::string o;
  for (const auto& a : t.c)
    o += tensor_text(a);
  return o;
}
std::string tensor_text(const Tensor4& t) {
  std::string o;
  for (const auto& a : t.c)
    o += tensor_text(a);
  return o;
}

PolarParseResult parse_gaussian_polar(const std::string& path, const PolarParseOptions& opt) {
  const int task = opt.task;
  if (task < 1 || task > 7)
    throw std::invalid_argument("polar: the task must be 1-7");
  if (opt.frequency < 0)
    throw std::invalid_argument("polar: the frequency index starts from 1");
  if (opt.frequency > 0 && task != 1 && task != 7)
    throw std::invalid_argument(
        "Frequency-dependent values are only available for HF/DFT/semi-empirical (tasks 1 and 7)");
  if (opt.shg && opt.frequency == 0)
    throw std::invalid_argument("polar: the SHG values need a frequency");
  if (opt.hrs_start && !(opt.shg && task == 1))
    throw std::invalid_argument("polar: HRS intensities need beta(-2w;w,w)");
  const Output f(path);
  const bool au = opt.unit == PolarUnit::Au, dynamic = opt.frequency > 0;
  const Units un = units_of(opt.unit);
  PolarParseResult r;
  std::string& o = r.text;
  auto value = [&](const std::string& name, double v) { o += name + (au ? fmt_F(v, 17, 5) : E16(v)) + "\n"; };
  o += au ? " Note: All data shown below are in a.u.\n"
       : opt.unit == PolarUnit::Si
           ? " Note: All data shown below are in SI unit (C^2*m^2/J for alpha, C^3*m^3/J for beta)\n"
           : " Note: All data shown below are in esu unit\n";
  o += " \n";

  std::array<double, 3> dipole{};
  if (const auto i = f.find("Dipole moment (field-independent basis, Debye)")) {
    const auto t = detail::tokens(f[*i + 1]);
    for (size_t k = 0; k < 3; ++k)
      if (2 * k + 1 >= t.size() || !detail::parse_fortran_real(t[2 * k + 1], dipole[k]))
        throw ParseError(path, static_cast<long>(*i) + 2, "cannot read the dipole moment");
    for (double& x : dipole)
      x = x / kAu2Debye;
    r.dipole = dipole;
    for (double& x : dipole)
      x = x * un.dipole;
    const double n = std::sqrt(dipole[0] * dipole[0] + dipole[1] * dipole[1] + dipole[2] * dipole[2]);
    auto num = [&](double x) { return au ? fmt_F(x, 12, 6) : fmt_1PE(x, 15, 6, 2); };
    o += " Dipole moment:\n X,Y,Z=" + num(dipole[0]) + num(dipole[1]) + num(dipole[2]) + "   Norm=" + num(n) + "\n \n";
  }
  if (dynamic) {
    const std::string label = "-- Alpha(-w,w) frequency";
    for (auto i = f.find(label); i; i = f.find(label, *i + 1)) {
      double w;
      if (f[*i].size() < 58 || !detail::parse_fortran_real(f[*i].substr(46, 12), w))
        throw ParseError(path, static_cast<long>(*i) + 1, "cannot read a frequency");
      if (std::find(r.frequencies.begin(), r.frequencies.end(), w) != r.frequencies.end())
        break;  // printed again by later links
      r.frequencies.push_back(w);
    }
    if (U(opt.frequency) > r.frequencies.size())
      throw std::invalid_argument("polar: the file has " + std::to_string(r.frequencies.size()) + " frequencies");
  }

  // Polarizability
  bool input_orientation = task == 6;
  if (task == 6) {
    r.alpha = archive_alpha(f);
  } else if (task == 2 || task == 3) {
    const std::string& s = f[f.need("Exact polarizability")];
    std::vector<double> v;
    for (auto t : detail::tokens(std::string_view(s).substr(std::min<size_t>(23, s.size())))) {
      double x;
      if (!detail::parse_fortran_real(t, x))
        break;
      v.push_back(x);
    }
    input_orientation = v.size() < 6;  // asterisks in the fixed-width fields: only the archive has the values
    r.alpha = input_orientation ? archive_alpha(f) : symmetric(v);
  } else {
    const size_t i = task == 4 || task == 5 ? f.need("Isotropic polarizability")
                                            : f.nth("SCF Polarizability", std::max(1, opt.frequency));
    std::vector<double> v;
    for (int k = 0; k < 3; ++k)
      for (double x : f.row(i + 2 + U(k), k + 1))
        v.push_back(x);
    r.alpha = symmetric(v);
  }
  const Tensor2 alpha = scaled(r.alpha, un.alpha);
  const AlphaSummary as = summarize(alpha);
  o += dynamic ? " Frequency-dependent polarizability:\n" : " Static polarizability:\n";
  for (const auto& p : kPairs)
    value(std::string(" ") + kAxis[p[1]] + kAxis[p[0]] + "=", alpha[p[1]][p[0]]);
  for (int i = 0; i < 3; ++i)
    value(std::string(" ") + kAxis[i] + " component of polarizability:", alpha[i][0] + alpha[i][1] + alpha[i][2]);
  value(" Isotropic average polarizability:", as.isotropic);
  o += " Isotropic average polarizability volume:" + fmt_F(summarize(r.alpha).isotropic * 0.14818470, 15, 6) +
       " Angstrom^3\n";
  value(" Polarizability anisotropy (definition 1):", as.anisotropy1);
  auto sq = [](double x) { return x * x; };
  value(
      " Polarizability anisotropy (definition 2):",
      std::sqrt((sq(alpha[0][0] - alpha[1][1]) + sq(alpha[0][0] - alpha[2][2]) + sq(alpha[1][1] - alpha[2][2])) / 2.0));
  o += " Eigenvalues of polarizability tensor:";
  for (double e : as.eigenvalues)
    o += au ? fmt_F(e, 13, 4) : fmt_1PE(e, 13, 5, 2);
  o += "\n";
  value(" Polarizability anisotropy (definition 3):", as.anisotropy2);
  o += std::string(" \n Note: The polarizability printed above corresponds to ") +
       (input_orientation ? "input" : "standard") + " orientation\n \n";

  // First hyperpolarizability
  if (task == 1 || task == 3 || task == 5) {
    if (!dynamic) {
      r.beta = static_beta(f, f.need(task == 1   ? "SCF Static Hyperpolarizability"
                                     : task == 3 ? "Final packed hyperpolarizability"
                                                 : "Static Hyperpolarizability"));
      o += " Note: It is well known that the sign of hyperpolarizability of Gaussian should be inverted, the outputs "
           "shown "
           "below have already been corrected\n\n Static first hyperpolarizability:\n";
    } else {
      r.beta = dynamic_beta(
          f, f.nth(opt.shg ? "-- Beta(w,w,-2w) frequency" : "-- Beta(-w,w,0) frequency", opt.frequency), opt.shg);
      o += " Note: It is well known that the sign of hyperpolarizability of Gaussian should be multiplied by -1, the "
           "outputs "
           "below have already been corrected\n\n Frequency-dependent first hyperpolarizability Beta(";
      o += opt.shg ? "-2w;w,w)\n" : "-w;w,0)\n";
    }
    const Tensor3 beta = scaled(*r.beta, un.beta);
    auto name = [](int i, int j, int k) { return std::string{' ', kAxis[i], kAxis[j], kAxis[k], '='}; };
    if (!dynamic) {
      for (int k = 0; k < 3; ++k)
        for (int j = 0; j <= k; ++j)
          for (int i = 0; i <= j; ++i)
            value(name(i, j, k), beta[i][j][k]);
    } else if (!opt.shg) {
      for (int k = 0; k < 3; ++k)
        for (const auto& p : kPairs)
          value(name(p[1], p[0], k) + (p[0] == p[1] ? "     " : name(p[0], p[1], k)), beta[p[1]][p[0]][k]);
    } else {
      for (const auto& p : kPairs)
        for (int i = 0; i < 3; ++i)
          value(name(i, p[0], p[1]) + (p[0] == p[1] ? "     " : name(i, p[1], p[0])), beta[i][p[0]][p[1]]);
    }
    if (!dynamic || opt.shg)
      o += " \n";
    const BetaSummary s = summarize(beta, dipole);
    auto num = [&](double x) { return au ? fmt_F(x, dynamic ? 15 : 16, 5) : fmt_1PE(x, 15, 5, 2); };
    o += " Beta_X=" + num(s.x) + "  Beta_Y=" + num(s.y) + "  Beta_Z=" + num(s.z) + "\n";
    value(" Magnitude of first hyperpolarizability:", s.magnitude);
    value(" Projection of beta on dipole moment:", s.projection);
    value(" Beta ||     :", s.parallel);
    value(" Beta ||(z)  :", s.parallel_z);
    value(" Beta _|_(z) :", s.perpendicular_z);
    o += "\n Note: The beta information printed above corresponds to standard orientation\n";
    if (opt.shg) {
      const auto [zzz, xzz] = hrs_averages(beta);
      const double dr = zzz / xzz, j1 = std::sqrt(6 * zzz - 9 * xzz), j3 = std::sqrt((-7 * zzz + 63 * xzz) / 2),
                   rho = j3 / j1;
      auto big = [&](double x) { return au ? fmt_F(x, 14, 3) : fmt_1PE(x, 14, 4, 2); };
      o += " Note: Kleinman's symmetry condition is not employed for below quantities:\n";
      o += " <beta_ZZZ^2>:" + fmt_1PE(zzz, 16, 8, 2) + "\n <beta_XZZ^2>:" + fmt_1PE(xzz, 16, 8, 2) + "\n";
      o += " Hyper-Rayleigh scattering (beta_HRS):" + big(std::sqrt(zzz + xzz)) +
           "\n Depolarization ratio (DR):" + fmt_F(dr, 8, 3) + "\n";
      if (dr < 1.5)
        o += "\n Warning: DR is smaller than 1.5, implying second-harmonic generation (SHG) resonance may occur, "
             "namely half of "
             "wavelength of incident light is close to excitation energy of present system. You may consider other "
             "wavelengths "
             "of incident light\n\n";
      o += " |<beta J=1>|:" + big(j1) + "\n |<beta J=3>|:" + big(j3) + "\n";
      o += " Nonlinear anisotropy parameter (rho):" + fmt_F(rho, 8, 3) + "\n";
      o += " Dipolar contribution to beta, phi_beta(J=1):  " + fmt_F(1 / (1 + rho), 8, 3) + "\n";
      o += " Octupolar contribution to beta, phi_beta(J=3):" + fmt_F(rho / (1 + rho), 8, 3) + "\n";
      const double cross = 7 * xzz - zzz;
      o += " < (beta_ZXZ+beta_ZZX)^2 - 2*betaZZZ*betaZXX >:" + fmt_1PE(cross, 16, 8, 2) + "\n";
      if (opt.hrs_start) {
        double angle = *opt.hrs_start;
        for (int k = 0; k < 360; ++k, angle = angle + 1) {
          const double c = std::cos(angle / 180 * kPi), n = std::sin(angle / 180 * kPi);
          const double v = xzz * (c * c * c * c) + zzz * (n * n * n * n) + n * n * (c * c) * cross;
          r.hrs_text += fmt_F(angle, 6, 1) + (au ? fmt_F(v, 20, 6) : E16(v)) + "\n";
        }
      }
    }
  }

  // Second hyperpolarizability
  if (task == 7) {
    const bool stat = opt.frequency <= 1;  // the first frequency is the static one
    if (stat && opt.shg)
      throw std::invalid_argument("polar: the first frequency is the static one; gamma(-2w;w,w,0) needs another");
    const std::string label = stat ? "Gamma(0;0,0,0)" : opt.shg ? "Gamma(-2w;w,w,0)" : "Gamma(-w;w,0,0)";
    size_t i =
        f.nth(label, stat ? 1 : opt.frequency - 1) + 4;  // label, column titles, parallel and perpendicular averages
    Tensor4 g;
    for (int n = stat ? 15 : opt.shg ? 54 : 36; n > 0; --n, ++i) {  // rows "yxyy value ...", labelled by their indices
      const double v = f.row(i, 1)[0];
      const auto t = detail::tokens(f[i])[0];
      std::array<int, 4> x{};
      for (size_t k = 0; k < 4; ++k) {
        x[k] = t.size() == 4 ? t[k] - 'x' : -1;
        if (x[k] < 0 || x[k] > 2)
          throw ParseError(path, static_cast<long>(i) + 1, "expected a component of gamma");
      }
      auto& [a, b, c, d] = x;
      if (stat) {
        std::sort(x.begin(), x.end());
        do
          g[a][b][c][d] = v;
        while (std::next_permutation(x.begin(), x.end()));
      } else if (opt.shg) {
        g[a][b][c][d] = g[a][c][b][d] = v;
      } else {
        g[a][b][c][d] = g[b][a][c][d] = g[a][b][d][c] = g[b][a][d][c] = v;
      }
    }
    r.gamma = g;
    const Tensor4 s = scaled(g, un.gamma);
    if (stat) {
      static const int order[15][4] = {{0, 0, 0, 0}, {1, 1, 1, 1}, {2, 2, 2, 2}, {0, 0, 0, 1}, {0, 0, 1, 1},
                                       {0, 1, 1, 1}, {0, 0, 0, 2}, {0, 0, 1, 2}, {0, 1, 1, 2}, {1, 1, 1, 2},
                                       {0, 0, 2, 2}, {0, 1, 2, 2}, {1, 1, 2, 2}, {0, 2, 2, 2}, {1, 2, 2, 2}};
      for (const auto& q : order) {
        std::array<int, 4> x{q[0], q[1], q[2], q[3]};
        std::vector<std::string> names;
        do
          names.push_back(label4(x[0], x[1], x[2], x[3]));
        while (std::next_permutation(x.begin(), x.end()));
        component(o, names, s[q[0]][q[1]][q[2]][q[3]]);
      }
    } else if (!opt.shg) {
      for (const auto& q : kPairs)
        for (const auto& p : kPairs) {
          const auto [a, b] = p;
          const auto [c, d] = q;
          std::vector<std::string> names{label4(a, b, c, d)};
          if (a != b)
            names.push_back(label4(b, a, c, d));
          if (c != d)
            names.push_back(label4(a, b, d, c));
          if (a != b && c != d)
            names.push_back(label4(b, a, d, c));
          component(o, names, s[a][b][c][d]);
        }
    } else {
      for (int d = 0; d < 3; ++d)
        for (const auto& p : kPairs)
          for (int a = 0; a < 3; ++a) {
            std::vector<std::string> names{label4(a, p[0], p[1], d)};
            if (p[0] != p[1])
              names.push_back(label4(a, p[1], p[0], d));
            component(o, names, s[a][p[0]][p[1]][d]);
          }
    }
    const GammaSummary m = summarize(s);
    o += " \n Magnitude of gamma:  " + E16(m.magnitude) + "\n X component of gamma:" + E16(m.x) +
         "\n Y component of gamma:" + E16(m.y) + "\n Z component of gamma:" + E16(m.z) +
         "\n Average of gamma (definition 1), gamma ||:" + E16(m.average1) +
         "\n Average of gamma (definition 2):" + E16(m.average2) + "\n gamma _|_:" + E16(m.perpendicular) + "\n";
    o += "\n Note: Gamma (in input orientation) has been given above. If you want to obtain beta information, please "
         "use option 1\n";
  }
  return r;
}

// ---------------------------------------------------------------- unit sphere and vectors (vis_hypol)
double polar_sphere_radius(const Wavefunction& w) {
  double m = 0;
  for (const auto& a : w.atoms)
    for (const auto& b : w.atoms) {
      const Vec3 &p = a.xyz_bohr, &q = b.xyz_bohr;
      m = std::max(
          m, std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2])));
    }
  if (m == 0)
    return 2.0;
  return m / 2 * kBohrToAngstrom * 1.6;
}

namespace {
void vmd_arrow(std::string& o, const Vec3& p, const Vec3& v, double radius) {
  auto at = [&](double f) {
    return "{" + fmt_F(p[0] + f * v[0], 12, 3) + fmt_F(p[1] + f * v[1], 12, 3) + fmt_F(p[2] + f * v[2], 12, 3) + "}";
  };
  const std::string start = "{" + fmt_F(p[0], 12, 3) + fmt_F(p[1], 12, 3) + fmt_F(p[2], 12, 3) + "}";
  const std::string tip = "{" + fmt_F(p[0] + v[0], 12, 3) + fmt_F(p[1] + v[1], 12, 3) + fmt_F(p[2] + v[2], 12, 3) + "}";
  o += "draw cylinder " + start + " " + at(0.65) + " radius" + fmt_F(radius, 5, 2) + " filled yes resolution 20\n";
  o += "draw cone " + at(0.65) + " " + tip + " radius" + fmt_F(2.5 * radius, 5, 2) + " resolution 20\n";
}

/// Colours 51-1050 of VMD, blue-white-red (writeVMD_BWR; the original's literals are padded with blanks).
std::string vmd_colors() {
  static const std::pair<const char*, int> lines[] = {{"set j 0", 48},
                                                      {"for {set i 1} {$i<=500} {incr i} {", 48},
                                                      {"incr j", 48},
                                                      {"set red [expr double($j)/500]", 52},
                                                      {"set green [expr double($j)/500]", 52},
                                                      {"set blue 1", 48},
                                                      {"color change rgb [expr $i+50] $red $green $blue", 0},
                                                      {"}", 48},
                                                      {"set j 0", 48},
                                                      {"for {set i 501} {$i<=1000} {incr i} {", 49},
                                                      {"incr j", 48},
                                                      {"set red 1", 48},
                                                      {"set green [expr double(500-$j)/500]", 50},
                                                      {"set blue [expr double(500-$j)/500]", 50},
                                                      {"color change rgb [expr $i+50] $red $green $blue", 0},
                                                      {"}", 48}};
  std::string o;
  for (const auto& [s, n] : lines) {
    std::string l = s;
    if (l.size() < U(n))
      l.resize(U(n), ' ');
    o += l + "\n";
  }
  return o;
}
}  // namespace

PolarVectorResult polar_vectors(const std::string& path, int order, const PolarVectorOptions& opt) {
  if (order < 1 || order > 3)
    throw std::invalid_argument("polar: vectors exist for alpha, beta and gamma");
  if (opt.npoints < 10 || opt.sphere_radius <= 0)
    throw std::invalid_argument("polar: invalid number of points or sphere radius");
  const size_t need = order == 1 ? 9 : order == 2 ? 27 : 81;
  std::ifstream f(path);
  if (!f)
    throw ParseError(path, 0, "cannot open file");
  std::vector<double> t;
  for (std::string s; t.size() < need && std::getline(f, s);)
    for (auto k : detail::tokens(s)) {
      double x;
      if (!detail::parse_fortran_real(k, x))
        throw ParseError(path, 0, "not a number: " + std::string(k));
      t.push_back(x);
    }
  if (t.size() < need)
    throw ParseError(path, 0, "expected " + std::to_string(need) + " tensor components");
  PolarVectorResult r;
  int n = opt.npoints;
  const auto sphere = detail::unitspherept(n);
  r.points.resize(n, 3), r.vectors.resize(n, 3);
  for (int p = 0; p < n; ++p) {
    Vec3 q = sphere[U(p)];
    for (double& x : q)
      x = x * opt.sphere_radius;
    const double len = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
    std::vector<double> v = t;  // contract the last index with the unit vector until one index is left
    v.resize(need);
    while (v.size() > 3) {
      for (size_t i = 0; i < v.size() / 3; ++i)
        v[i] = v[3 * i] * (q[0] / len) + v[3 * i + 1] * (q[1] / len) + v[3 * i + 2] * (q[2] / len);
      v.resize(v.size() / 3);
    }
    for (int d = 0; d < 3; ++d)
      r.points(p, d) = q[U(d)], r.vectors(p, d) = v[U(d)] * opt.scale;
  }
  auto norm = [&](int p) {
    return std::sqrt(r.vectors(p, 0) * r.vectors(p, 0) + r.vectors(p, 1) * r.vectors(p, 1) +
                     r.vectors(p, 2) * r.vectors(p, 2));
  };
  double hi = 0, lo = 1e20;
  for (int p = 0; p < n; ++p)
    hi = std::max(hi, norm(p)), lo = std::min(lo, norm(p));
  r.report = " Actual number of points on unit sphere:" + fmt_I(n, 6) + "\n";
  r.report += " Minimal arrow length after scaling:" + fmt_F(lo, 12, 3) +
              "\n Maximal arrow length after scaling:" + fmt_F(hi, 12, 3) + "\n";
  if (opt.longest) {
    const double s = *opt.longest / hi;
    r.vectors *= s, hi = hi * s, lo = lo * s;
    r.report += " Current arrows on sphere have been further scaled by" + fmt_F(s, 12, 6) + "\n";
  }
  auto row = [](const Eigen::MatrixXd& m, int p) { return Vec3{m(p, 0), m(p, 1), m(p, 2)}; };
  r.sphere_script = "color Display Background white\n" + (opt.color ? vmd_colors() : std::string("draw color white\n"));
  for (int p = 0; p < n; ++p) {
    if (opt.color) {
      const long c = hi > lo ? std::lround((norm(p) - lo) / (hi - lo) * 1000) : 1;
      r.sphere_script += "draw color" + fmt_I(std::max(1L, c) + 50, 5) + "\n";
    }
    vmd_arrow(r.sphere_script, row(r.points, p), row(r.vectors, p), opt.radius);
  }
  auto at = [&](std::initializer_list<int> i) {
    size_t k = 0;
    for (int x : i)
      k = 3 * k + U(x);
    return t[k];
  };
  auto& rep = r.representation;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j)
      rep[U(i)] = rep[U(i)] + (order == 1   ? at({i, j})
                               : order == 2 ? at({i, j, j}) + at({j, j, i}) + at({j, i, j})
                                            : at({i, j, j, i}) + at({i, j, i, j}) + at({i, i, j, j}));
    if (order > 1)
      rep[U(i)] = rep[U(i)] / (order == 2 ? 3 : 15);
  }
  const std::string name = order == 1 ? "Alpha" : order == 2 ? "Beta" : "Gamma";
  r.report += " " + name + "_X:" + fmt_1PE(rep[0], 14, 6, 2) + "   " + name + "_Y:" + fmt_1PE(rep[1], 14, 6, 2) +
              "   " + name + "_Z:" + fmt_1PE(rep[2], 14, 6, 2) + " a.u.\n";
  std::string& s = r.vector_script;
  s = "draw color lime\n";
  const double k = opt.vector_scale;
  if (order == 2) {
    vmd_arrow(s, {0, 0, 0}, {rep[0] * k, rep[1] * k, rep[2] * k}, opt.vector_radius);
  } else {
    for (size_t d = 0; d < 3; ++d) {
      if (d)
        s += d == 1 ? "draw color pink\n" : "draw color cyan2\n";
      Vec3 v{};
      v[d] = rep[d] * k;
      vmd_arrow(s, {0, 0, 0}, v, opt.vector_radius * 0.7);
      v[d] = -rep[d] * k;
      vmd_arrow(s, {0, 0, 0}, v, opt.vector_radius * 0.7);
    }
  }
  return r;
}

// ---------------------------------------------------------------- densities (hyper_polar_dens)
namespace {
constexpr double kField = 0.003;  // a.u.
std::vector<int> fields_of(int order) {
  if (order == 1)
    return {-1, 1};
  if (order == 2)
    return {-1, 0, 1};
  if (order == 3)
    return {-2, -1, 1, 2};
  throw std::invalid_argument("polar: densities exist for alpha, beta and gamma");
}
void check_direction(int d) {
  if (d < 0 || d > 2)
    throw std::invalid_argument("polar: the direction must be x, y or z");
}
}  // namespace

std::vector<std::string> polar_density_names(int order, int direction) {
  check_direction(direction);
  std::vector<std::string> n;
  for (int f : fields_of(order))
    n.push_back(kAxis[direction] + (f == 0 ? std::string("_0") : (f > 0 ? "+" : "-") + std::to_string(std::abs(f))));
  return n;
}

std::vector<std::string> polar_density_inputs(const Wavefunction& w, int order, int direction, int charge,
                                              int multiplicity) {
  const auto names = polar_density_names(order, direction);
  const auto fields = fields_of(order);
  std::vector<std::string> out;
  for (size_t i = 0; i < fields.size(); ++i) {
    std::string t = "#P PBE1PBE/aug-cc-pVTZ int(ultrafine,acc2e=14) scf(noincfock,novaracc) out=wfx nosymm ";
    // Gaussian defines the direction of the field opposite to the usual convention
    if (fields[i] != 0)
      t += std::string("field=") + kAxis[direction] + (fields[i] < 0 ? "+" : "") +
           std::to_string(std::lround(-kField * fields[i] * 10000));
    t += "\n\n" + names[i] + "\n\n" + fmt_I(charge, 2) + fmt_I(multiplicity, 3) + "\n";
    for (const auto& a : w.atoms) {
      std::string s = a.symbol;
      s.resize(2, ' ');
      t += s + fmt_F(a.xyz_bohr[0] * kBohrToAngstrom, 12, 6) + fmt_F(a.xyz_bohr[1] * kBohrToAngstrom, 12, 6) +
           fmt_F(a.xyz_bohr[2] * kBohrToAngstrom, 12, 6) + "\n";
    }
    out.push_back(t + " \n" + names[i] + ".wfx\n\n\n");
  }
  return out;
}

Eigen::VectorXd polar_density(const std::string& folder, int order, int direction, bool contribution, const GridSpec& g,
                              int nthreads) {
  const auto names = polar_density_names(order, direction);
  const std::vector<double> weight = order == 1   ? std::vector<double>{-1, 1}
                                     : order == 2 ? std::vector<double>{1, -2, 1}
                                                  : std::vector<double>{-1, 2, -2, 1};
  Eigen::VectorXd v = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(g.size()));
  for (size_t i = 0; i < names.size(); ++i) {
    const std::string dir = folder.empty() || folder.back() == '/' ? folder : folder + "/";
    const Wavefunction w = read_wavefunction(dir + names[i] + ".wfx");
    std::vector<Vec3> pts(U(g.nx) * U(g.ny));
    for (int k = 0; k < g.nz; ++k) {
      size_t n = 0;
      for (int b = 0; b < g.ny; ++b)
        for (int a = 0; a < g.nx; ++a)
          pts[n++] = g.point(a, b, k);
      v.segment(static_cast<Eigen::Index>(n) * k, static_cast<Eigen::Index>(n)) +=
          weight[i] * density(w, pts, 0, EvalOptions{.nthreads = nthreads}).rho;
    }
  }
  v /= order == 1 ? 2 * kField : order == 2 ? kField * kField : 2 * (kField * kField * kField);
  if (contribution) {
    Eigen::Index n = 0;
    for (int k = 0; k < g.nz; ++k)
      for (int b = 0; b < g.ny; ++b)
        for (int a = 0; a < g.nx; ++a, ++n)
          v[n] = -g.point(a, b, k)[U(direction)] * v[n];
  }
  return v;
}

}  // namespace openmtf
