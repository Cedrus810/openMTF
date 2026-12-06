// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Fortran edit descriptors needed to reproduce Multiwfn's text output byte for byte.
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace openmtf::detail {

/// Non-finite values in any F/E edit descriptor: ifort writes NaN / Infinity / -Infinity right-justified
/// (Inf / -Inf when the field is too narrow).
inline bool fmt_nonfinite(double x, int w, std::string& out) {
  if (std::isfinite(x)) return false;
  std::string t = std::isnan(x) ? "NaN" : (x < 0 ? "-Infinity" : "Infinity");
  if (std::isinf(x) && static_cast<int>(t.size()) > w) t = x < 0 ? "-Inf" : "Inf";
  out = static_cast<int>(t.size()) < w ? std::string(static_cast<size_t>(w) - t.size(), ' ') + t : t;
  return true;
}

/// Iw: right-justified; w '*' when the number does not fit, as Fortran does.
inline std::string fmt_I(long long v, int w) {
  std::string s = std::to_string(v);
  if (static_cast<int>(s.size()) > w) return std::string(static_cast<size_t>(w), '*');
  return std::string(static_cast<size_t>(w) - s.size(), ' ') + s;
}

/// Fw.d (e.g. f12.6). ifort default -assume nominus0: an exact negative zero (-0.0) is printed without '-';
/// a tiny negative value that rounds to zero keeps its '-' (both verified against cube files of the original:
/// C6H5Br.mwfn has -0.0 coordinates -> "0.000000", AdNDP/B11-.fch tiny negatives -> "-0.000000").
inline std::string fmt_F(double x, int w, int d) {
  if (std::string nf; fmt_nonfinite(x, w, nf)) return nf;
  if (x == 0.0) x = 0.0;
  char b[64];
  std::snprintf(b, sizeof b, "%*.*f", w, d, x);
  std::string s = b;
  if (static_cast<int>(s.size()) > w) {  // Fortran: drop the optional leading zero, else fill with '*'
    const size_t z = s.find("0.");
    if (z != std::string::npos && (z == 0 || s[z - 1] == '-' || s[z - 1] == ' ')) s.erase(z, 1);
    if (static_cast<int>(s.size()) > w) s.assign(static_cast<size_t>(w), '*');
  }
  return s;
}

/// 1PEw.dEe (e.g. 1PE20.10E3): one digit before the point, d after, exponent with e digits (e = 2: 1PEw.d).
inline std::string fmt_1PE(double x, int w, int d, int e) {
  if (std::string nf; fmt_nonfinite(x, w, nf)) return nf;
  if (x == 0.0) x = 0.0;  // -0.0 prints as 0 (nominus0)
  char b[64];
  std::snprintf(b, sizeof b, "%.*E", d, x);  // [-]D.DDDE+XX
  std::string s = b;
  const size_t p = s.find('E');
  const int ex = std::atoi(s.c_str() + p + 1);
  std::string digits = std::to_string(std::abs(ex));
  while (static_cast<int>(digits.size()) < e) digits = "0" + digits;
  // e == 2 stands for the default exponent field (1PEw.d without Ee): an exponent beyond 99 is written with three
  // digits and without the letter E, as Fortran does (e.g. 1.23456789-101).
  std::string out = (e == 2 && std::abs(ex) > 99) ? s.substr(0, p) + (ex < 0 ? "-" : "+") + digits
                                                  : s.substr(0, p) + "E" + (ex < 0 ? "-" : "+") + digits;
  if (static_cast<int>(out.size()) < w) out = std::string(static_cast<size_t>(w) - out.size(), ' ') + out;
  return out;
}

/// Ew.d (0.DDDDE+XX; 3-digit exponents drop the 'E', as Fortran does).
inline std::string fmt_E(double x, int w, int d) {
  if (std::string nf; fmt_nonfinite(x, w, nf)) return nf;
  if (x == 0.0) x = 0.0;
  char b[64];
  std::string m;
  int e = 0;
  if (x == 0.0) {
    m = "0." + std::string(static_cast<size_t>(d), '0');
  } else {
    std::snprintf(b, sizeof b, "%.*E", d - 1, std::abs(x));
    std::string s = b;
    const size_t ep = s.find('E');
    e = std::stoi(s.substr(ep + 1)) + 1;
    m = "0." + s.substr(0, 1) + s.substr(2, ep - 2);
  }
  char eb[16];
  if (std::abs(e) < 100) std::snprintf(eb, sizeof eb, "E%c%02d", e < 0 ? '-' : '+', std::abs(e));
  else std::snprintf(eb, sizeof eb, "%c%03d", e < 0 ? '-' : '+', std::abs(e));
  std::string out = (x < 0 ? "-" : "") + m + eb;
  if (static_cast<int>(out.size()) < w) out = std::string(static_cast<size_t>(w) - out.size(), ' ') + out;
  return out;
}

/// write(c,"(D20.13)") x; read(c,*) x  — rounds to 13 significant digits (used by savecubmat).
inline double round_D20_13(double x) {
  char b[64];
  std::snprintf(b, sizeof b, "%.12E", x);
  return std::strtod(b, nullptr);
}

}  // namespace openmtf::detail
