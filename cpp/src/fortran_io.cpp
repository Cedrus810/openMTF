// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "fortran_io.hpp"

#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <fstream>

namespace openmtf::detail {

LineReader::LineReader(const std::string& path) : path_(path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw ParseError(path, 0, "cannot open file");
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    lines_.push_back(std::move(line));
  }
}

const std::string& LineReader::next(const char* what) {
  if (pos_ >= lines_.size()) {
    ++pos_;
    throw ParseError(path_, line_no(), std::string("unexpected end of file while reading ") + what);
  }
  return lines_[pos_++];
}

bool LineReader::locate(std::string_view label, bool from_start) {
  size_t i = from_start ? 0 : pos_;
  for (; i < lines_.size(); ++i) {
    std::string_view head(lines_[i]);
    if (head.size() > 200) head = head.substr(0, 200);
    if (head.find(label) != std::string_view::npos) {
      pos_ = i;
      return true;
    }
  }
  pos_ = lines_.size();
  return false;
}

std::string_view field(const std::string& line, size_t start, size_t width) {
  if (start >= line.size()) return {};
  return std::string_view(line).substr(start, width);
}

static std::string_view trim(std::string_view s) {
  while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front()))) s.remove_prefix(1);
  while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) s.remove_suffix(1);
  return s;
}

bool parse_fortran_real(std::string_view f, double& out) {
  f = trim(f);
  if (f.empty()) {
    out = 0.0;
    return true;
  }
  std::string s(f);
  for (char& c : s)
    if (c == 'D' || c == 'd') c = 'E';
  // exponent letter omitted, e.g. "0.1234-100": a sign after a digit/point that is not right after 'E'
  for (size_t i = 1; i < s.size(); ++i) {
    if ((s[i] == '+' || s[i] == '-') && s[i - 1] != 'E' && s[i - 1] != 'e') {
      s.insert(i, 1, 'E');
      break;
    }
  }
  errno = 0;
  char* end = nullptr;
  out = std::strtod(s.c_str(), &end);
  return end == s.c_str() + s.size() && errno != ERANGE ? true : (end == s.c_str() + s.size());
}

bool parse_fortran_int(std::string_view f, long& out) {
  f = trim(f);
  if (f.empty()) {
    out = 0;
    return true;
  }
  std::string s(f);
  char* end = nullptr;
  out = std::strtol(s.c_str(), &end, 10);
  return end == s.c_str() + s.size();
}

template <class T, class Parse>
static std::vector<T> read_fixed(LineReader& r, int skip, int width, int per_line, size_t count, const char* what,
                                 Parse parse) {
  std::vector<T> v;
  v.reserve(count);
  while (v.size() < count) {
    const std::string& line = r.next(what);
    for (int k = 0; k < per_line && v.size() < count; ++k) {
      auto f = field(line, static_cast<size_t>(skip + k * width), static_cast<size_t>(width));
      T x{};
      if (!parse(f, x)) r.fail(std::string("bad number '") + std::string(f) + "' in " + what);
      v.push_back(x);
    }
  }
  return v;
}

std::vector<double> read_fixed_reals(LineReader& r, int skip, int width, int per_line, size_t count,
                                     const char* what) {
  return read_fixed<double>(r, skip, width, per_line, count, what, parse_fortran_real);
}

std::vector<long> read_fixed_ints(LineReader& r, int skip, int width, int per_line, size_t count, const char* what) {
  return read_fixed<long>(r, skip, width, per_line, count, what, parse_fortran_int);
}

std::vector<std::string_view> tokens(std::string_view s) {
  std::vector<std::string_view> t;
  size_t i = 0;
  while (i < s.size()) {
    while (i < s.size() && (std::isspace(static_cast<unsigned char>(s[i])) || s[i] == ',')) ++i;
    size_t j = i;
    while (j < s.size() && !std::isspace(static_cast<unsigned char>(s[j])) && s[j] != ',') ++j;
    if (j > i) t.push_back(s.substr(i, j - i));
    i = j;
  }
  return t;
}

std::vector<double> read_list_reals(LineReader& r, size_t count, const char* what) {
  std::vector<double> v;
  while (v.size() < count) {
    const std::string& line = r.next(what);
    for (auto t : tokens(line)) {
      if (v.size() == count) break;
      double x;
      if (!parse_fortran_real(t, x)) r.fail(std::string("bad number '") + std::string(t) + "' in " + what);
      v.push_back(x);
    }
  }
  return v;
}

}  // namespace openmtf::detail
