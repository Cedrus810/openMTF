// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/tables.hpp"

#include <charconv>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>

namespace openmtf {
namespace detail {
extern const std::pair<std::string_view, std::string_view> kDataTables[];
extern const int kNumDataTables;
}  // namespace detail

namespace {

std::vector<std::vector<double>> parse(std::string_view name, std::string_view text) {
  std::vector<std::vector<double>> rows;
  size_t pos = 0;
  int lineno = 0;
  while (pos < text.size()) {
    size_t end = text.find('\n', pos);
    if (end == std::string_view::npos) end = text.size();
    std::string_view line = text.substr(pos, end - pos);
    pos = end + 1;
    ++lineno;
    if (line.empty() || line[0] == '#') continue;
    std::vector<double> row;
    size_t i = 0;
    while (i < line.size()) {
      while (i < line.size() && (line[i] == ' ' || line[i] == '\t' || line[i] == '\r')) ++i;
      if (i >= line.size()) break;
      size_t j = i;
      while (j < line.size() && line[j] != ' ' && line[j] != '\t' && line[j] != '\r') ++j;
      const char* b = line.data() + i;
      if (*b == '+') ++b;  // from_chars does not accept a leading '+'
      double v = 0;
      auto [p, ec] = std::from_chars(b, line.data() + j, v);
      if (ec != std::errc() || p != line.data() + j)
        throw std::runtime_error("data table " + std::string(name) + " line " + std::to_string(lineno) +
                                 ": bad number '" + std::string(line.substr(i, j - i)) + "'");
      row.push_back(v);
      i = j;
    }
    if (!row.empty()) rows.push_back(std::move(row));
  }
  return rows;
}

}  // namespace

std::string_view data_table_text(std::string_view name) {
  for (int i = 0; i < detail::kNumDataTables; ++i)
    if (detail::kDataTables[i].first == name) return detail::kDataTables[i].second;
  throw std::out_of_range("unknown data table: " + std::string(name));
}

const std::vector<std::vector<double>>& data_table(std::string_view name) {
  static std::mutex mu;
  static std::map<std::string, std::vector<std::vector<double>>, std::less<>> cache;
  std::lock_guard<std::mutex> lock(mu);
  auto it = cache.find(name);
  if (it == cache.end()) it = cache.emplace(std::string(name), parse(name, data_table_text(name))).first;
  return it->second;  // std::map nodes are stable
}

const EdfFunctions* edf_lookup(int Z, int ncore) {
  static const std::map<std::pair<int, int>, EdfFunctions> lib = [] {
    std::map<std::pair<int, int>, EdfFunctions> m;
    for (const auto& r : data_table("edf_library")) {  // ncore Z index exponent coefficient
      auto& e = m[{static_cast<int>(r.at(1)), static_cast<int>(r.at(0))}];
      if (static_cast<size_t>(r.at(2)) != e.exps.size() + 1)
        throw std::runtime_error("data table edf_library: indices not consecutive");
      e.exps.push_back(r.at(3));
      e.coefs.push_back(r.at(4));
    }
    return m;
  }();
  auto it = lib.find({Z, ncore});
  return it == lib.end() ? nullptr : &it->second;
}

}  // namespace openmtf
