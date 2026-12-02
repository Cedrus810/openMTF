// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Private helpers to read text files the way Multiwfn's Fortran READ statements do:
// fixed-width fields (e.g. "(20x,20i3)", "(5E16.8)") spanning several records, list-directed tokens,
// and `loclabel` (search a substring within the first 200 characters of each line).
#pragma once
#include <string>
#include <string_view>
#include <vector>

#include "openmtf/errors.hpp"

namespace openmtf::detail {

class LineReader {
 public:
  explicit LineReader(const std::string& path);

  /// Next record; throws ParseError("unexpected end of file") past the end.
  const std::string& next(const char* what = "record");
  bool eof() const { return pos_ >= lines_.size(); }
  /// Fortran BACKSPACE: the next call to next() returns the previous record again.
  void back() {
    if (pos_ > 0) --pos_;
  }
  /// 1-based number of the record returned by the last next() (0 before the first).
  long line_no() const { return static_cast<long>(pos_); }
  const std::string& path() const { return path_; }

  /// Multiwfn loclabel: search lines whose first 200 chars contain `label`; on success the next call to next()
  /// returns that line. from_start=true rewinds first (Fortran default). Returns false (position unchanged
  /// semantics as in Fortran: at EOF) if not found.
  bool locate(std::string_view label, bool from_start = true);

  [[noreturn]] void fail(const std::string& what) const { throw ParseError(path_, line_no(), what); }

 private:
  std::string path_;
  std::vector<std::string> lines_;
  size_t pos_ = 0;
};

/// Fortran-style real: blanks -> 0, D/d exponent accepted, "1.0-100" (exponent letter omitted) accepted.
/// Returns false if the field is not a number.
bool parse_fortran_real(std::string_view field, double& out);
bool parse_fortran_int(std::string_view field, long& out);

/// Read `count` values with a repeated fixed format "(skip x, per_line fields of width w)", consuming as many
/// records as needed (each record restarts the format), like Fortran formatted READ of an array.
std::vector<double> read_fixed_reals(LineReader& r, int skip, int width, int per_line, size_t count, const char* what);
std::vector<long> read_fixed_ints(LineReader& r, int skip, int width, int per_line, size_t count, const char* what);

/// Fixed-width field [start, start+width) of a line (blank-padded if the line is shorter).
std::string_view field(const std::string& line, size_t start, size_t width);

/// Whitespace/comma separated tokens (Fortran list-directed input, without repeat counts).
std::vector<std::string_view> tokens(std::string_view s);

/// List-directed read of `count` reals starting at the reader's next record, spanning records.
std::vector<double> read_list_reals(LineReader& r, size_t count, const char* what);

}  // namespace openmtf::detail
