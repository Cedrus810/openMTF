// Test helper: write a small .wfn file in the AIMPAC fixed format Multiwfn reads.
#pragma once
#include <cstdio>
#include <string>
#include <vector>

struct TAtom {
  const char* name;
  double x, y, z, charge;
};
struct TPrim {
  int center, type;  // 1-based center, .wfn type code
  double exp;
};
struct TMO {
  double occ, ene;
  std::vector<double> c;
};

inline void write_wfn(const std::string& path, const std::vector<TAtom>& at, const std::vector<TPrim>& pr,
                      const std::vector<TMO>& mo, bool truncate_coefs = false) {
  FILE* f = std::fopen(path.c_str(), "w");
  std::fprintf(f, "synthetic test wavefunction\n");
  std::fprintf(f, "GAUSSIAN %14zu MOL ORBITALS %6zu PRIMITIVES %8zu NUCLEI\n", mo.size(), pr.size(), at.size());
  for (size_t i = 0; i < at.size(); ++i) {
    char name[64];
    std::snprintf(name, sizeof name, "  %-2s %4zu    (CENTRE%3zu)", at[i].name, i + 1, i + 1);
    std::fprintf(f, "%-24.24s%12.8f%12.8f%12.8f%10s%5.1f\n", name, at[i].x, at[i].y, at[i].z, "  CHARGE =", at[i].charge);
  }
  auto ints = [&](const char* label, auto get) {
    for (size_t j = 0; j < pr.size(); j += 20) {
      std::fprintf(f, "%-20s", label);
      for (size_t k = j; k < j + 20 && k < pr.size(); ++k) std::fprintf(f, "%3d", get(pr[k]));
      std::fprintf(f, "\n");
    }
  };
  ints("CENTRE ASSIGNMENTS", [](const TPrim& p) { return p.center; });
  ints("TYPE ASSIGNMENTS", [](const TPrim& p) { return p.type; });
  for (size_t j = 0; j < pr.size(); j += 5) {
    std::fprintf(f, "EXPONENTS ");
    for (size_t k = j; k < j + 5 && k < pr.size(); ++k) std::fprintf(f, "%14.7E", pr[k].exp);
    std::fprintf(f, "\n");
  }
  for (size_t i = 0; i < mo.size(); ++i) {
    std::fprintf(f, "MO%5zu     MO 0.0        OCC NO = %13.8f  ORB. SY. ENERGY = %12.6f\n", i + 1, mo[i].occ, mo[i].ene);
    const size_t n = truncate_coefs && i + 1 == mo.size() ? mo[i].c.size() / 2 : mo[i].c.size();
    for (size_t j = 0; j < n; j += 5) {
      for (size_t k = j; k < j + 5 && k < n; ++k) std::fprintf(f, "%16.8E", mo[i].c[k]);
      std::fprintf(f, "\n");
    }
    if (truncate_coefs && i + 1 == mo.size()) {
      std::fclose(f);
      return;
    }
  }
  std::fprintf(f, "END DATA\n");
  std::fprintf(f, " THE SCF ENERGY =   -1.234567890123 THE VIRIAL(-V/T)=   2.00123456\n");
  std::fclose(f);
}
