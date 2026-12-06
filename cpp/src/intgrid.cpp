// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// Lebedev-Laikov grids: V.I. Lebedev, D.N. Laikov, Doklady Mathematics 59, 477 (1999) (Fortran by C. van Wuellen).
#include "openmtf/intgrid.hpp"

#include <array>
#include <cmath>

#include "openmtf/errors.hpp"
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

#include "openmtf/tables.hpp"

namespace openmtf {

namespace {

constexpr double kPi = 3.141592653589793;     // define.f90:27
constexpr double kB2A = 0.529177210903;       // define.f90:28

struct GenOh {  // per code: symbols of each generated point (0 none, +-1 a, +-2 b, +-3 c)
  std::vector<std::array<int, 3>> sym[7];
};

int sym_of(std::string_view s) {
  if (s == "0") return 0;
  const int sign = s[0] == '-' ? -1 : 1;
  const char c = s.back();
  return sign * (c == 'a' ? 1 : c == 'b' ? 2 : 3);
}

// tokenized rows of a table whose lines hold words (lebedev tables contain symbols, not only numbers)
std::vector<std::vector<std::string>> words(std::string_view name) {
  std::vector<std::vector<std::string>> rows;
  std::string_view t = data_table_text(name);
  size_t pos = 0;
  while (pos < t.size()) {
    size_t e = t.find('\n', pos);
    if (e == std::string_view::npos) e = t.size();
    std::string_view line = t.substr(pos, e - pos);
    pos = e + 1;
    if (line.empty() || line[0] == '#') continue;
    std::vector<std::string> w;
    size_t i = 0;
    while (i < line.size()) {
      while (i < line.size() && line[i] == ' ') ++i;
      size_t j = i;
      while (j < line.size() && line[j] != ' ') ++j;
      if (j > i) w.emplace_back(line.substr(i, j - i));
      i = j;
    }
    if (!w.empty()) rows.push_back(std::move(w));
  }
  return rows;
}

const GenOh& gen_oh_table() {
  static const GenOh g = [] {
    GenOh t;
    for (const auto& r : words("lebedev_gen_oh"))  // code index x y z
      t.sym[std::stoi(r.at(0))].push_back({sym_of(r.at(2)), sym_of(r.at(3)), sym_of(r.at(4))});
    return t;
  }();
  return g;
}

}  // namespace

void lebedev(int npt, std::vector<Vec3>& dirs, std::vector<double>& weights) {
  static const std::map<int, std::vector<std::pair<std::string, std::string>>> rules = [] {
    std::map<int, std::vector<std::pair<std::string, std::string>>> m;
    for (const auto& r : words("lebedev_rules")) m[std::stoi(r.at(0))].emplace_back(r.at(1), r.at(2));
    return m;
  }();
  auto it = rules.find(npt);
  if (it == rules.end()) throw std::invalid_argument("invalid Lebedev grid, check sphpot: " + std::to_string(npt));
  const GenOh& g = gen_oh_table();
  dirs.clear();
  weights.clear();
  double A = 0, B = 0, V = 0;  // caller's variables; gen_oh writes A (codes 1-3) and B (codes 4-5) by reference
  for (const auto& [op, val] : it->second) {
    if (op == "A") A = std::stod(val);
    else if (op == "B") B = std::stod(val);
    else if (op == "V") V = std::stod(val);
    else {  // CALL GEN_OH(code)
      const int code = std::stoi(val);
      double c = 0;
      switch (code) {
        case 1: A = 1.0; break;
        case 2: A = std::sqrt(0.5); break;
        case 3: A = std::sqrt(1.0 / 3.0); break;
        case 4: B = std::sqrt(1.0 - 2.0 * A * A); break;
        case 5: B = std::sqrt(1.0 - A * A); break;
        case 6: c = std::sqrt(1.0 - A * A - B * B); break;
        default: throw std::logic_error("gen_oh code");
      }
      const double val3[4] = {0.0, A, B, c};
      for (const auto& s : g.sym[code]) {
        Vec3 p;
        for (int k = 0; k < 3; ++k) {
          const int q = s[static_cast<size_t>(k)];
          p[static_cast<size_t>(k)] = q == 0 ? 0.0 : (q > 0 ? val3[q] : -val3[-q]);
        }
        dirs.push_back(p);
        weights.push_back(V);
      }
    }
  }
  if (static_cast<int>(dirs.size()) != npt) throw std::logic_error("Lebedev point count mismatch");
}

CentreGrid centre_grid(int radpot, int sphpot, double radcut) {
  std::vector<Vec3> d;
  std::vector<double> aw;
  lebedev(sphpot, d, aw);
  CentreGrid g;
  g.radpot = radpot;
  g.sphpot = sphpot;
  g.pts.resize(static_cast<size_t>(radpot) * static_cast<size_t>(sphpot));
  g.w.resize(g.pts.size());
  const double parm = 1.0;
  for (int i = 1; i <= radpot; ++i) {
    const double radx = std::cos(i * kPi / (radpot + 1));
    const double radr = (1 + radx) / (1 - radx) * parm;
    const double radw = 2 * kPi / (radpot + 1) * (parm * parm * parm) * std::pow(1 + radx, 2.5) /
                        std::pow(1 - radx, 3.5) * 4 * kPi;
    for (int j = 0; j < sphpot; ++j) {
      const size_t k = static_cast<size_t>(i - 1) * static_cast<size_t>(sphpot) + static_cast<size_t>(j);
      g.pts[k] = {radr * d[static_cast<size_t>(j)][0], radr * d[static_cast<size_t>(j)][1], radr * d[static_cast<size_t>(j)][2]};
      g.w[k] = radw * aw[static_cast<size_t>(j)];
    }
    if (radcut != 0.0 && g.iradcut == 0 && radr < radcut) g.iradcut = i - 1;
  }
  return g;
}

namespace {

const std::vector<double>& covr_tianlu_bohr() {
  static const std::vector<double> r = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_covr_tianlu")) v.push_back(row.at(1) / kB2A);  // covr_tianlu/b2a
    return v;
  }();
  return r;
}

// BeckePvec (sub.f90:3191), nbeckeiter = 3; returns normalized weights of all atoms at r
void becke_pvec(const Wavefunction& w, const Vec3& r, const std::vector<double>& atomdist, std::vector<double>& P,
                std::vector<double>& smat, std::vector<double>& rdist, std::vector<double>& rad,
                const std::vector<double>* radii = nullptr, int nbeckeiter = 3) {
  const int n = w.natoms();
  const auto& covr = radii ? *radii : covr_tianlu_bohr();
  rdist.resize(static_cast<size_t>(n));
  rad.resize(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const Atom& a = w.atoms[static_cast<size_t>(i)];
    if (a.Z < 0 || a.Z >= static_cast<int>(covr.size())) throw std::invalid_argument("Becke weight: no radius for Z");
    rad[static_cast<size_t>(i)] = covr[static_cast<size_t>(a.Z)];
    const double dx = r[0] - a.xyz_bohr[0], dy = r[1] - a.xyz_bohr[1], dz = r[2] - a.xyz_bohr[2];
    rdist[static_cast<size_t>(i)] = std::sqrt(dx * dx + dy * dy + dz * dz);
  }
  smat.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 1.0);  // smat(i,j) at [i + n*j]
  auto S = [&](int i, int j) -> double& { return smat[static_cast<size_t>(i) + static_cast<size_t>(n) * static_cast<size_t>(j)]; };
  for (int ii = 0; ii < n; ++ii)
    for (int jj = ii + 1; jj < n; ++jj) {
      const double dist = atomdist[static_cast<size_t>(jj) + static_cast<size_t>(n) * static_cast<size_t>(ii)];
      const double diff = rdist[static_cast<size_t>(ii)] - rdist[static_cast<size_t>(jj)];
      if (diff > dist) {
        S(ii, jj) = 0;
        continue;
      } else if (-diff > dist) {
        S(jj, ii) = 0;
        continue;
      }
      double rmiu = diff / dist;
      if (dist < 8 && w.atoms[static_cast<size_t>(ii)].Z != w.atoms[static_cast<size_t>(jj)].Z) {
        const double chi = rad[static_cast<size_t>(ii)] / rad[static_cast<size_t>(jj)];
        const double uij = (chi - 1) / (chi + 1);
        double aij = uij / (uij * uij - 1);
        if (aij > 0.5) aij = 0.5;
        else if (aij < -0.5) aij = -0.5;
        rmiu = rmiu + aij * (1 - rmiu * rmiu);
      }
      // Source: tmps=1.5D0*rmiu-0.5D0*rmiu**3 (x3). The official binary is built by ifort -O2 (default
      // -fp-model fast=1, reassociation allowed); the Horner form below reproduces its Becke weights far better
      // (C2H2 intpt.txt: 720 -> 64 differing lines out of 105896, all |diff| <= 1.1e-16 where 1-t cancels).
      double t;
      if (nbeckeiter == 3) {
        t = rmiu * (1.5 - 0.5 * (rmiu * rmiu));
        t = t * (1.5 - 0.5 * (t * t));
        t = t * (1.5 - 0.5 * (t * t));
      } else {  // do iter=1,nbeckeiter: tmps=1.5D0*tmps-0.5D0*tmps**3 (same Horner form as above)
        t = rmiu;
        for (int it = 0; it < nbeckeiter; ++it) t = t * (1.5 - 0.5 * (t * t));
      }
      S(ii, jj) = 0.5 * (1 - t);
      S(jj, ii) = 1 - S(ii, jj);
    }
  P.assign(static_cast<size_t>(n), 1.0);
  for (int i = 0; i < n; ++i)
    for (int k = 0; k < n; ++k) P[static_cast<size_t>(k)] *= S(k, i);  // Pvec(:)=Pvec(:)*smat(:,i)
  double tmp = 0;
  for (double v : P) tmp += v;
  for (double& v : P) v /= tmp;
}

std::vector<double> atom_distances(const Wavefunction& w) {  // atomdist(i,j,1), stored [i + n*j]
  const int n = w.natoms();
  std::vector<double> d(static_cast<size_t>(n) * static_cast<size_t>(n));
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      const Vec3& a = w.atoms[static_cast<size_t>(i)].xyz_bohr;
      const Vec3& b = w.atoms[static_cast<size_t>(j)].xyz_bohr;
      d[static_cast<size_t>(i) + static_cast<size_t>(n) * static_cast<size_t>(j)] =
          std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
    }
  return d;
}

}  // namespace

BeckeWeights::BeckeWeights(const Wavefunction& w) : w_(w), ad_(atom_distances(w)) {}
BeckeWeights::BeckeWeights(const Wavefunction& w, std::vector<double> radii_by_z, int nbeckeiter)
    : w_(w), ad_(atom_distances(w)), radii_(std::move(radii_by_z)), niter_(nbeckeiter), custom_(true) {}

void BeckeWeights::operator()(const Vec3& r, std::vector<double>& P) const {
  std::vector<double> s, rd, rad;
  becke_pvec(w_, r, ad_, P, s, rd, rad, custom_ ? &radii_ : nullptr, niter_);
}

const std::vector<double>& covr_tianlu_table() { return covr_tianlu_bohr(); }

double becke_weight(const Wavefunction& w, int iatm, const Vec3& r) {
  std::vector<double> P, s, rd, rad;
  becke_pvec(w, r, atom_distances(w), P, s, rd, rad);
  return P.at(static_cast<size_t>(iatm));
}

MolecularGrid becke_grid(const Wavefunction& w, int radpot, int sphpot, double radcut, int nthreads, bool allow_periodic) {
  // gen1catmwei (sub.f90:3129): the original stops the program
  if (w.cell.dims > 0 && !allow_periodic) throw std::invalid_argument("Error: Becke atom weighting function does not support periodic system!");
  const CentreGrid cg = centre_grid(radpot, sphpot, radcut);
  const std::vector<double> ad = atom_distances(w);
  MolecularGrid g;
  g.radpot = radpot;
  g.sphpot = sphpot;
  g.iradcut = cg.iradcut;
  const size_t first = static_cast<size_t>(cg.iradcut) * static_cast<size_t>(sphpot);
  const size_t per = cg.pts.size() - first;
  const size_t total = per * static_cast<size_t>(w.natoms());
  g.atom.resize(total);
  g.pts.resize(total);
  g.w_grid.resize(total);
  g.w_becke.resize(total);
  for (int ia = 0; ia < w.natoms(); ++ia) {
    const Vec3& c = w.atoms[static_cast<size_t>(ia)].xyz_bohr;
    for (size_t k = 0; k < per; ++k) {
      const size_t o = static_cast<size_t>(ia) * per + k;
      const Vec3& p = cg.pts[first + k];
      g.atom[o] = ia;
      g.pts[o] = {p[0] + c[0], p[1] + c[1], p[2] + c[2]};  // gridatmorg%x + a(iatm)%x
      g.w_grid[o] = cg.w[first + k];
    }
  }
#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> P, s, rd, rad;
#pragma omp for schedule(dynamic, 256)
    for (size_t o = 0; o < total; ++o) {
      becke_pvec(w, g.pts[o], ad, P, s, rd, rad);
      g.w_becke[o] = P[static_cast<size_t>(g.atom[o])];
    }
  }
  return g;
}

IntegralResult integrate(const Wavefunction& w, Func f, const MolecularGrid& g, const FuncParams& par,
                         const EvalOptions& opt) {
  FuncParams p = par;
  p.esp_code = EspCode::Old;  // intfunc never calls doinitlibreta, so ESP is eleesp1 there
  const Eigen::VectorXd v = evaluate(w, f, g.pts, p, opt);
  IntegralResult R;
  R.per_atom.assign(static_cast<size_t>(w.natoms()), 0.0);
  R.accumulated.assign(static_cast<size_t>(w.natoms()), 0.0);
  const bool elf = (f == Func::ELF || f == Func::LOL);
  double intval = 0, intvalold = 0, elfsqr = 0, elfsqrr2 = 0;
  int cur = -1;
  auto close_centre = [&] {
    if (cur < 0) return;
    R.accumulated[static_cast<size_t>(cur)] = intval;
    R.per_atom[static_cast<size_t>(cur)] = intval - intvalold;
    intvalold = intval;
  };
  for (size_t o = 0; o < g.pts.size(); ++o) {
    if (g.atom[o] != cur) {
      close_centre();
      cur = g.atom[o];
    }
    const double fv = v(static_cast<Eigen::Index>(o));
    intval = intval + fv * g.w_becke[o] * g.w_grid[o];  // funcval*weigrid*gridatmorg%value
    if (elf) {  // tmp=funcval**2*weigrid*value; r2=x**2+y**2+z**2 of the shifted point
      const double tmp = fv * fv * g.w_becke[o] * g.w_grid[o];
      const Vec3& q = g.pts[o];
      const double r2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
      elfsqr = elfsqr + tmp;
      elfsqrr2 = elfsqrr2 + tmp * r2;
    }
  }
  close_centre();
  R.total = intval;
  R.elf_sqr = elfsqr;
  R.elf_sqr_r2 = elfsqrr2;
  return R;
}

}  // namespace openmtf
