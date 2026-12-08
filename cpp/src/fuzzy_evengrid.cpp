// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// fuzzy.f90 AOMFOM_evengrid and the shared pieces of intatmspace_evengrid (periodic systems, ipartition=3).
#include "fuzzy_evengrid.hpp"

#include <cmath>

#include "openmtf/density.hpp"
#include "openmtf/tables.hpp"

#include "fortran_fmt.hpp"
#include "linalg3.hpp"
#include "pbc.hpp"
#include "promol.hpp"

namespace openmtf::detail {

namespace {
std::string F(double x, int w, int d) { return fmt_F(x, w, d); }
std::string I(long v, int w) {
  std::string s = std::to_string(v);
  return s.size() >= static_cast<size_t>(w) ? s : std::string(static_cast<size_t>(w) - s.size(), ' ') + s;
}
const std::vector<double>& rhocut_table() {
  static const std::vector<double> v = [] {
    std::vector<double> t;
    for (const auto& row : data_table("element_atmrhocut")) t.push_back(row.at(1));
    return t;
  }();
  return v;
}
}  // namespace

std::string evengrid_warning(const Wavefunction& w) {
  for (const Atom& a : w.atoms)
    if (a.Z > 4 && a.Z == static_cast<int>(std::lround(a.nuclear_charge)))
      return " Warning: This function employs evenly distributed grids for integration, it does not work well for all-electron wavefunction!\n"
             " Press ENTER button to continue\n";
  return "";
}

void evengrid_atmrho(const Wavefunction& w, const Vec3& p, std::vector<double>& atmrho, const std::vector<RadialDensity>* rad) {
  const int n = w.natoms();
  const PbcFlags pf = pbc_flags(w.cell);
  const int nx = pf.x ? w.pbc_n[0] : 0, ny = pf.y ? w.pbc_n[1] : 0, nz = pf.z ? w.pbc_n[2] : 0;
  const std::vector<double>& rhocut = rhocut_table();
  atmrho.assign(static_cast<size_t>(n), 0.0);
  for (int ic = -nx; ic <= nx; ++ic)
    for (int jc = -ny; jc <= ny; ++jc)
      for (int kc = -nz; kc <= nz; ++kc) {
        const Vec3 t = tvec_pbc(w.cell, ic, jc, kc);
        for (int ia = 0; ia < n; ++ia) {
          const Atom& a = w.atoms[static_cast<size_t>(ia)];
          const double dx = a.xyz_bohr[0] + t[0] - p[0], dy = a.xyz_bohr[1] + t[1] - p[1], dz = a.xyz_bohr[2] + t[2] - p[2];
          const double d2 = dx * dx + dy * dy + dz * dz;
          const double cut = rhocut.at(static_cast<size_t>(a.Z));
          if (d2 > cut * cut) continue;
          atmrho[static_cast<size_t>(ia)] += rad ? radial_value((*rad)[static_cast<size_t>(ia)], std::sqrt(d2))
                                                 : interp_radial_density(a.Z, std::sqrt(d2));
        }
      }
}

double evengrid_dvol(const GridSpec& g) {
  Mat3 m{};
  for (size_t r = 0; r < 3; ++r)
    for (size_t c = 0; c < 3; ++c) m[r][c] = g.gv[c][r];
  return std::abs(detmat3(m));
}

void aom_evengrid(const Wavefunction& w, const std::vector<bool>& todo, int na, int nb, int iendalpha, bool beta,
                  bool closed_print, double spacing, int nthreads, std::vector<Eigen::MatrixXd>& A,
                  std::vector<Eigen::MatrixXd>& B, std::ostringstream& rep, const std::vector<RadialDensity>* rad) {
  constexpr double thres = 3e-6;
  constexpr long ompstacksize = 400000000;  // settings.ini
  const int n = w.natoms();
  rep << " \n";
  const GridSpec g = grid_pbc(w, 4, spacing);
  const double dvol = evengrid_dvol(g);
  w.pbc_neigh = true;  // gen_neigh_GTF
  int ndo = 0;
  for (bool b : todo) ndo += b ? 1 : 0;
  rep << " \n Calculating atomic overlap matrix (AOM)...\n";
  rep << " Number of atoms will be considered in atomic loop:" << I(ndo, 7) << "\n";
  if (closed_print) {
    rep << " Number of orbitals will be considered:" << I(na, 7) << "\n";
  } else {
    rep << " Number of alpha orbitals will be considered:" << I(na, 7) << "\n";
    rep << " Number of bete orbitals will be considered: " << I(nb, 7) << "\n";
  }
  rep << " Threshold of atomic weight in looping atoms:" << F(thres, 12, 8) << "\n";
  const double tmpmem = 8.0 * (static_cast<double>(na) * na + static_cast<double>(nb) * nb);
  rep << " OpenMP stacksize for each thread: " << F(static_cast<double>(ompstacksize) / 1024 / 1024, 10, 2) << " MB\n";
  rep << " Each OpenMP thread needs at least" << F(tmpmem / 1024 / 1024, 12, 1) << " MB memory\n";
  const int per = static_cast<int>(std::min<double>(std::floor(ompstacksize / tmpmem), n));
  const int nbatch = static_cast<int>(std::ceil(static_cast<double>(n) / per));
  if (nbatch > 1)
    rep << " Note: If you have enough physical memory, after properly increasing OpenMP stacksize, number of batches can be "
           "reduced, making total computational time lower\n";
  rep << " Maximum number of atoms per batch:" << I(per, 6) << "\n";
  rep << " Number of batches:" << I(nbatch, 6) << "\n";

  A.assign(static_cast<size_t>(n), Eigen::MatrixXd::Zero(na, na));
  B.assign(static_cast<size_t>(n), Eigen::MatrixXd::Zero(nb, nb));
  std::vector<int> oa(static_cast<size_t>(na)), ob(static_cast<size_t>(nb));
  for (int i = 0; i < na; ++i) oa[static_cast<size_t>(i)] = i;
  for (int i = 0; i < nb; ++i) ob[static_cast<size_t>(i)] = iendalpha + i;
  EvalOptions eo;
  eo.nthreads = nthreads;
  for (int ib = 0; ib < nbatch; ++ib) {
    const int beg = ib * per, end = std::min(beg + per, n);  // [beg, end)
    rep << "\n Performing batch" << I(ib + 1, 4) << " /" << I(nbatch, 4) << ", from atom" << I(beg + 1, 6) << " to" << I(end, 6) << "\n";
    // Points are processed plane by plane (k outer, then j, then i as the original loops)
    for (int k = 0; k < g.nz; ++k) {
      std::vector<Vec3> pts;
      std::vector<std::vector<double>> wts;  // weights of the batch atoms at the kept points
      std::vector<double> atmrho;
      for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
          const Vec3 p = g.point(i, j, k);
          evengrid_atmrho(w, p, atmrho, rad);
          double pro = 0;
          for (double x : atmrho) pro += x;
          if (pro < 1e-6) continue;
          bool calc = false;
          std::vector<double> wei(static_cast<size_t>(end - beg));
          for (int ia = beg; ia < end; ++ia) {
            wei[static_cast<size_t>(ia - beg)] = atmrho[static_cast<size_t>(ia)] / pro;
            if (wei[static_cast<size_t>(ia - beg)] > thres && todo[static_cast<size_t>(ia)]) calc = true;
          }
          if (!calc) continue;
          pts.push_back(p);
          wts.push_back(std::move(wei));
        }
      if (pts.empty()) continue;
      auto accumulate = [&](const std::vector<int>& orbs, std::vector<Eigen::MatrixXd>& M) {
        const int m = static_cast<int>(orbs.size());
        if (m == 0) return;
        const Eigen::MatrixXd ov = orbital_values(w, pts, orbs, eo);  // npts x m
        for (size_t q = 0; q < pts.size(); ++q) {
          const auto qi = static_cast<Eigen::Index>(q);
          for (int ia = beg; ia < end; ++ia) {
            if (!todo[static_cast<size_t>(ia)]) continue;
            const double wv = wts[q][static_cast<size_t>(ia - beg)];
            if (wv < thres) continue;
            Eigen::MatrixXd& T = M[static_cast<size_t>(ia)];
            for (int jmo = 0; jmo < m; ++jmo) {
              const double tv = ov(qi, jmo) * wv;
              for (int imo = jmo; imo < m; ++imo) T(imo, jmo) = T(imo, jmo) + ov(qi, imo) * tv;
            }
          }
        }
      };
      accumulate(oa, A);
      if (beta) accumulate(ob, B);
    }
  }
  auto finish = [&](std::vector<Eigen::MatrixXd>& M, int m) {
    for (auto& T : M) {
      for (int jmo = 0; jmo < m; ++jmo)
        for (int imo = jmo + 1; imo < m; ++imo) T(jmo, imo) = T(imo, jmo);
      T = T * dvol;
    }
  };
  finish(A, na);
  if (beta) finish(B, nb);
}

Eigen::MatrixXd orbcomp_evengrid(const Wavefunction& w, const std::vector<int>& orbs, double spacing, int nthreads,
                                 std::vector<double>* sums) {
  const int n = w.natoms(), m = static_cast<int>(orbs.size());
  const GridSpec g = grid_pbc(w, 4, spacing);
  const double dvol = evengrid_dvol(g);
  w.pbc_neigh = true;  // gen_neigh_GTF
  Eigen::MatrixXd comp = Eigen::MatrixXd::Zero(m, n);  // atmcomp_tmp(orbital, atom)
  EvalOptions eo;
  eo.nthreads = nthreads;
  std::vector<double> atmrho;
  for (int k = 0; k < g.nz; ++k) {
    std::vector<Vec3> pts;
    std::vector<std::vector<double>> wts;
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) {
        const Vec3 p = g.point(i, j, k);
        evengrid_atmrho(w, p, atmrho);
        double pro = 0;
        for (double x : atmrho) pro += x;
        if (!(pro > 0)) continue;
        std::vector<double> wv(static_cast<size_t>(n));
        for (int ia = 0; ia < n; ++ia) wv[static_cast<size_t>(ia)] = atmrho[static_cast<size_t>(ia)] / pro;
        pts.push_back(p);
        wts.push_back(std::move(wv));
      }
    if (pts.empty() || m == 0) continue;
    const Eigen::MatrixXd ov = orbital_values(w, pts, orbs, eo);
    for (size_t q = 0; q < pts.size(); ++q)
      for (int ia = 0; ia < n; ++ia)
        for (int io = 0; io < m; ++io) {
          const double v = ov(static_cast<Eigen::Index>(q), io);
          comp(io, ia) = comp(io, ia) + wts[q][static_cast<size_t>(ia)] * (v * v);
        }
  }
  Eigen::MatrixXd out(n, m);  // atmcomp = dvol * transpose(atmcomp_tmpsum), then normalized per orbital
  for (int io = 0; io < m; ++io) {
    for (int ia = 0; ia < n; ++ia) out(ia, io) = dvol * comp(io, ia);
    double allsum = 0;
    for (int ia = 0; ia < n; ++ia) allsum += out(ia, io);
    if (sums) sums->push_back(allsum);
    if (allsum == 0) continue;
    for (int ia = 0; ia < n; ++ia) out(ia, io) = out(ia, io) / allsum;
  }
  return out;
}

}  // namespace openmtf::detail
