// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Fuzzy atomic space analysis, main menu 15 (fuzzy.f90 fuzzyana, isolated systems). One fuzzyana(iwork=0) session per
// call: the settings of FuzzyOptions are applied first (menu -1..-6), then one task is run. Accumulation orders follow
// the original run with nthreads=1 (per-centre private sums added to the totals after each centre).
#include "openmtf/fuzzy.hpp"

#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>

#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/io.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/tables.hpp"

#include "atomic_partition.hpp"
#include "showmat.hpp"
#include "fortran_fmt.hpp"
#include "orbeval.hpp"
#include "linalg3.hpp"
#include "pbc.hpp"
#include "openmtf/grids.hpp"
#include "promol.hpp"
#include "fuzzy_evengrid.hpp"

extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);

namespace openmtf {

namespace {

constexpr double kPi = 3.141592653589793;  // define.f90 pi
constexpr double kB2A = 0.529177210903;    // define.f90 b2a
constexpr double kAu2Debye = 2.5417462;    // define.f90 au2debye

using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;

std::string F(double x, int w, int d) { return detail::fmt_F(x, w, d); }
std::string I(long v, int w) {
  return detail::fmt_I(v, w);
}
std::string A2(std::string s) {
  s.resize(2, ' ');
  return s;
}
size_t U(int i) { return static_cast<size_t>(i); }

int wtype(const Wavefunction& w) { return static_cast<int>(w.kind); }
/// a(i)%name
std::string nm(const Wavefunction& w, int i) { return A2(w.atoms[U(i)].symbol); }
/// ind2name(a(i)%index)
std::string el(int z) { return A2(std::string(element_symbol(z))); }

// util.f90 showmatgau(mat, label, 0, "f14.8"): full matrix in frames of 5 columns
std::string showmat(const Mat& m, const std::string& label) {
  return detail::showmatgau(m, label, 0, "f14.8");
}

// showmatgau(mat, "", 1, "f14.8"): lower triangle
std::string showmat_lower(const Mat& m) {
  return detail::showmatgau(m, "", 1, "f14.8");
}

std::vector<double> element_table(const char* name, double scale) {
  std::vector<double> v(kNumElements + 1, 0.0);
  for (const auto& row : data_table(name)) {
    const int z = static_cast<int>(row.at(0));
    if (z >= 0 && z <= kNumElements) v[U(z)] = row.at(1) * scale;
  }
  return v;
}

/// covr_becke of fuzzyana (menu -2)
std::vector<double> becke_radii(const FuzzyOptions& o) {
  std::vector<double> r;
  switch (o.radius_definition) {
    case -1: r = covr_tianlu_table(); break;
    case 1: r = element_table("element_covr", 1 / kB2A); break;
    case 2: r = element_table("element_covr_pyy", 1 / kB2A); break;
    case 3: r = element_table("element_covr_Suresh", 1 / kB2A); break;
    case 4: r = element_table("element_radii_Hugo", 1.0); break;
    default: throw std::invalid_argument("fuzzy: radius definition must be -1, 1, 2, 3 or 4");
  }
  r.resize(kNumElements + 1, 0.0);
  for (const auto& [z, rad] : o.radius_overrides) {
    if (z < 0 || z > kNumElements) throw std::invalid_argument("fuzzy: radius override for invalid element");
    r[U(z)] = rad / kB2A;
  }
  return r;
}

double round_f12_8(double x) { return std::strtod(detail::fmt_F(x, 12, 8).c_str(), nullptr); }

// ------------------------------------------------------------------------------------------------ session context
struct Ctx {
  const Wavefunction& w;
  FuzzyOptions o;
  int n;
  std::vector<double> radii;
  std::unique_ptr<BeckeWeights> becke_part;  // BeckePvec(..., covr_becke, nbeckeiter)
  BeckeWeights becke_mol;                    // gen1cbeckewei(..., covr_tianlu, 3)
  std::vector<RadialDensity> rad;            // Hirshfeld-I / MBIS atmraddens
  std::vector<Wavefunction> atomwfn;         // partition 2 / deformation density (custommapname)
  std::string pre;                           // output of the partition setup (Hirshfeld-I / MBIS iterations)
  int radpot = 75, sphpot = 434;
  EvalOptions eo;  // expcutoff = 1 (disabled) when ispecial=2

  Ctx(const Wavefunction& wf, const FuzzyOptions& opt) : w(wf), o(opt), n(wf.natoms()), becke_mol(wf) {
    eo.nthreads = o.nthreads;
    if (o.ispecial2) {  // fuzzy.f90:90-93
      o.partition = Partition::Hirshfeld;
      eo.expcutoff = 1.0;
    }
    if (o.becke_iterations < 1) throw std::invalid_argument("fuzzy: Becke iterations must be >= 1");
    if (o.aom_grid != 1 && o.aom_grid != 2) throw std::invalid_argument("fuzzy: AOM grid must be 1 or 2");
    for (int a : o.atoms)
      if (a < 1 || a > n) throw std::invalid_argument("fuzzy: atom index out of range");
    radii = becke_radii(o);
    becke_part = std::make_unique<BeckeWeights>(w, radii, o.becke_iterations);
    std::ostringstream rp;
    if (w.cell.dims > 0 && o.partition == Partition::HirshfeldI) {  // Hirshfeld_I_evengrid(2,1)
      const HirshfeldIState st = hirshfeld_i_evengrid_core(w, atmrad_folder(o.atmrad_dir), o.pbc_partition_spacing, o.nthreads);
      rad = st.radial;
      rp << hirshfeld_i_evengrid_report(st) << " Construction of Hirshfeld-I atomic spaces has finished\n";
    } else if (w.cell.dims > 0 && o.partition == Partition::Mbis) {  // MBIS(2,1)
      const MbisState st = mbis_core_evengrid(w, o.pbc_partition_spacing, o.nthreads);
      rad = mbis_radial(st);
      rp << mbis_evengrid_report(st) << " Construction of MBIS atomic spaces has been finished!\n";
    } else if (o.partition == Partition::HirshfeldI) {  // Hirshfeld_I(2) with the settings.ini grid
      const HirshfeldIState st = hirshfeld_i_core(w, atmrad_folder(o.atmrad_dir), o.radpot, o.sphpot, o.nthreads);
      rad = st.radial;
      const int ntot = o.radpot * o.sphpot;
      rp << " Radial grids:" << I(o.radpot, 5) << "  Angular grids:" << I(o.sphpot, 5) << "  Total:" << I(ntot, 7)
         << "  After pruning:" << I(ntot - st.iradcut * o.sphpot, 7) << "\n";
      rp << " Calculating actual density of system at all grids...\n";
      const double rmem = static_cast<double>(n) * n * ntot * 7 * 8 / 1024.0 / 1024.0;
      rp << " Memory requirement for storing atomic densities on grids:" << F(rmem, 10, 1) << " MB\n";
      rp << " Calculating atomic density contribution to grids...\n \n Performing Hirshfeld-I iteration to refine atomic spaces...\n";
      for (size_t c = 0; c < st.changes.size(); ++c) {
        rp << " Cycle" << I(static_cast<long>(c + 1), 5);
        if (c > 0) rp << "   Maximum change:" << F(st.changes[c - 1], 10, 6);
        rp << "\n";
      }
      if (st.converged) rp << " Hirshfeld-I atomic spaces converged successfully!\n";
      else rp << " \n Convergence failed within" << I(50, 4) << " cycles!\n";
    } else if (o.partition == Partition::Mbis) {  // MBIS(2,0) with the settings.ini grid
      const MbisState st = mbis_core(w, o.radpot, o.sphpot, o.nthreads);
      rad = mbis_radial(st);
      rp << mbis_iteration_report(st) << " Construction of MBIS atomic spaces has been finished!\n";
    }
    pre = rp.str();
  }

  bool listed(int iatm) const {  // atmcalclist
    if (o.atoms.empty()) return true;
    for (int a : o.atoms)
      if (a - 1 == iatm) return true;
    return false;
  }
  std::vector<int> list() const {
    std::vector<int> l;
    if (o.atoms.empty())
      for (int i = 0; i < n; ++i) l.push_back(i);
    else
      for (int a : o.atoms) l.push_back(a - 1);
    return l;
  }

  /// setpromol: element .wfn of every atom moved to the atom position. outwfn writes the coordinates with f12.8 and the
  /// files in atomwfn/ were themselves written by outwfn, so the re-read file differs from the original only there.
  void load_atomwfn() {
    if (!atomwfn.empty()) return;
    for (int i = 0; i < n; ++i) {
      const std::string path = o.atomwfn_dir + "/" + nm(w, i) + ".wfn";
      Wavefunction a;
      try {
        a = read_wavefunction(path);
      } catch (const std::exception& e) {
        throw std::runtime_error("fuzzy: atomic wavefunction " + path +
                                 " is required (the original would invoke Gaussian to generate it): " + e.what());
      }
      if (a.natoms() < 1) throw std::runtime_error("fuzzy: no atom in " + path);
      for (int c = 0; c < 3; ++c) a.atoms[0].xyz_bohr[U(c)] = round_f12_8(w.atoms[U(i)].xyz_bohr[U(c)]);
      atomwfn.push_back(std::move(a));
    }
  }
};

std::string grid_line(int radpot, int sphpot) {
  return " Radial points:" + I(radpot, 5) + "    Angular points:" + I(sphpot, 5) + "   Total:" + I(radpot * sphpot, 10) +
         " per center\n Please wait...\n \n";
}

/// Points of the centre grid around atom iatm actually used (radial shells beyond iradcut dropped).
struct CentrePts {
  std::vector<Vec3> pts, rel;  // absolute, and the gridatm%x before the shift (radr*potx)
  std::vector<double> wg;      // gridatm%value
};
CentrePts centre_points(const CentreGrid& cg, const Vec3& c) {
  CentrePts p;
  const size_t i0 = U(cg.iradcut) * U(cg.sphpot);
  for (size_t k = i0; k < cg.pts.size(); ++k) {
    p.rel.push_back(cg.pts[k]);
    p.pts.push_back({cg.pts[k][0] + c[0], cg.pts[k][1] + c[1], cg.pts[k][2] + c[2]});
    p.wg.push_back(cg.w[k]);
  }
  return p;
}

/// Atomic space weights of centre iatm's points (fuzzy.f90:761-856): self = atmspcweight, all(j, q) = atmspcweiarr.
void space_weights(Ctx& x, int iatm, const std::vector<Vec3>& pts, std::vector<double>& self, Mat* all,
                   std::vector<double>* selfdens = nullptr) {
  const int n = x.n;
  const size_t np = pts.size();
  self.assign(np, 0.0);
  if (all) all->setZero(n, static_cast<Eigen::Index>(np));
  if (x.o.partition == Partition::Becke) {
#pragma omp parallel num_threads(x.o.nthreads)
    {
      std::vector<double> P;
#pragma omp for schedule(dynamic, 64)
      for (size_t q = 0; q < np; ++q) {
        (*x.becke_part)(pts[q], P);
        self[q] = P[U(iatm)];
        if (all)
          for (int j = 0; j < n; ++j) (*all)(j, static_cast<Eigen::Index>(q)) = P[U(j)];
      }
    }
    return;
  }
  if (x.o.partition == Partition::Hirshfeld) x.load_atomwfn();
  Mat dens(n, static_cast<Eigen::Index>(np));
  for (int j = 0; j < n; ++j) {
    if (x.o.partition == Partition::Hirshfeld) {
      const Vec v = evaluate(x.atomwfn[U(j)], Func::Rho, pts, {}, x.eo);
      dens.row(j) = v.transpose();
    } else {
      const Atom& a = x.w.atoms[U(j)];
#pragma omp parallel for num_threads(x.o.nthreads) schedule(static)
      for (size_t q = 0; q < np; ++q) {
        double v = 0;
        if (x.o.partition == Partition::HirshfeldStar) {
          double g[3];
          detail::promol_atom(x.w, j, pts[q], 1, v, g);  // calcatmdens(jatm,...,0)
        } else {  // fdens_rad
          const double dx = a.xyz_bohr[0] - pts[q][0], dy = a.xyz_bohr[1] - pts[q][1], dz = a.xyz_bohr[2] - pts[q][2];
          v = radial_value(x.rad[U(j)], std::sqrt(dx * dx + dy * dy + dz * dz));
        }
        dens(j, static_cast<Eigen::Index>(q)) = v;
      }
    }
  }
  if (selfdens) {
    selfdens->resize(np);
    for (size_t q = 0; q < np; ++q) (*selfdens)[q] = dens(iatm, static_cast<Eigen::Index>(q));
  }
  for (size_t q = 0; q < np; ++q) {
    const auto qi = static_cast<Eigen::Index>(q);
    double promol = 0;
    for (int j = 0; j < n; ++j) promol = promol + dens(j, qi);
    self[q] = promol != 0 ? dens(iatm, qi) / promol : 1.0;
    if (all) {
      if (promol != 0)
        for (int j = 0; j < n; ++j) (*all)(j, qi) = dens(j, qi) / promol;
      else
        (*all)(iatm, qi) = 1.0;
    }
  }
}

/// Becke weight of the owning centre for the molecular grid (gen1cbeckewei, covr_tianlu, 3 iterations).
std::vector<double> mol_becke(Ctx& x, int iatm, const std::vector<Vec3>& pts) {
  std::vector<double> wb(pts.size());
#pragma omp parallel num_threads(x.o.nthreads)
  {
    std::vector<double> P;
#pragma omp for schedule(dynamic, 64)
    for (size_t q = 0; q < pts.size(); ++q) {
      x.becke_mol(pts[q], P);
      wb[q] = P[U(iatm)];
    }
  }
  return wb;
}

/// calcfuncall(ifunc, ...) at the points; ifunc = -2: deformation density (fuzzy.f90:722-744).
Vec func_values(Ctx& x, int func, const FuncParams& par_in, const std::vector<Vec3>& pts) {
  const EvalOptions& eo = x.eo;
  if (func == -2) {
    x.load_atomwfn();
    Vec f = evaluate(x.w, Func::Rho, pts, {}, eo);
    for (int j = 0; j < x.n; ++j) f = f - evaluate(x.atomwfn[U(j)], Func::Rho, pts, {}, eo);
    return f;
  }
  if (!is_real_space_func(func)) throw std::invalid_argument("fuzzy: function " + std::to_string(func) + " is not implemented");
  FuncParams par = par_in;
  par.esp_code = EspCode::Old;  // fuzzyana never initializes LIBRETA
  return evaluate(x.w, static_cast<Func>(func), pts, par, eo);
}

/// Information densities of task 12: infoentro(2), Fisherinfo(1), Ghoshentro(..., 2).
Vec info_values(Ctx& x, int kind, const std::vector<Vec3>& pts) {
  const Wavefunction& w = x.w;
  const EvalOptions& eo = x.eo;
  const size_t np = pts.size();
  Vec f(static_cast<Eigen::Index>(np));
  if (kind == 1) {
    const Vec rho = evaluate(w, Func::Rho, pts, {}, eo);
    const double nelec = w.n_electrons();
    for (size_t q = 0; q < np; ++q) {
      const double r = rho(static_cast<Eigen::Index>(q));
      f(static_cast<Eigen::Index>(q)) = nelec == 0 ? 0.0 : (r <= 1e-100 ? 0.0 : -r * std::log(r));
    }
  } else if (kind == 2) {
    const Vec rho = evaluate(w, Func::Rho, pts, {}, eo);
    const Vec g = evaluate(w, Func::GradNorm, pts, {}, eo);
    for (size_t q = 0; q < np; ++q) {
      const auto qi = static_cast<Eigen::Index>(q);
      f(qi) = rho(qi) <= 1e-30 ? 0.0 : g(qi) * g(qi) / rho(qi);
    }
  } else if (kind == 3) {
    const int nmo = w.nmo();
    const double ck = 2.871234;
    const double rlambda = 5.0 / 3.0 + std::log(4.0 * kPi * ck / 3.0);
#pragma omp parallel num_threads(x.o.nthreads)
    {
      Eigen::MatrixXd G;
#pragma omp for schedule(dynamic, 64)
      for (size_t q = 0; q < np; ++q) {
        detail::gtf_block(w, pts[q], 2, eo.expcutoff, G);
        const Eigen::MatrixXd Phi = w.gtf.coef * G;  // nmo x 10
        double rho = 0;
        for (int i = 0; i < nmo; ++i) rho = rho + w.occ[U(i)] * (Phi(i, 0) * Phi(i, 0));
        const double TFkin = ck * std::pow(rho, 5.0 / 3.0);
        double kintot = 0;
        for (int i = 0; i < nmo; ++i)
          kintot = kintot + w.occ[U(i)] * (Phi(i, 1) * Phi(i, 1) + Phi(i, 2) * Phi(i, 2) + Phi(i, 3) * Phi(i, 3));
        kintot = kintot / 2.0;
        double lap[3];
        for (int c = 0; c < 3; ++c) {
          double s = 0;
          for (int i = 0; i < nmo; ++i) s = s + w.occ[U(i)] * (Phi(i, 1 + c) * Phi(i, 1 + c) + Phi(i, 0) * Phi(i, 4 + c));
          lap[c] = 2 * s;
        }
        kintot = kintot - (lap[0] + lap[1] + lap[2]) / 8;
        const double rlog = kintot < 0 ? 0.0 : std::log(kintot / TFkin);
        f(static_cast<Eigen::Index>(q)) = 1.5 * rho * (rlambda + rlog);
      }
    }
  } else {
    throw std::invalid_argument("fuzzy: information-theoretic quantity must be 1, 2 or 3");
  }
  return f;
}

/// Molecular-grid integration of tasks 1 and 12 (iintgrid=2): rintval(:) += atmspcweiarr(:,i)*f*beckewei*value.
Vec integrate_molgrid(Ctx& x, const CentreGrid& cg, const std::function<Vec(const std::vector<Vec3>&)>& fval) {
  Vec rint = Vec::Zero(x.n);
  for (int iatm = 0; iatm < x.n; ++iatm) {
    const CentrePts cp = centre_points(cg, x.w.atoms[U(iatm)].xyz_bohr);
    const Vec f = fval(cp.pts);
    std::vector<double> self;
    Mat all;
    space_weights(x, iatm, cp.pts, self, &all);
    const std::vector<double> wb = mol_becke(x, iatm, cp.pts);
    for (size_t q = 0; q < cp.pts.size(); ++q) {
      const auto qi = static_cast<Eigen::Index>(q);
      for (int j = 0; j < x.n; ++j) rint(j) = rint(j) + all(j, qi) * f(qi) * wb[q] * cp.wg[q];
    }
  }
  return rint;
}

// ------------------------------------------------------------------------------------------------ AOM
struct Aom {
  std::vector<Mat> a, b;  // AOM, AOMb
  Mat sa, sb;             // AOMsum, AOMsumb
  int na = 0, nb = 0, iendalpha = 0;
  double err = 0, errb = 0;
};

/// Orbital ranges (fuzzy.f90:515-575)
void aom_ranges(Ctx& x, int isel, Aom& d, std::ostringstream& rep) {
  const Wavefunction& w = x.w;
  const int nmo = w.nmo(), wt = wtype(w);
  const bool exp3 = isel == 3 || isel == 33;
  if (wt == 0 || wt == 2 || wt == 3) {
    if (wt == 3 || isel == 9 || isel == 10 || x.o.all_orbitals) {
      d.na = nmo;
      rep << " Note: All orbitals are taken into account in AOM calculation\n";
    } else {
      for (d.na = nmo; d.na >= 1; --d.na)
        if (w.occ[U(d.na - 1)] != 0) break;
      if (nmo - d.na > 0) {
        rep << " Note: The highest" << I(nmo - d.na, 6) << " virtual orbitals will not be taken into account\n";
        if (exp3) rep << " If you hope to consider all orbitals, set \"ispecial\" in settings.ini to 3\n";
      }
    }
  } else {
    for (d.iendalpha = nmo; d.iendalpha >= 1; --d.iendalpha)
      if (w.spin[U(d.iendalpha - 1)] == Spin::Alpha) break;
    if (wt == 4 || x.o.all_orbitals) {
      d.na = d.iendalpha;
      d.nb = nmo - d.na;
      rep << " Note: All orbitals are taken into account in AOM calculation\n";
    } else {
      for (d.na = d.iendalpha; d.na >= 1; --d.na)
        if (w.occ[U(d.na - 1)] != 0) break;
      if (std::lround(w.n_beta()) == 0) {
        d.nb = 0;
      } else {
        for (d.nb = nmo; d.nb >= d.iendalpha + 1; --d.nb)
          if (w.occ[U(d.nb - 1)] != 0) break;
        d.nb -= d.iendalpha;
      }
      const int ntmpa = d.iendalpha - d.na, ntmpb = nmo - d.iendalpha - d.nb;
      if (ntmpa > 0) rep << " Note: The highest" << I(ntmpa, 6) << " alpha virtual orbitals will not be taken into account\n";
      if (ntmpb > 0) rep << "       The highest" << I(ntmpb, 6) << " beta virtual orbitals will not be taken into account\n";
      if (exp3 && (ntmpa > 0 || ntmpb > 0)) rep << " If you hope to consider all orbitals, set \"ispecial\" in settings.ini to 3\n";
    }
  }
  rep << " Allocating memory...\n";
}

/// AOM integration (fuzzy.f90:1137-1235); `todo` restricts the centres for 33/44 with the atomic grid.
void aom_compute(Ctx& x, const std::vector<bool>& todo, Aom& d) {
  const Wavefunction& w = x.w;
  const int n = x.n, wt = wtype(w);
  const CentreGrid cg = centre_grid(x.radpot, x.sphpot, x.o.radcut);
  d.a.assign(U(n), Mat::Zero(d.na, d.na));
  d.b.assign(U(n), Mat::Zero(d.nb, d.nb));
  std::vector<int> oa(U(d.na)), ob(U(d.nb));
  for (int i = 0; i < d.na; ++i) oa[U(i)] = i;
  for (int i = 0; i < d.nb; ++i) ob[U(i)] = d.iendalpha + i;
  const bool beta = (wt == 1 || wt == 4) && d.nb > 0;
  const EvalOptions& eo = x.eo;
  for (int iatm = 0; iatm < n; ++iatm) {
    if (x.o.aom_grid == 1 && !todo[U(iatm)]) continue;
    const CentrePts cp = centre_points(cg, w.atoms[U(iatm)].xyz_bohr);
    const size_t np = cp.pts.size();
    std::vector<double> self;
    Mat all;
    space_weights(x, iatm, cp.pts, self, x.o.aom_grid == 2 ? &all : nullptr);
    std::vector<double> wb;
    if (x.o.aom_grid == 2) wb = mol_becke(x, iatm, cp.pts);
    auto run = [&](const std::vector<int>& orbs, std::vector<Mat>& A) {
      const int m = static_cast<int>(orbs.size());
      if (m == 0) return;
      const Mat ov = orbital_values(w, cp.pts, orbs, eo);  // np x m
      if (x.o.aom_grid == 1) {
        Mat tmp = Mat::Zero(m, m);
        for (size_t q = 0; q < np; ++q) {
          const auto qi = static_cast<Eigen::Index>(q);
          for (int jmo = 0; jmo < m; ++jmo) {
            const double tv = self[q] * ov(qi, jmo) * cp.wg[q];
            for (int imo = jmo; imo < m; ++imo) tmp(imo, jmo) = tmp(imo, jmo) + tv * ov(qi, imo);
          }
        }
        A[U(iatm)] = A[U(iatm)] + tmp;
      } else {
#pragma omp parallel for num_threads(x.o.nthreads) schedule(dynamic)
        for (int jatm = 0; jatm < n; ++jatm) {
          Mat& Aj = A[U(jatm)];
          for (size_t q = 0; q < np; ++q) {
            const auto qi = static_cast<Eigen::Index>(q);
            const double tv = wb[q] * all(jatm, qi) * cp.wg[q];
            for (int jmo = 0; jmo < m; ++jmo) {
              const double tv2 = tv * ov(qi, jmo);
              for (int imo = jmo; imo < m; ++imo) Aj(imo, jmo) = Aj(imo, jmo) + tv2 * ov(qi, imo);
            }
          }
        }
      }
      for (auto& M : A)
        for (int jmo = 0; jmo < m; ++jmo)
          for (int imo = jmo + 1; imo < m; ++imo) M(jmo, imo) = M(imo, jmo);
    };
    run(oa, d.a);
    if (beta) run(ob, d.b);
  }
  d.sa = Mat::Zero(d.na, d.na);
  d.sb = Mat::Zero(d.nb, d.nb);
}

double identmaterr(const Mat& m) {
  double e = 0;
  for (Eigen::Index i = 0; i < m.rows(); ++i)
    for (Eigen::Index j = 0; j < m.cols(); ++j) e = e + (i == j ? std::abs(std::abs(m(i, j)) - 1.0) : std::abs(m(i, j)));
  return e;
}

/// Sanity check of the AOM (fuzzy.f90:1262-1308), printed for 3/4/5/6/7/9/10/11.
void aom_check(Ctx& x, Aom& d, std::ostringstream& rep) {
  const int n = x.n, wt = wtype(x.w);
  bool warn = false;
  for (int i = 0; i < n; ++i) {
    d.sa = d.sa + d.a[U(i)];
    if ((wt == 1 || wt == 4) && d.nb > 0) d.sb = d.sb + d.b[U(i)];
  }
  if (wt == 0 || wt == 2 || wt == 3) {
    d.err = identmaterr(d.sa) / n;
    rep << " Error of AOM is" << F(d.err, 14, 8) << "\n";
    double errdiag = 0, errndiag = 0;
    int idiag = 1, indiag = 1, jndiag = 1;
    for (int i = 0; i < d.na; ++i)
      for (int j = 0; j < d.na; ++j) {
        if (i == j) {
          const double t = std::abs(d.sa(i, j) - 1);
          if (t > errdiag) { idiag = i + 1; errdiag = t; }
        } else {
          const double t = std::abs(d.sa(i, j));
          if (t > errndiag) { indiag = i + 1; jndiag = j + 1; errndiag = t; }
        }
      }
    rep << " Maximum diagonal deviation to 1:   " << F(errdiag, 10, 6) << " at orbital" << I(idiag, 6) << "\n";
    rep << " Maximum nondiagonal deviation to 0:" << F(errndiag, 10, 6) << " between orbitals" << I(indiag, 6) << I(jndiag, 6) << "\n";
    if (d.err > 0.001) warn = true;
  } else {
    d.err = identmaterr(d.sa) / n;
    rep << " Error of alpha AOM is" << F(d.err, 14, 8) << "\n";
    if (d.err > 0.001) warn = true;
    if (d.nb > 0) {
      d.errb = identmaterr(d.sb) / n;
      rep << " Error of Beta AOM is " << F(d.errb, 14, 8) << "\n";
      if (d.errb > 0.001) warn = true;
    }
  }
  if (warn && x.w.cell.dims > 0) {
    rep << " \n Warning: The integration is not very accurate\n";
    rep << " To improve accuracy, please reduce grid spacing for integration\n";
  } else if (warn) {
    rep << " \n Warning: The integration is not very accurate\n";
    rep << " To improve accuracy, please try one or some of following treatments:\n";
    rep << " (1) Enlarge \"radpot\" and \"sphpot\" in settings.ini\n";
    rep << " (2) Set \"radcut\" in settings.ini to 0\n";
    rep << " (3) Choose option -6 to change to much more expensive molecular grid\n";
    rep << " (4) If diffuse functions were heavily employed, remove them\n";
  }
}

/// Session for the AOM-based tasks up to the AOM (and its check where the original prints it).
/// Periodic systems (fuzzy.f90:621): AOMFOM_evengrid with `spacing` (0 = FuzzyOptions::pbc_spacing); `mid` runs after
/// the all-electron warning (the FOM prompts of task 33).
Aom aom_session(Ctx& x, int isel, const std::vector<bool>& todo, std::ostringstream& rep,
                const std::function<void(Aom&)>& mid = {}, double spacing = 0) {
  x.radpot = x.o.auto_grid ? 45 : x.o.radpot;
  x.sphpot = x.o.auto_grid ? 170 : x.o.sphpot;
  Aom d;
  aom_ranges(x, isel, d, rep);
  if (x.w.cell.dims > 0) {  // fuzzy.f90:621 AOMFOM_evengrid; for 33 the FOM prompts come after the warning
    rep << detail::evengrid_warning(x.w);
    if (mid) mid(d);
    const int wt = wtype(x.w);
    detail::aom_evengrid(x.w, todo, d.na, d.nb, d.iendalpha, (wt == 1 || wt == 4) && d.nb > 0, wt == 0 || wt == 3,
                         spacing > 0 ? spacing : x.o.pbc_spacing, x.o.nthreads, d.a, d.b, rep, x.rad.empty() ? nullptr : &x.rad);
    d.sa = Mat::Zero(d.na, d.na);
    d.sb = Mat::Zero(d.nb, d.nb);
  } else {
    rep << grid_line(x.radpot, x.sphpot);
    aom_compute(x, todo, d);
  }
  if (isel != 33 && isel != 44) aom_check(x, d, rep);
  return d;
}

// ------------------------------------------------------------------------------------------------ LI / DI
struct LiDi {
  bool spin = false;  // wfntype 1/2/4: alpha and beta printed
  Mat di, dia, dib;
  Vec li, lia, lib;
};

LiDi compute_lidi(Ctx& x, const Aom& d, std::ostringstream& rep) {
  const Wavefunction& w = x.w;
  const int n = x.n, wt = wtype(w);
  std::vector<double> occ = w.occ;
  bool neg = false;
  for (double& v : occ)
    if (v < 0) { v = 0; neg = true; }
  if (neg) rep << " Note: Some occupation numbers are negative. In order to make the calculation feasible, they have been set to zero\n";
  rep << " \n Calculating LI and DI from AOM...\n";
  auto block = [&](const std::vector<Mat>& A, int m, auto occf) {
    Mat D = Mat::Zero(n, n);
    for (int ia = 0; ia < n; ++ia)
      for (int ja = ia; ja < n; ++ja) {
        double s = 0;
        for (int io = 0; io < m; ++io)
          for (int jo = 0; jo < m; ++jo) s = s + std::sqrt(occf(io) * occf(jo)) * A[U(ia)](io, jo) * A[U(ja)](io, jo);
        D(ia, ja) = s;
      }
    return D;
  };
  auto sym = [&](Mat& D) { D = 2 * (D + Mat(D.transpose())); };
  auto diag_rowsum = [&](Mat& D) {
    for (int i = 0; i < n; ++i) {
      D(i, i) = 0;
      double s = 0;
      for (int j = 0; j < n; ++j) s = s + D(i, j);
      D(i, i) = s;
    }
  };
  LiDi r;
  if (wt == 0 || wt == 3) {
    r.di = block(d.a, d.na, [&](int i) { return occ[U(i)]; });
    r.li = r.di.diagonal();
    sym(r.di);
    diag_rowsum(r.di);
  } else if (wt == 2) {
    int nmoclose;
    for (nmoclose = d.na; nmoclose >= 1; --nmoclose)
      if (w.spin[U(nmoclose - 1)] == Spin::AlphaBeta) break;
    r.dia = block(d.a, d.na, [&](int i) { return w.spin[U(i)] == Spin::AlphaBeta ? occ[U(i)] / 2.0 : occ[U(i)]; });
    r.dib = Mat::Zero(n, n);
    for (int ia = 0; ia < n; ++ia)
      for (int ja = ia; ja < n; ++ja) {
        double s = 0;
        for (int io = 0; io < nmoclose; ++io)
          for (int jo = 0; jo < nmoclose; ++jo)
            s = s + std::sqrt(occ[U(io)] / 2.0 * occ[U(jo)] / 2.0) * d.a[U(ia)](io, jo) * d.a[U(ja)](io, jo);
        r.dib(ia, ja) = s;
      }
    r.lia = r.dia.diagonal();
    r.lib = r.dib.diagonal();
    sym(r.dia);
    sym(r.dib);
    diag_rowsum(r.dia);
    diag_rowsum(r.dib);
    r.di = r.dia + r.dib;
    r.li = r.lia + r.lib;
    r.spin = true;
  } else {
    r.dia = block(d.a, d.na, [&](int i) { return occ[U(i)]; });
    r.lia = r.dia.diagonal();
    sym(r.dia);
    r.dib = Mat::Zero(n, n);
    r.lib = Vec::Zero(n);
    if (d.nb > 0) {
      r.dib = block(d.b, d.nb, [&](int i) { return occ[U(d.iendalpha + i)]; });
      r.lib = r.dib.diagonal();
      sym(r.dib);
    }
    diag_rowsum(r.dia);
    diag_rowsum(r.dib);
    r.di = r.dia + r.dib;
    r.li = r.lia + r.lib;
    r.spin = true;
  }
  return r;
}

std::string li_lines(const Wavefunction& w, const Vec& li) {
  std::ostringstream o;
  const int n = w.natoms();
  for (int i = 0; i < n; ++i) {
    o << I(i + 1, 5) << "(" << el(w.atoms[U(i)].Z) << "):" << F(li(i), 7, 3);
    if ((i + 1) % 4 == 0) o << "\n";
  }
  o << (n % 4 == 0 ? " \n" : "\n") << " \n";
  return o.str();
}

// ------------------------------------------------------------------------------------------------ CLRK
Mat compute_clrk(Ctx& x, const Aom& d) {
  const Wavefunction& w = x.w;
  const int n = x.n, nmo = w.nmo();
  int idxHOMO = 0;  // getHOMOidx; not set for wfntype 3
  if (wtype(w) == 0)
    for (idxHOMO = nmo; idxHOMO >= 1; --idxHOMO)
      if (std::lround(w.occ[U(idxHOMO - 1)]) == 2) break;
  Mat C = Mat::Zero(n, n);
  for (int ia = 0; ia < n; ++ia)
    for (int ja = ia; ja < n; ++ja)
      for (int io = 0; io < nmo; ++io) {
        if (std::lround(w.occ[U(io)]) != 2) continue;
        for (int jo = idxHOMO; jo < nmo; ++jo)
          if (std::lround(w.occ[U(jo)]) == 0)
            C(ia, ja) = C(ia, ja) + d.a[U(ia)](io, jo) * d.a[U(ja)](io, jo) / (w.energy[U(io)] - w.energy[U(jo)]);
      }
  C = C * 4.0;
  C = C + Mat(C.transpose());
  for (int i = 0; i < n; ++i) C(i, i) = C(i, i) / 2.0;
  return C;
}

void require_closed(const Wavefunction& w, int isel) {
  const int wt = wtype(w);
  if ((isel == 5 || isel == 6 || isel == 7 || isel == 9 || isel == 10) && wt != 0 && wt != 3)
    throw std::invalid_argument("fuzzy: Error: This function is only available for closed-shell system!");
  if (isel == 11 && wt != 0)
    throw std::invalid_argument("fuzzy: Error: This function is only available for single-determinant closed-shell system!");
}

void check_atoms(const Wavefunction& w, const std::vector<int>& l) {
  for (int a : l)
    if (a < 1 || a > w.natoms()) throw std::invalid_argument("fuzzy: atom index out of range");
}

std::vector<bool> all_true(int n) { return std::vector<bool>(U(n), true); }

/// Periodic systems: the partition starts as Hirshfeld with built-in atomic densities (fuzzy.f90:94, ipartition=3);
/// option -1 then offers only 3, 4 (Hirshfeld_I_evengrid(2,1)) and 5 (MBIS(2,1)), so Becke / Hirshfeld(2) map to 3.
FuzzyOptions pbc_opts(const Wavefunction& w, const FuzzyOptions& o) {
  if (w.cell.dims == 0) return o;
  FuzzyOptions r = o;
  if (o.partition == Partition::Becke || o.partition == Partition::Hirshfeld) r.partition = Partition::HirshfeldStar;
  return r;
}

/// util.f90 arr2str_2: "1-3,5,7-9"
std::string arr2str_2(const std::vector<int>& a) {
  if (a.empty()) return "";
  int mx = 0;
  for (int v : a) mx = std::max(mx, v);
  std::vector<int> t(U(mx + 2), 0);
  for (int v : a) t[U(v)] = 1;
  std::string s;
  for (int i = 0; i <= mx; ++i) {
    if (!t[U(i)]) continue;
    if (!s.empty() && i >= 1 && t[U(i - 1)]) {
      if (i < mx && t[U(i + 1)]) continue;
      const bool mod = !(i - 2 >= 0 && t[U(i - 2)] == 0);
      if (mod) s.back() = '-';
    }
    s += std::to_string(i);
    bool more = false;
    for (int k = i + 1; k <= mx; ++k) more = more || t[U(k)];
    if (more) s += ',';
  }
  return s;
}

}  // namespace

// ================================================================================================ task 1
namespace {
using detail::evengrid_warning;

// intatmspace_evengrid (fuzzy.f90:2469), Hirshfeld partition (ipartition=3): function on the uniform grid along the cell
// (EDF disabled), weights from the built-in free-atom densities summed over the cells -PBCn..PBCn (around cell 0)
Vec intatmspace_evengrid(const Wavefunction& w0, int func, const FuncParams& par, const FuzzyOptions& o, std::ostringstream& rep,
                         const std::vector<RadialDensity>* rad) {
  rep << evengrid_warning(w0);
  Wavefunction w = w0;
  w.edf.clear();
  const GridSpec g = grid_pbc(w, 4, o.pbc_spacing);
  EvalOptions eo;
  eo.nthreads = o.nthreads;
  const Eigen::VectorXd f = evaluate_grid(w, static_cast<Func>(func), g, par, eo);
  rep << " Calculating grid data of selected real space function...\n \n Calculating atomic contributions...\n";
  const double dvol = detail::evengrid_dvol(g);
  const int n = w.natoms();
  Vec acc = Vec::Zero(n);
  std::vector<double> atmrho;
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) {
        const double v = f(i + static_cast<Eigen::Index>(g.nx) * (j + static_cast<Eigen::Index>(g.ny) * k));
        if (v < 1e-12) continue;
        detail::evengrid_atmrho(w, g.point(i, j, k), atmrho, rad);
        double pro = 0;
        for (double x : atmrho) pro += x;
        if (pro > 0)
          for (int ia = 0; ia < n; ++ia) acc(ia) = acc(ia) + atmrho[static_cast<size_t>(ia)] / pro * v;
      }
  return acc * dvol;
}
}  // namespace

FuzzyResult fuzzy_integrate(const Wavefunction& w, int func, const FuncParams& par, const FuzzyOptions& o) {
  std::ostringstream rep;
  Vec rint;
  std::unique_ptr<Ctx> xp;
  if (w.cell.dims > 0) {  // fuzzy.f90:94/621: Hirshfeld partition on the uniform grid
    xp = std::make_unique<Ctx>(w, pbc_opts(w, o));
    rep << xp->pre;
    rint = intatmspace_evengrid(w, func, par, o, rep, xp->rad.empty() ? nullptr : &xp->rad);
  } else {
    xp = std::make_unique<Ctx>(w, o);
    rep << xp->pre;
    const CentreGrid cg = centre_grid(o.radpot, o.sphpot, o.radcut);
    rep << grid_line(o.radpot, o.sphpot);
    rint = integrate_molgrid(*xp, cg, [&](const std::vector<Vec3>& pts) { return func_values(*xp, func, par, pts); });
  }
  Ctx& x = *xp;
  // statistics (fuzzy.f90:1487)
  const std::vector<int> l = x.list();
  for (int i = 0; i < x.n; ++i)
    if (!x.listed(i)) rint(i) = 0;
  double sumval = 0, sumabs = 0;
  for (int i : l) sumval = sumval + rint(i);
  for (int i : l) sumabs = sumabs + std::abs(rint(i));
  bool big = false, allsmall = true;
  for (int i : l) {
    if (std::abs(rint(i)) > 1e9) big = true;
    if (!(std::abs(rint(i)) < 1e-7)) allsmall = false;
  }
  rep << " \n   Atomic space        Value                % of sum            % of sum abs\n";
  const bool efmt = big || allsmall;
  for (int i : l)
    rep << I(i + 1, 6) << "(" << nm(w, i) << ")  " << (efmt ? detail::fmt_E(rint(i), 20, 10) : F(rint(i), 20, 8)) << " "
        << F(rint(i) / sumval * 100, 20, 6) << " " << F(rint(i) / sumabs * 100, 20, 6) << "\n";
  if (efmt) {
    rep << " Summing up above values:" << detail::fmt_E(sumval, 20, 10) << "\n";
    rep << " Summing up absolute value of above values:" << detail::fmt_E(sumabs, 20, 10) << "\n";
  } else {
    rep << " Summing up above values:" << F(sumval, 20, 8) << "\n";
    rep << " Summing up absolute value of above values:" << F(sumabs, 20, 8) << "\n";
  }
  FuzzyResult r;
  r.values = rint;
  r.scalars = {sumval, sumabs};
  r.report = rep.str();
  return r;
}

// ================================================================================================ task 2
FuzzyResult fuzzy_multipoles(const Wavefunction& w, bool to_file, const FuzzyOptions& o) {
  if (w.cell.dims > 0) throw Unsupported("fuzzy_multipoles: periodic systems (AOMFOM_evengrid and the other uniform-grid branches) are not implemented yet");
  Ctx x(w, o);
  std::ostringstream scr, out, mom;  // screen, iout (screen or multipole.txt), atom_moment.txt
  scr << x.pre;
  std::ostringstream& io = to_file ? out : scr;
  io << " Note: All units below are in a.u.\n \n";
  const CentreGrid cg = centre_grid(o.radpot, o.sphpot, o.radcut);
  scr << grid_line(o.radpot, o.sphpot);
  const int n = x.n;
  std::vector<double> atmmono(U(n), 0.0);
  double xt = 0, yt = 0, zt = 0, xxt = 0, yyt = 0, zzt = 0, xyt = 0, yzt = 0, xzt = 0;
  double xxxt = 0, yyyt = 0, zzzt = 0, yzzt = 0, xzzt = 0, xxzt = 0, yyzt = 0, xxyt = 0, xyyt = 0, xyzt = 0;
  const EvalOptions& eo = x.eo;
  for (int iatm = 0; iatm < n; ++iatm) {
    if (!x.listed(iatm)) continue;
    const Atom& A = w.atoms[U(iatm)];
    const CentrePts cp = centre_points(cg, A.xyz_bohr);
    const Vec f = evaluate(w, Func::Rho, cp.pts, {}, eo);
    std::vector<double> self;
    space_weights(x, iatm, cp.pts, self, nullptr);
    double ele = 0, xi = 0, yi = 0, zi = 0, xx = 0, yy = 0, zz = 0, xy = 0, yz = 0, xz = 0;
    double xxx = 0, yyy = 0, zzz = 0, yzz = 0, xzz = 0, xxz = 0, yyz = 0, xxy = 0, xyy = 0, xyz = 0;
    for (size_t q = 0; q < cp.pts.size(); ++q) {
      const double t = self[q] * f(static_cast<Eigen::Index>(q)) * cp.wg[q];
      ele = ele - t;
      double rx = cp.pts[q][0] - A.xyz_bohr[0], ry = cp.pts[q][1] - A.xyz_bohr[1], rz = cp.pts[q][2] - A.xyz_bohr[2];
      xi = xi + rx * t; yi = yi + ry * t; zi = zi + rz * t;
      xx = xx + rx * rx * t; yy = yy + ry * ry * t; zz = zz + rz * rz * t;
      xy = xy + rx * ry * t; yz = yz + ry * rz * t; xz = xz + rx * rz * t;
      xxx = xxx + rx * rx * rx * t; yyy = yyy + ry * ry * ry * t; zzz = zzz + rz * rz * rz * t;
      yzz = yzz + ry * rz * rz * t; xzz = xzz + rx * rz * rz * t; xxz = xxz + rx * rx * rz * t;
      yyz = yyz + ry * ry * rz * t; xxy = xxy + rx * rx * ry * t; xyy = xyy + rx * ry * ry * t;
      xyz = xyz + rx * ry * rz * t;
      rx = cp.pts[q][0]; ry = cp.pts[q][1]; rz = cp.pts[q][2];
      xt = xt - rx * t; yt = yt - ry * t; zt = zt - rz * t;
      xxt = xxt - rx * rx * t; yyt = yyt - ry * ry * t; zzt = zzt - rz * rz * t;
      xyt = xyt - rx * ry * t; yzt = yzt - ry * rz * t; xzt = xzt - rx * rz * t;
      xxxt = xxxt - rx * rx * rx * t; yyyt = yyyt - ry * ry * ry * t; zzzt = zzzt - rz * rz * rz * t;
      yzzt = yzzt - ry * rz * rz * t; xzzt = xzzt - rx * rz * rz * t; xxzt = xxzt - rx * rx * rz * t;
      yyzt = yyzt - ry * ry * rz * t; xxyt = xxyt - rx * rx * ry * t; xyyt = xyyt - rx * ry * ry * t;
      xyzt = xyzt - rx * ry * rz * t;
    }
    const double rr = xx + yy + zz, rrx = xxx + xyy + xzz, rry = xxy + yyy + yzz, rrz = xxz + yyz + zzz;
    const double edf = w.edf_core_electrons.empty() ? 0.0 : static_cast<double>(w.edf_core_electrons[U(iatm)]);
    const double chg = w.edf_core_electrons.empty() ? A.nuclear_charge + ele : A.nuclear_charge + edf + ele;
    atmmono[U(iatm)] = ele;
    io << "                           *****  Atom" << I(iatm + 1, 6) << "(" << nm(w, iatm) << ")  *****\n";
    io << " Atomic charge:" << F(chg, 12, 6) << "\n";
    io << " Atomic monopole moment (from electrons):" << F(ele, 12, 6) << "\n";
    io << " Atomic dipole moments:\n";
    io << " X=" << F(-xi, 12, 6) << "  Y=" << F(-yi, 12, 6) << "  Z=" << F(-zi, 12, 6) << "  Norm="
       << F(std::sqrt(xi * xi + yi * yi + zi * zi), 12, 6) << "\n";
    io << " Contribution to molecular dipole moment:\n";
    const double cx = chg * A.xyz_bohr[0] - xi, cy = chg * A.xyz_bohr[1] - yi, cz = chg * A.xyz_bohr[2] - zi;
    io << " X=" << F(cx, 12, 6) << "  Y=" << F(cy, 12, 6) << "  Z=" << F(cz, 12, 6) << "  Norm="
       << F(std::sqrt(cx * cx + cy * cy + cz * cz), 12, 6) << "\n";
    io << " Atomic quadrupole moments (Traceless Cartesian form):\n";
    const double QXX = (-3 * xx + rr) / 2, QYY = (-3 * yy + rr) / 2, QZZ = (-3 * zz + rr) / 2;
    double qm[9] = {QXX, (-3 * xy) / 2, (-3 * xz) / 2, (-3 * xy) / 2, QYY, (-3 * yz) / 2, (-3 * xz) / 2, (-3 * yz) / 2, QZZ};
    io << " XX=" << F(qm[0], 12, 6) << "  XY=" << F(qm[1], 12, 6) << "  XZ=" << F(qm[2], 12, 6) << "\n";
    io << " YX=" << F(qm[3], 12, 6) << "  YY=" << F(qm[4], 12, 6) << "  YZ=" << F(qm[5], 12, 6) << "\n";
    io << " ZX=" << F(qm[6], 12, 6) << "  ZY=" << F(qm[7], 12, 6) << "  ZZ=" << F(qm[8], 12, 6) << "\n";
    io << " Magnitude of the traceless quadrupole moment tensor:" << F(std::sqrt(2.0 / 3.0 * (QXX * QXX + QYY * QYY + QZZ * QZZ)), 12, 6) << "\n";
    const double R20 = -(3 * zz - rr) / 2.0, R2n1 = -std::sqrt(3.0) * yz, R2p1 = -std::sqrt(3.0) * xz,
                 R2n2 = -std::sqrt(3.0) * xy, R2p2 = -std::sqrt(3.0) / 2.0 * (xx - yy);
    io << " Atomic quadrupole moments (Spherical harmonic form):\n";
    io << " Q_2,0 =" << F(R20, 11, 6) << "   Q_2,-1=" << F(R2n1, 11, 6) << "   Q_2,1=" << F(R2p1, 11, 6) << "\n";
    io << " Q_2,-2=" << F(R2n2, 11, 6) << "   Q_2,2 =" << F(R2p2, 11, 6) << "\n";
    io << " Magnitude: |Q_2|=" << F(std::sqrt(R20 * R20 + R2n1 * R2n1 + R2p1 * R2p1 + R2n2 * R2n2 + R2p2 * R2p2), 12, 6) << "\n";
    io << " Atomic electronic spatial extent <r^2>:" << F(rr, 14, 6) << "\n";
    io << " Components of <r^2>:  X=" << F(xx, 14, 6) << "  Y=" << F(yy, 14, 6) << "  Z=" << F(zz, 14, 6) << "\n";
    const double R30 = -(5 * zzz - 3 * rrz) / 2.0, R3n1 = -std::sqrt(3.0 / 8.0) * (5 * yzz - rry),
                 R3p1 = -std::sqrt(3.0 / 8.0) * (5 * xzz - rrx), R3n2 = -std::sqrt(15.0) * xyz,
                 R3p2 = -std::sqrt(15.0) * (xxz - yyz) / 2.0, R3n3 = -std::sqrt(5.0 / 8.0) * (3 * xxy - yyy),
                 R3p3 = -std::sqrt(5.0 / 8.0) * (xxx - 3 * xyy);
    io << " Atomic octopole moments (Spherical harmonic form):\n";
    io << " Q_3,0 =" << F(R30, 11, 6) << "  Q_3,-1=" << F(R3n1, 11, 6) << "  Q_3,1 =" << F(R3p1, 11, 6) << "\n";
    io << " Q_3,-2=" << F(R3n2, 11, 6) << "  Q_3,2 =" << F(R3p2, 11, 6) << "  Q_3,-3=" << F(R3n3, 11, 6) << "  Q_3,3 ="
       << F(R3p3, 11, 6) << "\n";
    io << " Magnitude: |Q_3|="
       << F(std::sqrt(R30 * R30 + R3n1 * R3n1 + R3p1 * R3p1 + R3n2 * R3n2 + R3p2 * R3p2 + R3n3 * R3n3 + R3p3 * R3p3), 12, 6) << "\n";
    io << " \n";
    if (to_file) {
      mom << " Atom" << I(iatm + 1, 6) << " (" << nm(w, iatm) << ")\n";
      mom << " Atomic dipole moment:" << F(-xi, 12, 6) << F(-yi, 12, 6) << F(-zi, 12, 6) << "\n";
      double ev[3];  // diagsymat (DSYEV 'V','U'), column-major
      LAPACKE_dsyev(102, 'V', 'U', 3, qm, 3, ev);
      mom << " Information of atomic quadrupole moment (Traceless Cartesian):\n";
      for (int k = 0; k < 3; ++k)
        mom << " Eigenvalue " << k + 1 << ":" << F(ev[k], 12, 6) << "  Eigenvector:" << F(qm[3 * k], 12, 6)
            << F(qm[3 * k + 1], 12, 6) << F(qm[3 * k + 2], 12, 6) << "\n";
      mom << " \n";
    }
  }
  scr << " \n";
  // molecular moments (fuzzy.f90:1567)
  const std::vector<int> l = x.list();
  if (!o.atoms.empty() && static_cast<int>(l.size()) != n)
    io << " Note: The word \"Molecular\" in this context corresponds to the fragment you defined by option -5\n";
  else
    io << " Note: The word \"Molecular\" in this context corresponds to the entire current system\n";
  io << "              *****  Molecular dipole and multipole moments  *****\n";
  double summono = 0;
  for (double v : atmmono) summono = summono + v;
  long sumz = 0;
  for (int i : l) sumz += w.atoms[U(i)].Z;
  io << " Total number of electrons:" << F(-summono, 14, 6) << "   Net charge:" << F(static_cast<double>(sumz) + summono, 12, 6) << "\n";
  const double ESEx = -xxt, ESEy = -yyt, ESEz = -zzt, ESE = ESEx + ESEy + ESEz;
  for (int i : l) {
    const Atom& A = w.atoms[U(i)];
    const double ax = A.xyz_bohr[0], ay = A.xyz_bohr[1], az = A.xyz_bohr[2], q = A.Z;
    xt = xt + ax * q; yt = yt + ay * q; zt = zt + az * q;
    xxt = xxt + ax * ax * q; yyt = yyt + ay * ay * q; zzt = zzt + az * az * q;
    xyt = xyt + ax * ay * q; yzt = yzt + ay * az * q; xzt = xzt + ax * az * q;
    xxxt = xxxt + ax * ax * ax * q; yyyt = yyyt + ay * ay * ay * q; zzzt = zzzt + az * az * az * q;
    yzzt = yzzt + ay * az * az * q; xzzt = xzzt + ax * az * az * q; xxzt = xxzt + ax * ax * az * q;
    yyzt = yyzt + ay * ay * az * q; xxyt = xxyt + ax * ax * ay * q; xyyt = xyyt + ax * ay * ay * q;
    xyzt = xyzt + ax * ay * az * q;
  }
  const double rrt = xxt + yyt + zzt, rrxt = xxxt + xyyt + xzzt, rryt = xxyt + yyyt + yzzt, rrzt = xxzt + yyzt + zzzt;
  io << " Molecular dipole moment (a.u.): " << F(xt, 14, 6) << F(yt, 14, 6) << F(zt, 14, 6) << "\n";
  io << " Molecular dipole moment (Debye):" << F(xt * kAu2Debye, 14, 6) << F(yt * kAu2Debye, 14, 6) << F(zt * kAu2Debye, 14, 6) << "\n";
  const double dipmag = std::sqrt(xt * xt + yt * yt + zt * zt);
  io << " Magnitude of molecular dipole moment (a.u.&Debye):" << F(dipmag, 14, 6) << F(dipmag * kAu2Debye, 14, 6) << "\n";
  io << " Molecular quadrupole moments (Standard Cartesian form):\n";
  io << " XX=" << F(xxt, 12, 4) << "  XY=" << F(xyt, 12, 4) << "  XZ=" << F(xzt, 12, 4) << "\n";
  io << " YX=" << F(xyt, 12, 4) << "  YY=" << F(yyt, 12, 4) << "  YZ=" << F(yzt, 12, 4) << "\n";
  io << " ZX=" << F(xzt, 12, 4) << "  ZY=" << F(yzt, 12, 4) << "  ZZ=" << F(zzt, 12, 4) << "\n";
  io << " Molecular quadrupole moments (Traceless Cartesian form):\n";
  const double QXX = (3 * xxt - rrt) / 2, QYY = (3 * yyt - rrt) / 2, QZZ = (3 * zzt - rrt) / 2, QXY = 3 * xyt / 2,
               QXZ = 3 * xzt / 2, QYZ = 3 * yzt / 2;
  io << " XX=" << F(QXX, 12, 4) << "  XY=" << F(QXY, 12, 4) << "  XZ=" << F(QXZ, 12, 4) << "\n";
  io << " YX=" << F(QXY, 12, 4) << "  YY=" << F(QYY, 12, 4) << "  YZ=" << F(QYZ, 12, 4) << "\n";
  io << " ZX=" << F(QXZ, 12, 4) << "  ZY=" << F(QYZ, 12, 4) << "  ZZ=" << F(QZZ, 12, 4) << "\n";
  io << " Magnitude of the traceless quadrupole moment tensor:" << F(std::sqrt(2.0 / 3.0 * (QXX * QXX + QYY * QYY + QZZ * QZZ)), 12, 6) << "\n";
  const double R20 = (3 * zzt - rrt) / 2.0, R2n1 = std::sqrt(3.0) * yzt, R2p1 = std::sqrt(3.0) * xzt,
               R2n2 = std::sqrt(3.0) * xyt, R2p2 = std::sqrt(3.0) / 2.0 * (xxt - yyt);
  io << " Molecular quadrupole moments (Spherical harmonic form):\n";
  io << " Q_2,0 =" << F(R20, 12, 4) << "   Q_2,-1=" << F(R2n1, 12, 4) << "   Q_2,1=" << F(R2p1, 12, 4) << "\n";
  io << " Q_2,-2=" << F(R2n2, 12, 4) << "   Q_2,2 =" << F(R2p2, 12, 4) << "\n";
  io << " Magnitude: |Q_2|=" << F(std::sqrt(R20 * R20 + R2n1 * R2n1 + R2p1 * R2p1 + R2n2 * R2n2 + R2p2 * R2p2), 12, 4) << "\n";
  io << " Molecular electronic spatial extent <r^2>:" << F(ESE, 16, 6) << "\n";
  io << " Components of <r^2>:  X=" << F(ESEx, 15, 6) << "  Y=" << F(ESEy, 15, 6) << "  Z=" << F(ESEz, 15, 6) << "\n";
  const double R30 = (5 * zzzt - 3 * rrzt) / 2.0, R3n1 = std::sqrt(3.0 / 8.0) * (5 * yzzt - rryt),
               R3p1 = std::sqrt(3.0 / 8.0) * (5 * xzzt - rrxt), R3n2 = std::sqrt(15.0) * xyzt,
               R3p2 = std::sqrt(15.0) * (xxzt - yyzt) / 2.0, R3n3 = std::sqrt(5.0 / 8.0) * (3 * xxyt - yyyt),
               R3p3 = std::sqrt(5.0 / 8.0) * (xxxt - 3 * xyyt);
  io << " Molecular octopole moments (Cartesian form):\n";
  io << " XXX=" << F(xxxt, 10, 4) << "  YYY=" << F(yyyt, 10, 4) << "  ZZZ=" << F(zzzt, 10, 4) << "  XYY=" << F(xyyt, 10, 4)
     << "  XXY=" << F(xxyt, 10, 4) << "\n";
  io << " XXZ=" << F(xxzt, 10, 4) << "  XZZ=" << F(xzzt, 10, 4) << "  YZZ=" << F(yzzt, 10, 4) << "  YYZ=" << F(yyzt, 10, 4)
     << "  XYZ=" << F(xyzt, 10, 4) << "\n";
  io << " Molecular octopole moments (Spherical harmonic form):\n";
  io << " Q_3,0 =" << F(R30, 11, 4) << "  Q_3,-1=" << F(R3n1, 11, 4) << "  Q_3,1 =" << F(R3p1, 11, 4) << "\n";
  io << " Q_3,-2=" << F(R3n2, 11, 4) << "  Q_3,2 =" << F(R3p2, 11, 4) << "  Q_3,-3=" << F(R3n3, 11, 4) << "  Q_3,3 ="
     << F(R3p3, 11, 4) << "\n";
  io << " Magnitude: |Q_3|="
     << F(std::sqrt(R30 * R30 + R3n1 * R3n1 + R3p1 * R3p1 + R3n2 * R3n2 + R3p2 * R3p2 + R3n3 * R3n3 + R3p3 * R3p3), 12, 4) << "\n";
  FuzzyResult r;
  if (to_file) {
    scr << " Electric dipole and quadrupole moments of all atoms have been exported to multipole.txt and atom_moment.txt in current folder\n";
    r.files["multipole.txt"] = out.str();
    r.files["atom_moment.txt"] = mom.str();
  }
  r.values = Vec::Map(atmmono.data(), n);
  r.scalars = {xt, yt, zt};
  r.report = scr.str();
  return r;
}

// ================================================================================================ task 3 / 33
FuzzyResult fuzzy_aom(const Wavefunction& w, const FuzzyOptions& o) {
  Ctx x(w, pbc_opts(w, o));
  std::ostringstream rep;
  rep << x.pre;
  Aom d = aom_session(x, 3, all_true(x.n), rep);
  rep << " \n Exporting AOM.txt in current folder...\n";
  std::ostringstream f;
  const int wt = wtype(w);
  auto title = [&](const char* pre, int i) { return std::string(pre) + I(i + 1, 6) + "(" + nm(w, i) + ")\n"; };
  if (wt == 0 || wt == 2 || wt == 3) {
    for (int i = 0; i < x.n; ++i) f << title("Atomic overlap matrix of", i) << showmat_lower(d.a[U(i)]) << " \n";
    f << "Sum of atomic overlap matrices\n" << showmat_lower(d.sa);
  } else {
    for (int i = 0; i < x.n; ++i) {
      f << title("Alpha part of atomic overlap matrix of", i) << showmat_lower(d.a[U(i)]);
      if (d.nb > 0) f << title("Beta part of atomic overlap matrix of", i) << showmat_lower(d.b[U(i)]);
      f << " \n";
    }
    f << "Sum of alpha part of atomic overlap matrices\n" << showmat_lower(d.sa);
    f << "Sum of beta part of atomic overlap matrices\n" << showmat_lower(d.sb);
  }
  rep << " Done, atomic overlap matrices have been exported to AOM.txt in current folder\n";
  FuzzyResult r;
  r.files["AOM.txt"] = f.str();
  r.scalars = {d.err, d.errb};
  r.aom.assign(d.a.begin(), d.a.end());
  r.report = rep.str();
  return r;
}

FuzzyResult fuzzy_fom(const Wavefunction& w, const std::vector<int>& f1, const std::vector<int>& f2, const FuzzyOptions& o) {
  check_atoms(w, f1);
  check_atoms(w, f2);
  if (f1.empty()) throw std::invalid_argument("fuzzy: fragment 1 is empty");
  const bool mode3 = o.fom_mayer_threshold.has_value();
  if (mode3 && w.cell.dims == 0)
    throw std::invalid_argument("fuzzy: fragment 2 from Mayer bond orders (FOM mode 3) is only offered for periodic systems");
  if (mode3 && !f2.empty()) throw std::invalid_argument("fuzzy: FOM mode 3 defines fragment 2 itself");
  std::vector<int> frag2 = f2;
  const bool two = !f2.empty() || mode3;
  Ctx x(w, pbc_opts(w, o));
  std::ostringstream rep;
  rep << x.pre;
  std::vector<bool> todo(U(x.n), false);
  for (int a : f1) todo[U(a - 1)] = true;
  for (int a : f2) todo[U(a - 1)] = true;
  // fuzzy.f90:2618-2640 (periodic only): fragment 2 = atoms with |total Mayer bond order| to any fragment-1 atom > thres
  auto mode3_frag = [&](Aom&) {
    if (!mode3) return;
    rep << " \n Generating overlap matrix...\n";  // ask_Sbas_PBC
    const BondOrderResult bo = bond_order_matrix(w, BondOrderMethod::Mayer);
    const Mat tot = bo.open_shell ? Mat(bo.alpha + bo.beta) : bo.total;
    for (int iatm = 0; iatm < x.n; ++iatm) {
      bool in1 = false;
      for (int a : f1) in1 = in1 || a - 1 == iatm;
      if (in1) continue;
      for (int a : f1)
        if (std::abs(tot(a - 1, iatm)) > *o.fom_mayer_threshold) {
          frag2.push_back(iatm + 1);
          break;
        }
    }
    rep << " Atoms in fragment 2:\n " << arr2str_2(frag2) << "\n";
    double sumbo = 0;  // sum(bndmattot(FOM1atm, FOM2atm)), column-major
    for (int b : frag2)
      for (int a : f1) sumbo = sumbo + tot(a - 1, b - 1);
    rep << " Mayer bond order between fragments 1 and 2:" << F(sumbo, 8, 3) << "\n";
    for (int b : frag2) todo[U(b - 1)] = true;
  };
  Aom d = aom_session(x, 33, todo, rep, mode3_frag);
  if (w.cell.dims == 0) rep << " \n";
  const int wt = wtype(w);
  Mat F1 = Mat::Zero(d.na, d.na), F2 = Mat::Zero(d.na, d.na), F1b = Mat::Zero(d.nb, d.nb), F2b = Mat::Zero(d.nb, d.nb);
  for (int a : f1) F1 = F1 + d.a[U(a - 1)];
  if (two)
    for (int a : frag2) F2 = F2 + d.a[U(a - 1)];
  const bool open = wt == 1 || wt == 2 || wt == 4;
  if (open) {
    for (int a : f1) F1b = F1b + d.b[U(a - 1)];
    if (two)
      for (int a : frag2) F2b = F2b + d.b[U(a - 1)];
  }
  std::ostringstream f;
  if (!open) {
    if (!two) {
      f << "Fragment overlap matrix\n" << showmat_lower(F1);
      rep << " FOM has been exported to FOM.txt in current folder\n";
    } else {
      f << "Fragment overlap matrix of fragment 1\n" << showmat_lower(F1) << " \n";
      f << "Fragment overlap matrix of fragment 2\n" << showmat_lower(F2);
      rep << " FOM of fragments 1 and 2 has been exported to FOM.txt in current folder\n";
    }
  } else {
    if (!two) {
      f << "Alpha part of fragment overlap matrix\n" << showmat_lower(F1);
      rep << " \n";  // write(*,*) goes to the screen in the original
      f << "Beta part of fragment overlap matrix\n" << showmat_lower(F1b);
      rep << " FOM has been exported to FOM.txt in current folder\n";
    } else {
      f << "Alpha part of fragment overlap matrix of fragment 1\n" << showmat_lower(F1) << " \n";
      f << "Beta part of fragment overlap matrix of fragment 1\n" << showmat_lower(F1b) << " \n";
      f << "Alpha part of fragment overlap matrix of fragment 2\n" << showmat_lower(F2) << " \n";
      f << "Beta part of fragment overlap matrix of fragment 2\n" << showmat_lower(F2b);
      rep << " FOM of fragments 1 and 2 has been exported to FOM.txt in current folder\n";
    }
  }
  FuzzyResult r;
  r.files["FOM.txt"] = f.str();
  r.report = rep.str();
  return r;
}

// ================================================================================================ task 4 / 44
FuzzyResult fuzzy_lidi(const Wavefunction& w, const FuzzyOptions& o) {
  Ctx x(w, pbc_opts(w, o));
  std::ostringstream rep;
  rep << x.pre;
  Aom d = aom_session(x, 4, all_true(x.n), rep);
  const LiDi L = compute_lidi(x, d, rep);
  rep << " \n";
  rep << " Note: Delocalization index in fuzzy atomic space is also known as fuzzy bond order\n";
  rep << " Note: Diagonal terms are the sum of corresponding row or column elements, for closed-shell cases, they are also known as atomic valence\n \n";
  std::ostringstream b;
  if (L.spin) {
    b << showmat(L.dia, "Delocalization index matrix for alpha spin") << " \n";
    b << " Localization index for alpha spin:\n" << li_lines(w, L.lia);
    b << showmat(L.dib, "Delocalization index matrix for beta spin") << " \n";
    b << " Localization index for beta spin:\n" << li_lines(w, L.lib);
  }
  b << showmat(L.di, "Total delocalization index matrix") << " \n";
  b << " Localization index:\n" << li_lines(w, L.li);
  rep << b.str() << " Done, the LI and DI have been outputted to LIDI.txt in current folder\n";
  FuzzyResult r;
  r.files["LIDI.txt"] = b.str();
  r.matrix = L.di;
  r.matrix_alpha = L.dia;
  r.matrix_beta = L.dib;
  r.li = L.li;
  r.li_alpha = L.lia;
  r.li_beta = L.lib;
  r.scalars = {d.err, d.errb};
  r.report = rep.str();
  return r;
}

FuzzyResult fuzzy_fragment_lidi(const Wavefunction& w, const std::vector<int>& f1, const std::vector<int>& f2,
                                const FuzzyOptions& o) {
  check_atoms(w, f1);
  check_atoms(w, f2);
  Ctx x(w, pbc_opts(w, o));
  std::ostringstream rep;
  rep << x.pre;
  std::vector<bool> todo(U(x.n), false);
  for (int a : f1) todo[U(a - 1)] = true;
  for (int a : f2) todo[U(a - 1)] = true;
  Aom d = aom_session(x, 44, todo, rep);
  const LiDi L = compute_lidi(x, d, rep);
  rep << " \n Calculating FLI and IFDI...\n \n";
  const int wt = wtype(w);
  const bool closed = wt == 0 || wt == 3;
  double sumDI = 0, sumDIa = 0, sumDIb = 0;
  for (int a : f1)
    for (int b : f2) {
      if (closed) sumDI = sumDI + L.di(a - 1, b - 1);
      else { sumDIa = sumDIa + L.dia(a - 1, b - 1); sumDIb = sumDIb + L.dib(a - 1, b - 1); }
    }
  auto fli = [&](const std::vector<int>& f, const Vec& li, const Mat& di) {
    double s = 0;
    for (size_t i = 0; i < f.size(); ++i) {
      s = s + li(f[i] - 1);
      for (size_t j = i + 1; j < f.size(); ++j) s = s + di(f[i] - 1, f[j] - 1);
    }
    return s;
  };
  FuzzyResult r;
  if (closed) {
    const double l1 = fli(f1, L.li, L.di), l2 = fli(f2, L.li, L.di);
    rep << " LI of fragment 1:" << F(l1, 14, 6) << "\n LI of fragment 2:" << F(l2, 14, 6) << "\n Interfragment DI:" << F(sumDI, 14, 6) << "\n";
    r.scalars = {l1, l2, sumDI};
  } else {
    const double l1a = fli(f1, L.lia, L.dia), l1b = fli(f1, L.lib, L.dib), l2a = fli(f2, L.lia, L.dia), l2b = fli(f2, L.lib, L.dib);
    rep << " Fragment 1:\n";
    rep << " Fragment LI of alpha spin:" << F(l1a, 14, 6) << "\n Fragment LI of beta spin: " << F(l1b, 14, 6)
        << "\n Total fragment LI:        " << F(l1a + l1b, 14, 6) << "\n \n";
    rep << " Fragment 2:\n";
    rep << " Fragment LI of alpha spin:" << F(l2a, 14, 6) << "\n Fragment LI of beta spin: " << F(l2b, 14, 6)
        << "\n Total fragment LI:        " << F(l2a + l2b, 14, 6) << "\n \n";
    rep << " Interfragment DI of alpha spin:" << F(sumDIa, 14, 6) << "\n Interfragment DI of beta spin: " << F(sumDIb, 14, 6)
        << "\n Total interfragment DI:        " << F(sumDIa + sumDIb, 14, 6) << "\n";
    r.scalars = {l1a, l1b, l2a, l2b, sumDIa, sumDIb};
  }
  r.matrix = L.di;
  r.report = rep.str();
  return r;
}

// ================================================================================================ task 5 / 6 / 7
namespace {
const char* kDiagNote =
    " Note: Diagonal terms are the sum of corresponding row or column elements, for closed-shell cases, these also known as atomic valence\n";

std::string ring_pair_line(const Wavefunction& w, int i, int j, double contrib, double di) {
  return I(i + 1, 5) + "(" + el(w.atoms[U(i)].Z) + ")  --" + I(j + 1, 5) + "(" + el(w.atoms[U(j)].Z) + "):" + F(contrib, 15, 6) +
         F(di, 16, 6) + "\n";
}
}  // namespace

FuzzyResult fuzzy_pdi(const Wavefunction& w, const std::vector<std::vector<int>>& rings, const FuzzyOptions& o) {
  require_closed(w, 5);
  for (const auto& r6 : rings) {
    if (r6.size() != 6) throw std::invalid_argument("fuzzy: PDI needs six ring atoms");
    check_atoms(w, r6);
  }
  Ctx x(w, pbc_opts(w, o));
  std::ostringstream rep;
  rep << x.pre;
  Aom d = aom_session(x, 5, all_true(x.n), rep);
  const LiDi L = compute_lidi(x, d, rep);
  rep << " \n" << showmat(L.di, "Delocalization index matrix") << kDiagNote;
  FuzzyResult r;
  for (const auto& p : rings) {
    for (int k = 0; k < 3; ++k) {
      const int a = p[U(k)] - 1, b = p[U(k + 3)] - 1;
      rep << " Delocalization index of " << I(a + 1, 5) << "(" << nm(w, a) << ")   --" << I(b + 1, 5) << "(" << nm(w, b) << "):"
          << F(L.di(a, b), 12, 6) << "\n";
    }
    const double pdi = (L.di(p[0] - 1, p[3] - 1) + L.di(p[1] - 1, p[4] - 1) + L.di(p[2] - 1, p[5] - 1)) / 3.0;
    rep << " PDI value is" << F(pdi, 12, 6) << "\n";
    r.scalars.push_back(pdi);
  }
  r.matrix = L.di;
  r.report = rep.str();
  return r;
}

FuzzyResult fuzzy_flu(const Wavefunction& w, const std::vector<std::vector<int>>& rings, const FuzzyOptions& o) {
  require_closed(w, 6);
  for (const auto& rg : rings) check_atoms(w, rg);
  // FLUref (fuzzy.f90:107-113) plus option -4
  std::map<std::pair<int, int>, double> ref{{{6, 6}, 1.468}, {{6, 7}, 1.566}, {{7, 6}, 1.566}, {{5, 7}, 1.260}, {{7, 5}, 1.260}};
  for (const auto& [a, b, v] : o.flu_references) {
    ref[{a, b}] = v;
    ref[{b, a}] = v;
  }
  Ctx x(w, pbc_opts(w, o));
  std::ostringstream rep;
  rep << x.pre;
  Aom d = aom_session(x, 6, all_true(x.n), rep);
  const LiDi L = compute_lidi(x, d, rep);
  rep << " \n" << showmat(L.di, "Delocalization index matrix") << kDiagNote << " \n";
  rep << " Current FLU reference parameters:\n";
  for (const auto& [k, v] : ref)
    if (k.first <= k.second && v != -1.0) rep << " " << el(k.first) << "-" << el(k.second) << ":" << F(v, 10, 5) << "\n";
  FuzzyResult r;
  for (const auto& rg : rings) {
    double flu = 0;
    rep << " \n         Atom pair         Contribution          DI\n";
    const int nr = static_cast<int>(rg.size());
    for (int ii = 0; ii < nr; ++ii) {
      const int ia = rg[U(ii)] - 1, ja = rg[U(ii + 1 == nr ? 0 : ii + 1)] - 1;
      const int zi = w.atoms[U(ia)].Z, zj = w.atoms[U(ja)].Z;
      const auto it = ref.find({zi, zj});
      if (it == ref.end() || it->second == -1.0) {
        rep << " Error: Missing reference parameter for" << el(zi) << "-" << el(zj) << "\n";
        break;
      }
      const double refval = it->second;
      double ratio = L.di(ia, ia) / L.di(ja, ja);
      if (ratio < 1) ratio = 1.0 / ratio;
      const double t = ratio * ((L.di(ia, ja) - refval) / refval);
      const double pair = t * t / nr;
      rep << ring_pair_line(w, ia, ja, pair, L.di(ia, ja));
      flu = flu + pair;
    }
    rep << " FLU value is" << F(flu, 12, 6) << "\n";
    r.scalars.push_back(flu);
  }
  r.matrix = L.di;
  r.report = rep.str();
  return r;
}

FuzzyResult fuzzy_flu_pi(const Wavefunction& w, const std::vector<int>& pi, const std::vector<std::vector<int>>& rings,
                         const FuzzyOptions& o) {
  require_closed(w, 7);
  for (const auto& rg : rings) check_atoms(w, rg);
  Ctx x(w, pbc_opts(w, o));
  std::ostringstream rep;
  rep << x.pre;
  Aom d = aom_session(x, 7, all_true(x.n), rep);
  for (int k : pi)
    if (k < 1 || k > d.na) throw std::invalid_argument("fuzzy: pi orbital index out of the AOM range");
  const int n = x.n;
  Mat D = Mat::Zero(n, n);
  for (int ia = 0; ia < n; ++ia)
    for (int ja = ia + 1; ja < n; ++ja) {
      double t = 0;
      for (int io : pi)
        for (int jo : pi)
          t = t + std::sqrt(w.occ[U(io - 1)] * w.occ[U(jo - 1)]) * d.a[U(ia)](io - 1, jo - 1) * d.a[U(ja)](io - 1, jo - 1);
      D(ia, ja) = t;
    }
  D = 2 * (D + Mat(D.transpose()));
  for (int i = 0; i < n; ++i) {
    double s = 0;
    for (int j = 0; j < n; ++j) s = s + D(i, j);
    D(i, i) = s;
  }
  rep << " \n" << showmat(D, "Delocalization index matrix for pi electrons");
  rep << " Note: Diagonal terms are the sum of corresponding row or column elements\n";
  FuzzyResult r;
  for (const auto& rg : rings) {
    const int nr = static_cast<int>(rg.size());
    double avg = 0;
    for (int ii = 0; ii < nr; ++ii) avg = avg + D(rg[U(ii)] - 1, rg[U(ii + 1 == nr ? 0 : ii + 1)] - 1);
    avg = avg / nr;
    rep << " Average of DI-pi is" << F(avg, 12, 6) << "\n";
    rep << "         Atom pair         Contribution          DI\n";
    double flu = 0;
    for (int ii = 0; ii < nr; ++ii) {
      const int ia = rg[U(ii)] - 1, ja = rg[U(ii + 1 == nr ? 0 : ii + 1)] - 1;
      double ratio = D(ia, ia) / D(ja, ja);
      if (ratio < 1) ratio = 1.0 / ratio;
      const double t = ratio * (D(ia, ja) - avg) / avg;
      const double pair = t * t / nr;
      rep << ring_pair_line(w, ia, ja, pair, D(ia, ja));
      flu = flu + pair;
    }
    rep << " FLU-pi value is" << F(flu, 12, 6) << "\n";
    r.scalars.push_back(flu);
  }
  r.matrix = D;
  r.report = rep.str();
  return r;
}

// ================================================================================================ task 8
FuzzyResult fuzzy_overlap_integrate(const Wavefunction& w, int func, const FuncParams& par, const FuzzyOptions& o) {
  if (w.cell.dims > 0) throw Unsupported("fuzzy_overlap_integrate: periodic systems (AOMFOM_evengrid and the other uniform-grid branches) are not implemented yet");
  if (o.partition != Partition::Becke)
    throw std::invalid_argument("fuzzy: Error: Only the fuzzy atomic space defined by Becke can be used together with this function");
  Ctx x(w, o);
  const int n = x.n;
  std::ostringstream rep;
  rep << x.pre << grid_line(o.radpot, o.sphpot);
  const CentreGrid cg = centre_grid(o.radpot, o.sphpot, o.radcut);
  Mat pos = Mat::Zero(n, n), neg = Mat::Zero(n, n);
  std::vector<double> P;
  for (int iatm = 0; iatm < n; ++iatm) {
    const CentrePts cp = centre_points(cg, w.atoms[U(iatm)].xyz_bohr);
    const Vec f = func_values(x, func, par, cp.pts);
    Mat pt = Mat::Zero(n, n), nt = Mat::Zero(n, n);
    for (size_t q = 0; q < cp.pts.size(); ++q) {
      (*x.becke_part)(cp.pts[q], P);
      const double tv = P[U(iatm)] * f(static_cast<Eigen::Index>(q)) * cp.wg[q];
      for (int ii = 0; ii < n; ++ii)
        for (int jj = ii; jj < n; ++jj) {
          const double t2 = P[U(jj)] * P[U(ii)] * tv;
          if (tv > 0) pt(jj, ii) = pt(jj, ii) + t2;
          else nt(jj, ii) = nt(jj, ii) + t2;
        }
    }
    pos = pos + pt;
    neg = neg + nt;
  }
  pos = pos + Mat(pos.transpose());
  neg = neg + Mat(neg.transpose());
  double sdp = 0, sdn = 0;
  for (int i = 0; i < n; ++i) {
    pos(i, i) = pos(i, i) / 2.0;
    sdp = sdp + pos(i, i);
    neg(i, i) = neg(i, i) / 2.0;
    sdn = sdn + neg(i, i);
  }
  const Mat tot = pos + neg;
  auto msum = [](const Mat& m) {  // sum(matrix), column-major
    double s = 0;
    for (Eigen::Index j = 0; j < m.cols(); ++j)
      for (Eigen::Index i = 0; i < m.rows(); ++i) s = s + m(i, j);
    return s;
  };
  rep << " \n";
  const double sp = msum(pos), sn = msum(neg), st = msum(tot);
  auto sums = [&](double diag, double all) {
    return " Summing up diagonal matrix elements:     " + F(diag, 20, 8) + "\n Summing up non-diagonal, matrix elements:" +
           F(all - diag, 20, 8) + "\n Summing up all matrix elements:          " + F(all, 20, 8) + "\n \n";
  };
  rep << showmat(pos, "Integration of positive values in overlap region") << sums(sdp, sp);
  rep << showmat(neg, "Integration of negative values in overlap region") << sums(sdn, sn);
  rep << showmat(tot, "Integration of all values in overlap region") << sums(sdp + sdn, st);
  rep << " Done, the matrices have been outputted to intovlp.txt in current folder\n";
  FuzzyResult r;
  r.files["intovlp.txt"] = showmat(pos, "Integration of positive values in overlap region") + " \n" +
                           showmat(neg, "Integration of negative values in overlap region") + " \n" +
                           showmat(tot, "Integration of all values in overlap region") + " \n";
  r.matrix = tot;
  r.matrix_alpha = pos;
  r.matrix_beta = neg;
  r.report = rep.str();
  return r;
}

// ================================================================================================ task 9 / 10
FuzzyResult fuzzy_clrk(const Wavefunction& w, const FuzzyOptions& o) {
  require_closed(w, 9);
  if (!w.basis) throw std::invalid_argument("fuzzy: CLRK needs basis-function information (CObasa)");
  Ctx x(w, pbc_opts(w, o));
  std::ostringstream rep;
  rep << x.pre;
  Aom d = aom_session(x, 9, all_true(x.n), rep);
  const Mat C = compute_clrk(x, d);
  const std::string m = showmat(C, "Condensed linear response kernel (CLRK) matrix");
  rep << " \n" << m << " \n Done, the CLRK matrix has been outputted to CLRK.txt in current folder\n";
  FuzzyResult r;
  r.files["CLRK.txt"] = m;
  r.matrix = C;
  r.report = rep.str();
  return r;
}

FuzzyResult fuzzy_plr(const Wavefunction& w, const std::vector<std::vector<int>>& rings, const FuzzyOptions& o) {
  require_closed(w, 10);
  if (!w.basis) throw std::invalid_argument("fuzzy: PLR needs basis-function information (CObasa)");
  for (const auto& r6 : rings) {
    if (r6.size() != 6) throw std::invalid_argument("fuzzy: PLR needs six ring atoms");
    check_atoms(w, r6);
  }
  Ctx x(w, pbc_opts(w, o));
  std::ostringstream rep;
  rep << x.pre;
  Aom d = aom_session(x, 10, all_true(x.n), rep);
  const Mat C = compute_clrk(x, d);
  rep << " \n" << showmat(C, "Condensed linear response kernel (CLRK) matrix") << " \n";
  FuzzyResult r;
  for (const auto& p : rings) {
    for (int k = 0; k < 3; ++k) {
      const int a = p[U(k)] - 1, b = p[U(k + 3)] - 1;
      rep << " CLRK of " << I(a + 1, 5) << "(" << nm(w, a) << ")   --" << I(b + 1, 5) << "(" << nm(w, b) << "):" << F(C(a, b), 12, 6) << "\n";
    }
    const double plr = (C(p[0] - 1, p[3] - 1) + C(p[1] - 1, p[4] - 1) + C(p[2] - 1, p[5] - 1)) / 3.0;
    rep << " PLR index is" << F(plr, 12, 6) << "\n";
    r.scalars.push_back(plr);
  }
  r.matrix = C;
  r.report = rep.str();
  return r;
}

// ================================================================================================ task 11
namespace {
// DImulti = sum over occupied i1..in of AOM(i1,i2,c1)*AOM(i2,i3,c2)*...*AOM(in,i1,cn), products left to right
void mci_rec(const std::vector<const Mat*>& A, const std::vector<int>& occ, int depth, int i1, int prev, double prod,
             double& sum) {
  const int nc = static_cast<int>(A.size());
  for (int k : occ) {
    const double p = prod * (*A[U(depth - 1)])(prev, k);
    if (depth + 1 == nc) sum = sum + p * (*A[U(nc - 1)])(k, i1);
    else mci_rec(A, occ, depth + 1, i1, k, p, sum);
  }
}
}  // namespace

FuzzyResult fuzzy_multicenter_di(const Wavefunction& w, const std::vector<std::vector<int>>& sets, const FuzzyOptions& o) {
  if (w.cell.dims > 0) throw Unsupported("fuzzy_multicenter_di: periodic systems (AOMFOM_evengrid and the other uniform-grid branches) are not implemented yet");
  require_closed(w, 11);
  for (const auto& s : sets) {
    if (s.size() > 10) throw std::invalid_argument("fuzzy: multicenter DI takes up to 10 atoms");
    check_atoms(w, s);
  }
  Ctx x(w, o);
  std::ostringstream rep;
  rep << x.pre;
  Aom d = aom_session(x, 11, all_true(x.n), rep);
  rep << " \n";
  std::vector<int> occ;
  for (int i = 0; i < d.na; ++i)
    if (w.occ[U(i)] != 0) occ.push_back(i);
  FuzzyResult r;
  for (const auto& s : sets) {
    const int nc = static_cast<int>(s.size());
    double dm = 0;
    rep << " Please wait...\n";
    if (nc >= 3) {
      std::vector<const Mat*> A;
      for (int a : s) A.push_back(&d.a[U(a - 1)]);
      for (int i1 = 0; i1 < d.na; ++i1) {  // one running sum over all index tuples, as the nested loops
        if (nc >= 7) rep << " Finished" << I(i1 + 1, 8) << "/" << I(d.na, 8) << "\n";
        if (w.occ[U(i1)] == 0) continue;
        mci_rec(A, occ, 1, i1, i1, 1.0, dm);
      }
    }
    dm = dm * std::pow(2.0, nc - 1);
    rep << " Multicenter DI:" << F(dm, 13, 7) << "\n \n";
    rep << " Multicenter DI in normalized form: " << F(std::pow(dm, 1.0 / nc), 13, 7) << "\n \n";
    r.scalars.push_back(dm);
  }
  r.report = rep.str();
  return r;
}

// ================================================================================================ task 12
FuzzyResult fuzzy_info_aromaticity(const Wavefunction& w, int kind, const std::vector<int>& ring, const FuzzyOptions& o) {
  if (w.cell.dims > 0) throw Unsupported("fuzzy_info_aromaticity: periodic systems (AOMFOM_evengrid and the other uniform-grid branches) are not implemented yet");
  check_atoms(w, ring);
  if (ring.empty()) throw std::invalid_argument("fuzzy: no ring atoms");
  Ctx x(w, o);
  std::ostringstream rep;
  rep << x.pre << grid_line(o.radpot, o.sphpot);
  const CentreGrid cg = centre_grid(o.radpot, o.sphpot, o.radcut);
  const Vec rint = integrate_molgrid(x, cg, [&](const std::vector<Vec3>& pts) { return info_values(x, kind, pts); });
  rep << " \n";
  double avg = 0;
  for (int a : ring) {
    rep << " Atom" << I(a, 5) << "(" << nm(w, a - 1) << "):" << F(rint(a - 1), 12, 6) << "\n";
    avg = avg + rint(a - 1);
  }
  avg = avg / static_cast<double>(ring.size());
  rep << " The result (average of above data) is" << F(avg, 12, 6) << "\n";
  FuzzyResult r;
  r.values = rint;
  r.scalars = {avg};
  r.report = rep.str();
  return r;
}

// ================================================================================================ task 13
FuzzyResult fuzzy_atomic_volume(const Wavefunction& w, const std::map<int, std::string>& files, const FuzzyOptions& o) {
  if (w.cell.dims > 0) throw Unsupported("fuzzy_atomic_volume: periodic systems (AOMFOM_evengrid and the other uniform-grid branches) are not implemented yet");
  static const std::vector<double> pol_free = element_table("element_atmpol_free", 1.0);
  static const std::vector<double> c6_free = element_table("element_atmC6_free", 1.0);
  Ctx x(w, o);
  const int n = x.n;
  std::map<int, Wavefunction> freewfn;
  std::ostringstream rep;
  rep << x.pre;
  for (int z = 1; z <= kNumElements; ++z) {
    bool used = false;
    for (int i : x.list())
      if (w.atoms[U(i)].Z == z) used = true;
    if (!used) continue;
    const auto it = files.find(z);
    if (it == files.end())
      throw std::invalid_argument("fuzzy: free-state wavefunction of element " + std::string(element_symbol(z)) + " is required");
    freewfn.emplace(z, read_wavefunction(it->second));
  }
  rep << grid_line(o.radpot, o.sphpot);
  const CentreGrid cg = centre_grid(o.radpot, o.sphpot, o.radcut);
  std::vector<double> pol(U(n), 0.0), c6(U(n), 0.0);
  Vec effv = Vec::Zero(n), freev = Vec::Zero(n);
  const EvalOptions& eo = x.eo;
  for (int iatm = 0; iatm < n; ++iatm) {
    if (!x.listed(iatm)) continue;
    const Atom& A = w.atoms[U(iatm)];
    const CentrePts cp = centre_points(cg, A.xyz_bohr);
    const Vec f = evaluate(w, Func::Rho, cp.pts, {}, eo);
    std::vector<double> self;
    space_weights(x, iatm, cp.pts, self, nullptr);
    double effV = 0;
    for (size_t q = 0; q < cp.pts.size(); ++q) {
      const double rx = cp.pts[q][0] - A.xyz_bohr[0], ry = cp.pts[q][1] - A.xyz_bohr[1], rz = cp.pts[q][2] - A.xyz_bohr[2];
      const double r = std::sqrt(rx * rx + ry * ry + rz * rz);
      effV = effV + f(static_cast<Eigen::Index>(q)) * self[q] * (r * r * r) * cp.wg[q];
    }
    // free volume: points moved back to the origin and onto the free atom (fuzzy.f90:1113-1128)
    const Wavefunction& fw = freewfn.at(A.Z);
    const Vec3& a1 = fw.atoms[0].xyz_bohr;
    std::vector<Vec3> fp(cp.pts.size());
    for (size_t q = 0; q < cp.pts.size(); ++q)
      for (int c = 0; c < 3; ++c) fp[q][U(c)] = (cp.pts[q][U(c)] - A.xyz_bohr[U(c)]) + a1[U(c)];
    const Vec ff = evaluate(fw, Func::Rho, fp, {}, eo);
    double freeV = 0;
    for (size_t q = 0; q < fp.size(); ++q) {
      const double rx = fp[q][0] - a1[0], ry = fp[q][1] - a1[1], rz = fp[q][2] - a1[2];
      const double r = std::sqrt(rx * rx + ry * ry + rz * rz);
      freeV = freeV + ff(static_cast<Eigen::Index>(q)) * (r * r * r) * cp.wg[q];
    }
    rep << " Atom" << I(iatm + 1, 5) << "(" << nm(w, iatm) << ")  Effective V:" << F(effV, 10, 3) << "  Free V:" << F(freeV, 10, 3)
        << " a.u.  Ratio:" << F(effV / freeV, 6, 3) << "\n";
    pol[U(iatm)] = pol_free[U(A.Z)] * effV / freeV;
    c6[U(iatm)] = c6_free[U(A.Z)] * ((effV / freeV) * (effV / freeV));
    effv(iatm) = effV;
    freev(iatm) = freeV;
  }
  rep << " \n Atomic polarizabilities estimated using Tkatchenko-Scheffler method:\n";
  double totpol = 0;
  for (int i = 0; i < n; ++i)
    if (x.listed(i)) totpol = totpol + pol[U(i)];
  for (int i = 0; i < n; ++i) {
    if (!x.listed(i)) continue;
    rep << I(i + 1, 5) << "(" << nm(w, i) << "):" << F(pol[U(i)], 8, 3) << " a.u.  Contribution:" << F(pol[U(i)] / totpol * 100, 6, 2)
        << " %  (Ref. data:" << F(pol_free[U(w.atoms[U(i)].Z)], 8, 3) << " a.u.)\n";
  }
  rep << " Sum of atomic polarizabilities:" << F(totpol, 10, 3) << " a.u.\n \n";
  rep << " Atomic C6 coefficients estimated using Tkatchenko-Scheffler method:\n";
  for (int i = 0; i < n; ++i) {
    if (!x.listed(i)) continue;
    rep << I(i + 1, 5) << "(" << nm(w, i) << "):" << F(c6[U(i)], 8, 2) << " a.u. (Ref. data:" << F(c6_free[U(w.atoms[U(i)].Z)], 8, 1)
        << " a.u.)\n";
  }
  rep << " \n Note: Reference data denotes the built-in value of free-state atom\n";
  double c6mol = 0;
  for (int i = 0; i < n; ++i) {
    c6mol = c6mol + c6[U(i)];
    for (int j = i + 1; j < n; ++j) {
      const double c6ab = 2 * c6[U(i)] * c6[U(j)] / (pol[U(j)] / pol[U(i)] * c6[U(i)] + pol[U(i)] / pol[U(j)] * c6[U(j)]);
      c6mol = c6mol + 2 * c6ab;
    }
  }
  rep << " Homomolecular C6 coefficient:" << F(c6mol, 10, 2) << " a.u.\n";
  FuzzyResult r;
  r.values = Vec::Map(pol.data(), n);
  r.matrix = Mat(n, 3);
  r.matrix.col(0) = effv;
  r.matrix.col(1) = freev;
  r.matrix.col(2) = Vec::Map(c6.data(), n);
  r.scalars = {totpol, c6mol};
  r.report = rep.str();
  return r;
}

// ================================================================================================ task 101
FuzzyResult fuzzy_hirshfeld_molgrid(const Wavefunction& w, int func, const FuncParams& par, const FuzzyOptions& o) {
  if (w.cell.dims > 0) throw Unsupported("fuzzy_hirshfeld_molgrid: periodic systems (AOMFOM_evengrid and the other uniform-grid branches) are not implemented yet");
  if (func == -2) throw std::invalid_argument("fuzzy: task 101 takes a real-space function index");
  Ctx x(w, o);
  x.load_atomwfn();
  const int n = x.n;
  std::ostringstream rep;
  rep << x.pre << " Radial points:" << I(o.radpot, 5) << "    Angular points:" << I(o.sphpot, 5) << "   Total:"
      << I(o.radpot * o.sphpot, 10) << " per center\n";
  const CentreGrid cg = centre_grid(o.radpot, o.sphpot, o.radcut);
  Vec atmint = Vec::Zero(n);
  for (int iatm = 0; iatm < n; ++iatm) {
    rep << " Processing center" << I(iatm + 1, 6) << "(" << nm(w, iatm) << ")   /" << I(n, 6) << "\n";
    const CentrePts cp = centre_points(cg, w.atoms[U(iatm)].xyz_bohr);
    const Vec f = func_values(x, func, par, cp.pts);
    const std::vector<double> wb = mol_becke(x, iatm, cp.pts);
    Mat dens(n, static_cast<Eigen::Index>(cp.pts.size()));
    for (int j = 0; j < n; ++j) dens.row(j) = evaluate(x.atomwfn[U(j)], Func::Rho, cp.pts, {}, x.eo).transpose();
    for (size_t q = 0; q < cp.pts.size(); ++q) {
      const auto qi = static_cast<Eigen::Index>(q);
      double promol = 0;
      for (int j = 0; j < n; ++j) promol = promol + dens(j, qi);
      if (promol == 0) continue;
      for (int j = 0; j < n; ++j) {
        const double hw = dens(j, qi) / promol;
        atmint(j) = atmint(j) + f(qi) * hw * wb[q] * cp.wg[q];
      }
    }
  }
  rep << " \n";
  double tot = 0;
  for (int i = 0; i < n; ++i) {
    rep << " Atom" << I(i + 1, 6) << "(" << nm(w, i) << "):" << F(atmint(i), 20, 8) << "\n";
    tot = tot + atmint(i);
  }
  rep << " Total:" << F(tot, 20, 8) << "\n \n";
  FuzzyResult r;
  r.values = atmint;
  r.scalars = {tot};
  r.report = rep.str();
  return r;
}

// ================================================================================================ tasks 99/102/103/104
FuzzyResult fuzzy_information_entropy(const Wavefunction& w, int task, const FuzzyOptions& o) {
  if (w.cell.dims > 0) throw Unsupported("fuzzy_information_entropy: periodic systems (AOMFOM_evengrid and the other uniform-grid branches) are not implemented yet");
  if (task != 99 && task != 102 && task != 103 && task != 104)
    throw std::invalid_argument("fuzzy: information entropy task must be 99, 102, 103 or 104");
  if (!o.ispecial2) throw std::invalid_argument("fuzzy: tasks 99-104 are only available with ispecial=2");
  Ctx x(w, o);
  const int n = x.n;
  std::ostringstream rep;
  rep << x.pre << grid_line(o.radpot, o.sphpot);
  const CentreGrid cg = centre_grid(o.radpot, o.sphpot, o.radcut);
  Mat rint = Mat::Zero(n, 10);
  for (int iatm = 0; iatm < n; ++iatm) {
    const CentrePts cp = centre_points(cg, w.atoms[U(iatm)].xyz_bohr);
    const size_t np = cp.pts.size();
    std::vector<double> self, selfdens;
    space_weights(x, iatm, cp.pts, self, nullptr, &selfdens);
    if (task == 102) {
      const Vec f = evaluate(w, Func::Rho, cp.pts, {}, x.eo);
      for (size_t q = 0; q < np; ++q) {
        const double fv = f(static_cast<Eigen::Index>(q));
        rint(iatm, 0) = rint(iatm, 0) + self[q] * (fv * fv) * cp.wg[q];
        rint(iatm, 1) = rint(iatm, 1) + self[q] * (fv * fv * fv) * cp.wg[q];
      }
      continue;
    }
    if (task == 103) {
      const Vec f = evaluate(w, Func::Rho, cp.pts, {}, x.eo);
      for (size_t q = 0; q < np; ++q) {
        const double rhow = self[q] * f(static_cast<Eigen::Index>(q));
        rint(iatm, 0) = rint(iatm, 0) + (rhow * rhow) / selfdens[q] * cp.wg[q];
        rint(iatm, 1) = rint(iatm, 1) + (rhow * rhow * rhow) / (selfdens[q] * selfdens[q]) * cp.wg[q];
      }
      continue;
    }
    // 99 / 104: free-atom density derivatives of this atom (calchessmat_dens on its atomic wavefunction)
    const int deriv = task == 104 ? 2 : 1;
    const DensityResult fr = density(x.atomwfn[U(iatm)], cp.pts, deriv, x.eo);
    const DensityResult mr = density(w, cp.pts, deriv, x.eo);
    for (size_t q = 0; q < np; ++q) {
      const auto qi = static_cast<Eigen::Index>(q);
      const double wq = self[q], wg = cp.wg[q], s0 = selfdens[q];
      const double rhow = wq * mr.rho(qi);
      const double gx = wq * mr.grad(qi, 0), gy = wq * mr.grad(qi, 1), gz = wq * mr.grad(qi, 2);
      const double g2 = gx * gx + gy * gy + gz * gz;
      const double sgx = fr.grad(qi, 0), sgy = fr.grad(qi, 1), sgz = fr.grad(qi, 2);
      rint(iatm, 0) = rint(iatm, 0) + rhow * std::log(rhow / s0) * wg;
      rint(iatm, 1) = rint(iatm, 1) + (g2 / rhow - (sgx * sgx + sgy * sgy + sgz * sgz) / s0) * wg;
      rint(iatm, 2) = rint(iatm, 2) - rhow * std::log(rhow) * wg;
      rint(iatm, 3) = rint(iatm, 3) + (g2 / rhow) * wg;
      rint(iatm, 4) = rint(iatm, 4) + (rhow - s0) * wg;
      rint(iatm, 5) = rint(iatm, 5) + (rhow - s0) * (rhow - s0) / rhow / 2.0 * wg;
      const double tx = gx / rhow - sgx / s0, ty = gy / rhow - sgy / s0, tz = gz / rhow - sgz / s0;
      rint(iatm, 6) = rint(iatm, 6) + rhow * (tx * tx + ty * ty + tz * tz) * wg;
      if (task == 104) {
        const Eigen::Matrix3d& h = mr.hess[q];
        const Eigen::Matrix3d& sh = fr.hess[q];
        const double laplw = wq * (h(0, 0) + h(1, 1) + h(2, 2));
        const double slapl = sh(0, 0) + sh(1, 1) + sh(2, 2);
        rint(iatm, 7) = rint(iatm, 7) + laplw * std::log(rhow / s0) * wg;
        rint(iatm, 8) = rint(iatm, 8) + rhow * (laplw / rhow - slapl / s0) * wg;
        rint(iatm, 9) = rint(iatm, 9) + rhow * (tx * tx + ty * ty + tz * tz) * wg;
      }
    }
  }
  auto colsum = [&](int c) {
    double t = 0;
    for (int i = 0; i < n; ++i) t = t + rint(i, c);
    return t;
  };
  auto row = [&](int i) { return I(i + 1, 6) + "(" + nm(w, i) + ")  "; };
  rep << " \n";
  if (task == 99 || task == 104) {
    rep << " Relative Shannon entropy and relative Fisher information w.r.t. its free-state\n";
    rep << "    Atom           Rel.Shannon       Rel.Fisher(old)   Rel.Fisher(new)\n";
    for (int i = 0; i < n; ++i) rep << row(i) << F(rint(i, 0), 18, 8) << F(rint(i, 1), 18, 8) << F(rint(i, 6), 18, 8) << "\n";
    rep << " Summing up above values:" << F(colsum(0), 18, 8) << F(colsum(1), 18, 8) << F(colsum(6), 18, 8) << "\n \n";
    rep << " Shannon and Fisher information entropy of each atom\n";
    rep << "    Atom             Shannon            Fisher\n";
    for (int i = 0; i < n; ++i) rep << row(i) << F(rint(i, 2), 18, 8) << F(rint(i, 3), 18, 8) << "\n";
    rep << " Summing up above values:" << F(colsum(2), 22, 8) << F(colsum(3), 22, 8) << "\n \n";
    rep << " 1st and 2nd-order terms of each atom\n";
    rep << "    Atom           1st           2nd\n";
    for (int i = 0; i < n; ++i) rep << row(i) << F(rint(i, 4), 14, 8) << F(rint(i, 5), 14, 8) << "\n";
    rep << " Summing up above values:" << F(colsum(4), 16, 8) << F(colsum(5), 16, 8) << "\n \n";
    if (task == 104) {
      rep << " Relative g1, g2 and g3\n";
      rep << "     Atom            rel. g1           rel. g2           rel. g3\n";
      for (int i = 0; i < n; ++i) rep << row(i) << F(rint(i, 7), 18, 8) << F(rint(i, 8), 18, 8) << F(rint(i, 9), 18, 8) << "\n";
      rep << " Summing up above values:" << F(colsum(7), 18, 8) << F(colsum(8), 18, 8) << F(colsum(9), 18, 8) << "\n";
    }
  } else if (task == 102) {
    rep << " Atomic contribution to int(rho^2) and int(rho^3) under Hirshfeld partition:\n";
    rep << "    Atom            Quadratic             Cubic\n";
    for (int i = 0; i < n; ++i) rep << row(i) << detail::fmt_1PE(rint(i, 0), 20, 8, 2) << detail::fmt_1PE(rint(i, 1), 20, 8, 2) << "\n";
    rep << "    Total   " << detail::fmt_1PE(colsum(0), 20, 8, 2) << detail::fmt_1PE(colsum(1), 20, 8, 2) << "\n \n";
    rep << " Molecular quadratic Renyi entropy:" << F(-std::log10(colsum(0)), 18, 8) << "\n";
    rep << " Molecular cubic Renyi entropy:    " << F(-std::log10(colsum(1)) / 2, 18, 8) << "\n";
  } else {
    rep << " Note: rhoA=w_A(r)*rho(r) is density of A in molecule, rhoA0 is density of A in its free-state\n";
    rep << "    Atom        int(rhoA^2/rhoA0)   int(rhoA^3/rhoA0^2)\n";
    for (int i = 0; i < n; ++i) rep << row(i) << detail::fmt_1PE(rint(i, 0), 20, 8, 2) << detail::fmt_1PE(rint(i, 1), 20, 8, 2) << "\n";
    rep << "    Total   " << detail::fmt_1PE(colsum(0), 20, 8, 2) << detail::fmt_1PE(colsum(1), 20, 8, 2) << "\n \n";
    rep << " Molecular quadratic Renyi relative entropy:" << F(-std::log10(colsum(0)), 18, 8) << "\n";
    rep << " Molecular cubic Renyi relative entropy:    " << F(-std::log10(colsum(1)), 18, 8) << "\n";
  }
  FuzzyResult r;
  r.matrix = rint;
  r.report = rep.str();
  return r;
}

}  // namespace openmtf
