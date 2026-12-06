// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// visweak.f90 / otherfunc.f90 funcvsfunc: main menu 20 options 1/2/4/5.
#include "openmtf/weak.hpp"
#include "pbc.hpp"
#include "fuzzy_evengrid.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>

#include "openmtf/errors.hpp"
#include <limits>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "fortran_fmt.hpp"
#include "promol.hpp"
#include "orbeval.hpp"
#include "mwfn_linalg.hpp"
#include "openmtf/fuzzy_bond.hpp"
#include "openmtf/tables.hpp"
#include "openmtf/elements.hpp"

namespace openmtf {

namespace {
using detail::fmt_E;
using detail::fmt_F;
constexpr double b2a = kBohrToAngstrom;

// Unlike detail::fmt_I, a number wider than w is written in full (no '*'); kept as verified in P4 parity
std::string I(long long v, int w) {
  std::string s = std::to_string(v);
  return s.size() < static_cast<size_t>(w) ? std::string(static_cast<size_t>(w) - s.size(), ' ') + s : s;
}

// getgridxyz for gridv = diag(dx, dy, dz): orgx + gridv1(1)*(i-1) + gridv2(1)*(j-1) + gridv3(1)*(k-1)
Vec3 gridxyz(const GridSpec& g, int i, int j, int k) {
  if (g.vectors) return g.point(i, j, k);  // grid vectors along the cell (periodic systems)
  return {g.org[0] + g.dx * i + 0.0 * j + 0.0 * k, g.org[1] + 0.0 * i + g.dy * j + 0.0 * k,
          g.org[2] + 0.0 * i + 0.0 * j + g.dz * k};
}

std::string scatter_line(const Vec3& p, double a, double b) {  // (3f12.6,2E16.8)
  return fmt_F(p[0] * b2a, 12, 6) + fmt_F(p[1] * b2a, 12, 6) + fmt_F(p[2] * b2a, 12, 6) + fmt_E(a, 16, 8) + fmt_E(b, 16, 8) + "\n";
}
}  // namespace

GridSpec weak_grid(const Wavefunction& w, int quality) {
  return w.cell.dims > 0 ? grid_pbc(w, quality) : grid_quality(w, quality, 1.5);  // setgrid: setgrid_for_PBC for 1-3
}

WeakScatter weak_scatter(const Wavefunction& w, int option, const GridSpec& g, const FuncParams& par,
                         const EvalOptions& opt) {
  WeakPair kind;
  WeakScatter s;
  s.f1name = "sign(lambda2)rho";
  if (option == 1) kind = WeakPair::Nci, s.f2name = "RDG";
  else if (option == 2) kind = WeakPair::NciPromol, s.f2name = "RDG";
  else if (option == 4) kind = WeakPair::Iri, s.f2name = "IRI";
  else if (option == 5) kind = WeakPair::Dori, s.f2name = "DORI";
  else throw std::invalid_argument("weak interaction scatter option must be 1, 2, 4 or 5");
  if ((option == 1 || option == 4 || option == 5) && w.nmo() == 0)
    throw std::invalid_argument("Error: Wavefunction information is not available!");
  s.grid = g;
  // savecubmat: coordinates through "(D20.13)" text
  std::vector<double> xa(static_cast<size_t>(g.nx)), ya(static_cast<size_t>(g.ny)), za(static_cast<size_t>(g.nz));
  for (int k = 0; k < g.nz; ++k) za[static_cast<size_t>(k)] = detail::round_D20_13(g.org[2] + k * g.dz);
  for (int j = 0; j < g.ny; ++j) ya[static_cast<size_t>(j)] = detail::round_D20_13(g.org[1] + j * g.dy);
  for (int i = 0; i < g.nx; ++i) xa[static_cast<size_t>(i)] = detail::round_D20_13(g.org[0] + i * g.dx);
  std::vector<Vec3> pts(g.size());
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i)
        pts[static_cast<size_t>(i) + static_cast<size_t>(g.nx) * (static_cast<size_t>(j) + static_cast<size_t>(g.ny) * static_cast<size_t>(k))] =
            g.vectors ? g.point(i, j, k) : Vec3{xa[static_cast<size_t>(i)], ya[static_cast<size_t>(j)], za[static_cast<size_t>(k)]};
  if (w.cell.dims > 0) w.pbc_neigh = true;  // savecubmat: getgridxyz without rounding, gen_neigh_GTF
  evaluate_weak_pair(w, kind, pts, s.f1, s.f2, par, opt);
  return s;
}

std::string weak_scatter_text(const WeakScatter& s) {
  const GridSpec& g = s.grid;
  std::string f;
  f.reserve(g.size() * 69);
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) {
        const auto q = static_cast<Eigen::Index>(i + g.nx * (j + g.ny * k));
        f += scatter_line(gridxyz(g, i, j, k), s.f1(q), s.f2(q));
      }
  return f;
}

std::string weak_cube_text(const Wavefunction& w, const WeakScatter& s, int which) {
  if (which != 1 && which != 2) throw std::invalid_argument("cube must be 1 (func1.cub) or 2 (func2.cub)");
  Cube c;
  c.atoms = w.atoms;
  c.org = s.grid.org;
  c.axes = s.grid.axes();
  c.nx = s.grid.nx;
  c.ny = s.grid.ny;
  c.nz = s.grid.nz;
  c.values = which == 1 ? s.f1 : s.f2;
  return gridproc_export_cube(c).file;
}

void weak_set_f2(WeakScatter& s, bool within, double low, double high, double value) {
  if (s.f2_original.size() == 0) s.f2_original = s.f2;
  for (Eigen::Index q = 0; q < s.f1.size(); ++q) {
    const double x = s.f1(q);
    if (within ? (x <= high && x >= low) : (x >= high || x <= low)) s.f2(q) = value;
  }
}

void weak_restore_f2(WeakScatter& s) {
  if (s.f2_original.size() == 0) return;
  s.f2 = s.f2_original;
  s.f2_original.resize(0);
}

GridProcText weak_points_in_f2_range(const WeakScatter& s, double low, double high) {
  const GridSpec& g = s.grid;
  double rmin = 1e200, rmax = -1e200;
  long long num = 0;
  GridProcText out;
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) {
        const auto q = static_cast<Eigen::Index>(i + g.nx * (j + g.ny * k));
        const double v = s.f2(q);
        if (v <= high && v >= low) {
          ++num;
          if (v > rmax) rmax = v;
          if (v < rmin) rmin = v;
          out.file += scatter_line(gridxyz(g, i, j, k), s.f1(q), v);
        }
      }
  out.report = " Number of entries:" + I(num, 10) + "\n";
  // the original prints the min/max of function 2 under the name of function 1
  if (num >= 2) out.report += " Min and Max of " + s.f1name + " in this range" + fmt_E(rmin, 16, 8) + fmt_E(rmax, 16, 8) + "\n";
  return out;
}

void weak_screen_covalent(WeakScatter& s) {
  for (Eigen::Index q = 0; q < s.f1.size(); ++q)
    if (s.f1(q) <= -0.1) s.f2(q) = 100;
}

// ============================================================================================ IGM
namespace {
const std::vector<double>& vdwr_bohr_table() {
  static const std::vector<double> t = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_vdwr")) v.push_back(row.at(1) / b2a);
    return v;
  }();
  return t;
}
double ssq3(const double g[3]) { return g[0] * g[0] + g[1] * g[1] + g[2] * g[2]; }

// util.f90 sortr8 (exchange sort, ascending) with up to two companion integer lists
void sortr8(std::vector<double>& a, std::vector<int>* l1 = nullptr, std::vector<int>* l2 = nullptr) {
  const size_t n = a.size();
  for (size_t i = 0; i + 1 < n; ++i)
    for (size_t j = i + 1; j < n; ++j)
      if (a[i] > a[j]) {
        std::swap(a[i], a[j]);
        if (l1) std::swap((*l1)[i], (*l1)[j]);
        if (l2) std::swap((*l2)[i], (*l2)[j]);
      }
}

std::string up2(int z) {  // ind2name_up: upper-case element name, 2 characters
  std::string s(element_symbol(z));
  for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  while (s.size() < 2) s += ' ';
  return s.substr(0, 2);
}
}  // namespace

GridSpec igm_grid(const Wavefunction& w, int quality) { return w.cell.dims > 0 ? grid_pbc(w, quality) : grid_quality(w, quality, 2.0); }

IgmResult igm_analysis(const Wavefunction& w, const GridSpec& g, const IgmOptions& o) {
  if (o.type != 1 && o.type != -1 && o.type != 2) throw std::invalid_argument("IGM type must be 1, -1 or 2");
  if (o.fragments.empty()) throw std::invalid_argument("At least one fragment should be defined");
  const int n = w.natoms();
  for (const auto& f : o.fragments)
    for (int a : f)
      if (a < 1 || a > n) throw std::invalid_argument("fragment atom index out of range");
  if (o.type == 2 && w.nmo() == 0) throw std::invalid_argument("Error: Wavefunction information is not available!");
  int isl2r = o.type == 2 ? 1 : (o.sl2r != 0 ? o.sl2r : (w.nmo() > 0 ? 1 : 2));
  if (w.nmo() == 0) isl2r = 2;
  // allatm: union of the fragments, ascending
  std::vector<int> allatm;
  {
    std::vector<char> mark(static_cast<size_t>(n), 0);
    for (const auto& f : o.fragments)
      for (int a : f) mark[static_cast<size_t>(a - 1)] = 1;
    for (int i = 0; i < n; ++i)
      if (mark[static_cast<size_t>(i)]) allatm.push_back(i + 1);
  }
  IgmResult r;
  r.grid = g;
  r.fragments = o.fragments;
  r.type = o.type;
  r.vdw_scale = o.vdw_scale;
  const size_t np = g.size();
  r.sl2r = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(np));
  r.dg = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(np));
  r.dg_inter = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(np));
  std::vector<Vec3> pts(np);
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) pts[static_cast<size_t>(i + g.nx * (j + g.ny * k))] = gridxyz(g, i, j, k);  // getgridxyz
  std::ostringstream rep;
  if (w.cell.dims > 0) w.pbc_neigh = true;  // gen_neigh_GTF
  std::vector<char> dogrid;
  if (o.vdw_scale != 0) {
    rep << " \n Prescreening grids with IGMvdwscl parameter:" << fmt_F(o.vdw_scale, 6, 2) << "\n";
    const auto& vdwr = vdwr_bohr_table();
    dogrid.assign(np, 0);
    long long nfalse = 0;
    for (size_t q = 0; q < np; ++q) {
      int nwithin = 0;
      for (const auto& f : o.fragments)
        for (int a : f) {
          const Atom& at = w.atoms[static_cast<size_t>(a - 1)];
          const double d = w.cell.dims > 0 ? nearest_dist(w.cell, pbc_flags(w.cell), pts[q], at.xyz_bohr)  // nearest_dist
                                           : std::sqrt((pts[q][0] - at.xyz_bohr[0]) * (pts[q][0] - at.xyz_bohr[0]) +
                                                       (pts[q][1] - at.xyz_bohr[1]) * (pts[q][1] - at.xyz_bohr[1]) +
                                                       (pts[q][2] - at.xyz_bohr[2]) * (pts[q][2] - at.xyz_bohr[2]));
          if (d < o.vdw_scale * vdwr.at(static_cast<size_t>(at.Z))) {
            ++nwithin;
            break;
          }
        }
      if (nwithin >= 2) dogrid[q] = 1;
      else ++nfalse;
    }
    rep << " Percent of screened grids:" << fmt_F(static_cast<double>(nfalse) / static_cast<double>(np) * 100, 10, 2) << "%\n \n";
  }
  // sign(lambda2)rho (and, for IGMH, the density and gradient of the same calchessmat_dens(2) call)
  Eigen::VectorXd rhogrid, f2tmp;
  std::vector<std::array<double, 3>> gradgrid;
  {
    std::vector<Vec3> sel;
    std::vector<size_t> idx;
    for (size_t q = 0; q < np; ++q)
      if (dogrid.empty() || dogrid[q]) sel.push_back(pts[q]), idx.push_back(q);
    EvalOptions eo;
    eo.nthreads = o.nthreads;
    Eigen::VectorXd v;
    if (o.type == 2) {
      v.resize(static_cast<Eigen::Index>(sel.size()));
      rhogrid.resize(static_cast<Eigen::Index>(np));
      gradgrid.assign(np, {0, 0, 0});
      std::vector<double> rr(sel.size());
      std::vector<std::array<double, 3>> gg(sel.size());
      evaluate_sl2r_rho_grad(w, sel, v, rr, gg, eo);
      for (size_t t = 0; t < sel.size(); ++t) rhogrid(static_cast<Eigen::Index>(idx[t])) = rr[t], gradgrid[idx[t]] = gg[t];
    } else {
      v = evaluate(w, isl2r == 1 ? Func::SignL2Rho : Func::SignL2RhoPromol, sel, {}, eo);
    }
    for (size_t t = 0; t < sel.size(); ++t) r.sl2r(static_cast<Eigen::Index>(idx[t])) = v(static_cast<Eigen::Index>(t));
  }
  // delta-g and delta-g_inter
  std::string err;
#pragma omp parallel num_threads(o.nthreads)
  {
    std::vector<double> arho(static_cast<size_t>(n));
    std::vector<std::array<double, 3>> agrad(static_cast<size_t>(n));
#pragma omp for schedule(dynamic, 16)
    for (long long qq = 0; qq < static_cast<long long>(np); ++qq) {
      const size_t q = static_cast<size_t>(qq);
      if (!dogrid.empty() && !dogrid[q]) continue;
      try {
        const Vec3& p = pts[q];
        double prorho = 0, prograd[3] = {0, 0, 0};
        if (o.type != 1) {  // IGMgrad_Hirsh (proatmgrad(1)) / IGMgrad_Hirshpromol (proatmgrad(2)) for all atoms
          for (int i = 0; i < n; ++i) detail::promol_atom(w, i, p, o.type == 2 ? 1 : 2, arho[static_cast<size_t>(i)], agrad[static_cast<size_t>(i)].data());
          for (int i = 0; i < n; ++i) prorho += arho[static_cast<size_t>(i)];
          for (int c = 0; c < 3; ++c)
            for (int i = 0; i < n; ++i) prograd[c] += agrad[static_cast<size_t>(i)][static_cast<size_t>(c)];
        }
        // gradient of atom iatm (1-based) as each IGMgrad_* routine defines it
        auto atom_grad = [&](int iatm, double ag[3]) {
          const size_t i = static_cast<size_t>(iatm - 1);
          if (o.type == 1) {
            double rho;
            detail::promol_atom(w, iatm - 1, p, 2, rho, ag);
          } else if (o.type == -1) {
            for (int c = 0; c < 3; ++c) ag[c] = 2 * arho[i] / prorho * prograd[c] - agrad[i][static_cast<size_t>(c)];
          } else {
            const double realrho = rhogrid(static_cast<Eigen::Index>(q));
            const auto& realgrad = gradgrid[q];
            const double hw = prorho == 0 ? 0.0 : arho[i] / prorho;
            for (int c = 0; c < 3; ++c) {
              const double t1 = hw * realgrad[static_cast<size_t>(c)];
              double t2 = 0, t3 = 0;
              if (prorho != 0) {
                t2 = realrho / prorho * agrad[i][static_cast<size_t>(c)];
                t3 = -realrho * arho[i] / (prorho * prorho) * prograd[c];
              }
              ag[c] = t1 - t2 - t3;
            }
          }
        };
        // IGMgrad_*(list): grad = sum of atomic gradients, IGM_gradnorm = sum of their norms (zero for mIGM when
        // prorho = 0)
        auto igmgrad = [&](const std::vector<int>& list, double grad[3], double& norm) {
          grad[0] = grad[1] = grad[2] = 0;
          norm = 0;
          if (o.type == -1 && prorho == 0) return;
          for (int a : list) {
            double ag[3];
            atom_grad(a, ag);
            for (int c = 0; c < 3; ++c) grad[c] = grad[c] + ag[c];
            norm = norm + std::sqrt(ssq3(ag));
          }
        };
        double grad[3], igmn;
        igmgrad(allatm, grad, igmn);
        r.dg(static_cast<Eigen::Index>(q)) = igmn - std::sqrt(ssq3(grad));
        double gsum[3] = {0, 0, 0}, inter = 0;
        for (const auto& f : o.fragments) {
          double gt[3], tmpn;
          igmgrad(f, gt, tmpn);
          for (int c = 0; c < 3; ++c) gsum[c] = gsum[c] + gt[c];
          inter = inter + std::sqrt(ssq3(gt));
        }
        r.dg_inter(static_cast<Eigen::Index>(q)) = inter - std::sqrt(ssq3(gsum));
      } catch (const std::exception& e) {
#pragma omp critical
        err = e.what();
      }
    }
  }
  if (!err.empty()) throw std::invalid_argument(err);
  r.dg_intra = r.dg - r.dg_inter;
  const double dvol = g.vectors ? detail::evengrid_dvol(g) : ((1.0 * g.dx) * g.dy) * g.dz;  // calc_dvol: detmat of the grid vectors
  double sinter = 0, sdg = 0;
  for (Eigen::Index q = 0; q < r.dg.size(); ++q) sinter = sinter + r.dg_inter(q);
  for (Eigen::Index q = 0; q < r.dg.size(); ++q) sdg = sdg + r.dg(q);
  r.dg_inter_int = dvol * sinter;
  r.dg_int = dvol * sdg;
  r.dg_intra_int = r.dg_int - r.dg_inter_int;
  rep << " \n";
  rep << " Integral of delta-g over whole space:      " << fmt_F(r.dg_int, 12, 6) << " a.u.\n";
  rep << " Integral of delta-g_inter over whole space:" << fmt_F(r.dg_inter_int, 12, 6) << " a.u.\n";
  rep << " Integral of delta-g_intra over whole space:" << fmt_F(r.dg_intra_int, 12, 6) << " a.u.\n";
  r.report = rep.str();
  return r;
}

std::string igm_scatter_text(const IgmResult& r) {
  const GridSpec& g = r.grid;
  std::string f;
  f.reserve(g.size() * 65);
  int col = 0;
  for (int i = 0; i < g.nx; ++i)
    for (int j = 0; j < g.ny; ++j)
      for (int k = 0; k < g.nz; ++k) {  // write(10,"(4E16.8)") (((dg_inter,dg_intra,dg,sl2r,k=1,nz),j=1,ny),i=1,nx)
        const auto q = static_cast<Eigen::Index>(i + g.nx * (j + g.ny * k));
        for (double v : {r.dg_inter(q), r.dg_intra(q), r.dg(q), r.sl2r(q)}) {
          f += fmt_E(v, 16, 8);
          if (++col == 4) f += "\n", col = 0;
        }
      }
  if (col) f += "\n";
  return f;
}

std::string igm_cube_text(const Wavefunction& w, const IgmResult& r, const std::string& which) {
  const Eigen::VectorXd* v = which == "sl2r" ? &r.sl2r : which == "dg_inter" ? &r.dg_inter
                           : which == "dg_intra" ? &r.dg_intra : which == "dg" ? &r.dg : nullptr;
  if (!v) throw std::invalid_argument("cube must be sl2r, dg_inter, dg_intra or dg");
  if ((which == "dg_intra" || which == "dg") && r.vdw_scale != 0)
    throw std::invalid_argument("delta-g_intra and delta-g are not exported when IGMvdwscl is not zero");
  Cube c;
  c.atoms = w.atoms;
  c.org = r.grid.org;
  c.axes = r.grid.axes();
  c.nx = r.grid.nx;
  c.ny = r.grid.ny;
  c.nz = r.grid.nz;
  c.values = *v;
  return gridproc_export_cube(c).file;
}

void igm_screen_intra(IgmResult& r, double low, double high) {
  for (Eigen::Index q = 0; q < r.sl2r.size(); ++q)
    if (r.sl2r(q) < low || r.sl2r(q) > high) r.dg_intra(q) = 0;
}

void igm_set_outside(IgmResult& r, bool inter, double low, double high, double value) {
  if (high < low) throw std::invalid_argument("Error: Upper limit is smaller than lower limit!");
  Eigen::VectorXd& t = inter ? r.dg_inter : r.dg;
  for (Eigen::Index q = 0; q < r.sl2r.size(); ++q)
    if (r.sl2r(q) > high || r.sl2r(q) < low) t(q) = value;
}

IgmAtomPairs igm_atom_pairs(const Wavefunction& w, const IgmResult& r, int ifrag, int jfrag, int grid, int radpot,
                            int sphpot) {
  const int nf = static_cast<int>(r.fragments.size());
  if (ifrag < 1 || ifrag > nf || jfrag < 1 || jfrag > nf) throw std::invalid_argument("fragment index out of range");
  static const int rad[5] = {30, 40, 60, 75, 0}, sph[5] = {110, 170, 302, 434, 0};
  if (grid < 1 || grid > 5) throw std::invalid_argument("grid must be 1-5");
  if (grid < 5) radpot = rad[grid - 1], sphpot = sph[grid - 1];
  const std::vector<int>& f1 = r.fragments[static_cast<size_t>(ifrag - 1)];
  const std::vector<int>& f2 = r.fragments[static_cast<size_t>(jfrag - 1)];
  IgmAtomPairs out;
  if (w.cell.dims > 0)  // calcatmpairdg (visweak.f90:984); its Becke grid ignores the cell
    out.warning = " \n Warning: This function currently does not fully support periodic systems. To use it for a periodic system, "
                  "the atoms of interest should be far from box boundary!\n \n";
  out.pair_dg = atom_pair_dg(w, r.type, f1, f2, radpot, sphpot);
  const Eigen::MatrixXd& m = out.pair_dg;
  const int ni = static_cast<int>(f1.size()), nj = static_cast<int>(f2.size());
  auto rowsum = [&](const Eigen::MatrixXd& x, int i) { double s = 0; for (int j = 0; j < x.cols(); ++j) s = s + x(i, j); return s; };
  auto colsum = [&](const Eigen::MatrixXd& x, int j) { double s = 0; for (int i = 0; i < x.rows(); ++i) s = s + x(i, j); return s; };
  std::ostringstream t;
  // fragment 1
  std::vector<double> arr(static_cast<size_t>(ni));
  std::vector<int> id(static_cast<size_t>(ni));
  for (int i = 0; i < ni; ++i) arr[static_cast<size_t>(i)] = rowsum(m, i), id[static_cast<size_t>(i)] = f1[static_cast<size_t>(i)];
  sortr8(arr, &id);
  t << " Atomic delta-g indices of fragment" << I(ifrag, 3) << " and percentage contributions\n";
  double totval = 0;
  for (double x : arr) totval = totval + x;
  for (int i = ni - 1; i >= 0; --i)
    t << " Atom" << I(id[static_cast<size_t>(i)], 5) << " :" << fmt_F(arr[static_cast<size_t>(i)], 12, 6) << "  ("
      << fmt_F(arr[static_cast<size_t>(i)] / totval * 100, 7, 2) << " % )\n";
  // fragment 2
  arr.assign(static_cast<size_t>(nj), 0);
  id.assign(static_cast<size_t>(nj), 0);
  for (int j = 0; j < nj; ++j) arr[static_cast<size_t>(j)] = colsum(m, j), id[static_cast<size_t>(j)] = f2[static_cast<size_t>(j)];
  sortr8(arr, &id);
  t << " \n Atomic delta-g indices of fragment" << I(jfrag, 3) << " and percentage contributions\n";
  for (int j = nj - 1; j >= 0; --j)
    t << " Atom" << I(id[static_cast<size_t>(j)], 5) << " :" << fmt_F(arr[static_cast<size_t>(j)], 12, 6) << "  ("
      << fmt_F(arr[static_cast<size_t>(j)] / totval * 100, 7, 2) << " % )\n";
  // atomic pairs
  auto pairs = [&](const Eigen::MatrixXd& x, std::vector<double>& a, std::vector<int>& l1, std::vector<int>& l2) {
    a.clear(), l1.clear(), l2.clear();
    for (int i = 0; i < ni; ++i)
      for (int j = 0; j < nj; ++j) l1.push_back(f1[static_cast<size_t>(i)]), l2.push_back(f2[static_cast<size_t>(j)]), a.push_back(x(i, j));
    sortr8(a, &l1, &l2);
  };
  std::vector<int> l1, l2;
  pairs(m, arr, l1, l2);
  t << " \n Atomic pair delta-g indices and percentage contributions (zero terms are not shown)\n";
  for (int q = ni * nj - 1; q >= 0; --q) {
    if (arr[static_cast<size_t>(q)] == 0) continue;
    t << I(l1[static_cast<size_t>(q)], 5) << I(l2[static_cast<size_t>(q)], 5) << " :" << fmt_F(arr[static_cast<size_t>(q)], 12, 6) << "  ("
      << fmt_F(arr[static_cast<size_t>(q)] / totval * 100, 7, 2) << " % )\n";
  }
  double all = 0;
  for (int j = 0; j < nj; ++j)
    for (int i = 0; i < ni; ++i) all = all + m(i, j);  // sum(atmpairdg(:,:)), column-major
  t << " \n Sum of all atomic pair delta-g indices:" << fmt_F(all, 12, 6) << "\n";
  out.atmdg_txt = t.str();
  // IBSIW
  Eigen::MatrixXd ib(ni, nj);
  for (int i = 0; i < ni; ++i)
    for (int j = 0; j < nj; ++j) {
      const Vec3& a = w.atoms[static_cast<size_t>(f1[static_cast<size_t>(i)] - 1)].xyz_bohr;
      const Vec3& b = w.atoms[static_cast<size_t>(f2[static_cast<size_t>(j)] - 1)].xyz_bohr;
      const double dist = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])) * b2a;
      ib(i, j) = m(i, j) / (dist * dist) * 100;
    }
  std::ostringstream u;
  arr.assign(static_cast<size_t>(ni), 0);
  id.assign(static_cast<size_t>(ni), 0);
  for (int i = 0; i < ni; ++i) arr[static_cast<size_t>(i)] = rowsum(ib, i), id[static_cast<size_t>(i)] = f1[static_cast<size_t>(i)];
  sortr8(arr, &id);
  u << " Sum of related IBSIW for each atom in fragment" << I(ifrag, 3) << "\n";
  for (int i = ni - 1; i >= 0; --i) u << " Atom" << I(id[static_cast<size_t>(i)], 5) << " :" << fmt_F(arr[static_cast<size_t>(i)], 12, 6) << "\n";
  arr.assign(static_cast<size_t>(nj), 0);
  id.assign(static_cast<size_t>(nj), 0);
  for (int j = 0; j < nj; ++j) arr[static_cast<size_t>(j)] = colsum(ib, j), id[static_cast<size_t>(j)] = f2[static_cast<size_t>(j)];
  sortr8(arr, &id);
  u << " \n Sum of related IBSIW for each atom in fragment" << I(jfrag, 3) << "\n";
  for (int j = nj - 1; j >= 0; --j) u << " Atom" << I(id[static_cast<size_t>(j)], 5) << " :" << fmt_F(arr[static_cast<size_t>(j)], 12, 6) << "\n";
  pairs(ib, arr, l1, l2);
  u << " \n IBSIW index (zero terms are not shown)\n";
  for (int q = ni * nj - 1; q >= 0; --q) {
    if (arr[static_cast<size_t>(q)] == 0) continue;
    u << I(l1[static_cast<size_t>(q)], 5) << I(l2[static_cast<size_t>(q)], 5) << " :" << fmt_F(arr[static_cast<size_t>(q)], 12, 6) << "\n";
  }
  out.ibsiw_txt = u.str();
  // atmdg.pdb
  std::ostringstream pdb;
  pdb << "REMARK   Generated by Multiwfn, Totally" << I(ni + nj, 10) << " atoms\n";
  int serial = 1;
  auto line = [&](int iatm, char chain, double val) {
    const Atom& a = w.atoms[static_cast<size_t>(iatm - 1)];
    const double val2 = val / totval * 10;
    std::string nm = up2(a.Z);
    std::string nr = nm[1] == ' ' ? " " + nm.substr(0, 1) : nm;  // adjustr
    pdb << "HETATM" << I(serial++, 5) << " " << (" " + nm + " ") << " " << "MOL" << " " << chain << I(1, 4) << "    "
        << fmt_F(a.xyz_bohr[0] * b2a, 8, 3) << fmt_F(a.xyz_bohr[1] * b2a, 8, 3) << fmt_F(a.xyz_bohr[2] * b2a, 8, 3)
        << fmt_F(val2, 6, 2) << fmt_F(val, 6, 2) << "          " << nr << "\n";
  };
  for (int i = 0; i < ni; ++i) line(f1[static_cast<size_t>(i)], 'A', rowsum(m, i) * 10);
  for (int j = 0; j < nj; ++j) line(f2[static_cast<size_t>(j)], 'B', colsum(m, j) * 10);
  pdb << "END\n";
  out.atmdg_pdb = pdb.str();
  return out;
}

// ============================================================================================ aNCI
std::vector<std::vector<Atom>> read_xyz_frames(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot read " + path);
  std::vector<std::vector<Atom>> frames;
  std::string line;
  while (std::getline(in, line)) {
    std::istringstream h(line);
    int nat = 0;
    if (!(h >> nat) || nat <= 0) break;  // blank line or end of trajectory
    if (!std::getline(in, line)) throw std::runtime_error("truncated xyz frame in " + path);
    std::vector<Atom> f(static_cast<size_t>(nat));
    for (int i = 0; i < nat; ++i) {
      if (!std::getline(in, line)) throw std::runtime_error("truncated xyz frame in " + path);
      std::istringstream ls(line);
      std::string name;
      double x, y, z;
      if (!(ls >> name >> x >> y >> z)) throw std::runtime_error("bad xyz atom line: " + line);
      Atom& a = f[static_cast<size_t>(i)];
      a.Z = element_index(name);
      a.symbol = std::string(element_symbol(a.Z));
      a.nuclear_charge = a.Z;
      a.xyz_bohr = {x / b2a, y / b2a, z / b2a};
    }
    if (!frames.empty() && frames.front().size() != f.size()) throw std::runtime_error("frames have different atom counts");
    frames.push_back(std::move(f));
  }
  if (frames.empty()) throw std::runtime_error("no frame in " + path);
  return frames;
}

GridSpec anci_grid(const std::vector<Atom>& first, int quality, double aug3D) {
  Wavefunction w;
  w.atoms = first;
  return grid_quality(w, quality, aug3D);
}

AnciResult anci(const std::vector<std::vector<Atom>>& frames, const GridSpec& g, int first, int last, int nthreads,
                double maxrho) {
  if (first < 1 || last < first || last > static_cast<int>(frames.size())) throw std::invalid_argument("frame range out of bounds");
  AnciResult r;
  r.grid = g;
  r.first = first;
  r.last = last;
  const size_t np = g.size();
  std::vector<double> dens(np, 0.0);
  std::vector<std::array<double, 3>> grad(np, {0, 0, 0});
  std::vector<std::array<double, 6>> hess(np, {0, 0, 0, 0, 0, 0});
  Wavefunction w;
  for (int f = first; f <= last; ++f) {
    w.atoms = frames[static_cast<size_t>(f - 1)];
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 64)
    for (long long qq = 0; qq < static_cast<long long>(np); ++qq) {
      const int i = static_cast<int>(qq % g.nx), j = static_cast<int>((qq / g.nx) % g.ny), k = static_cast<int>(qq / (static_cast<long long>(g.nx) * g.ny));
      double rho, gr[3], h[6];
      detail::promol_density(w, gridxyz(g, i, j, k), rho, gr, h);  // calchessmat_prodens
      const size_t q = static_cast<size_t>(qq);
      dens[q] = dens[q] + rho;
      for (int c = 0; c < 3; ++c) grad[q][static_cast<size_t>(c)] = grad[q][static_cast<size_t>(c)] + gr[c];
      for (int c = 0; c < 6; ++c) hess[q][static_cast<size_t>(c)] = hess[q][static_cast<size_t>(c)] + h[c];
    }
  }
  r.atoms = frames[static_cast<size_t>(last - 1)];
  const double nfps = last - first + 1;
  r.avgdens.resize(static_cast<Eigen::Index>(np));
  r.avgrdg.resize(static_cast<Eigen::Index>(np));
  r.avgsl2r.resize(static_cast<Eigen::Index>(np));
  std::string err;
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 64)
  for (long long qq = 0; qq < static_cast<long long>(np); ++qq) {
    try {
      const size_t q = static_cast<size_t>(qq);
      const double d = dens[q] / nfps;
      double ag[3], ah[6];
      for (int c = 0; c < 3; ++c) ag[c] = grad[q][static_cast<size_t>(c)] / nfps;
      for (int c = 0; c < 6; ++c) ah[c] = hess[q][static_cast<size_t>(c)] / nfps;
      r.avgdens(qq) = d;
      const double gn = std::sqrt(ssq3(ag));
      if (maxrho != 0.0 && d >= maxrho) r.avgrdg(qq) = 100.0;
      else if (gn == 0.0 || d == 0.0) r.avgrdg(qq) = 999.0;
      else r.avgrdg(qq) = 0.161620459673995 * gn / std::pow(d, 4.0 / 3.0);
      Eigen::MatrixXd H(3, 3), S;
      H << ah[0], ah[3], ah[4], ah[3], ah[1], ah[5], ah[4], ah[5], ah[2];
      Eigen::VectorXd ev;
      detail::diagmat(H, S, ev, 100, 1e-6);
      detail::sort_ascending(ev);
      r.avgsl2r(qq) = ev(1) != 0.0 ? d * ev(1) / std::abs(ev(1)) : -d;
    } catch (const std::exception& e) {
#pragma omp critical
      err = e.what();
    }
  }
  if (!err.empty()) throw std::invalid_argument(err);
  return r;
}

std::string anci_scatter_text(const AnciResult& r) {
  const GridSpec& g = r.grid;
  std::string f;
  f.reserve(g.size() * 69);
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) {
        const auto q = static_cast<Eigen::Index>(i + g.nx * (j + g.ny * k));
        f += scatter_line(gridxyz(g, i, j, k), r.avgsl2r(q), r.avgrdg(q));
      }
  return f;
}

namespace {
std::string cube_of(const std::vector<Atom>& atoms, const GridSpec& g, const Eigen::VectorXd& v) {
  Cube c;
  c.atoms = atoms;
  c.org = g.org;
  c.axes = {Vec3{g.dx, 0, 0}, Vec3{0, g.dy, 0}, Vec3{0, 0, g.dz}};
  c.nx = g.nx;
  c.ny = g.ny;
  c.nz = g.nz;
  c.values = v;
  return gridproc_export_cube(c).file;
}
}  // namespace

std::string anci_cube_text(const AnciResult& r, const std::string& which) {
  if (which == "avgRDG") return cube_of(r.atoms, r.grid, r.avgrdg);
  if (which == "avgsl2r") return cube_of(r.atoms, r.grid, r.avgsl2r);
  if (which == "avgdens") return cube_of(r.atoms, r.grid, r.avgdens);
  throw std::invalid_argument("cube must be avgRDG, avgsl2r or avgdens");
}

std::string anci_tfi_cube_text(const std::vector<std::vector<Atom>>& frames, const AnciResult& r, int nthreads) {
  const GridSpec& g = r.grid;
  const size_t np = g.size();
  Eigen::VectorXd tf = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(np));
  Wavefunction w;
  for (int f = r.first; f <= r.last; ++f) {
    w.atoms = frames[static_cast<size_t>(f - 1)];
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 64)
    for (long long qq = 0; qq < static_cast<long long>(np); ++qq) {
      const int i = static_cast<int>(qq % g.nx), j = static_cast<int>((qq / g.nx) % g.ny), k = static_cast<int>(qq / (static_cast<long long>(g.nx) * g.ny));
      double rho, gr[3];
      detail::promol_density(w, gridxyz(g, i, j, k), rho, gr, nullptr);  // calchessmat_prodens(x,y,z,denstmp)
      const double d = rho - r.avgdens(qq);
      tf(qq) = tf(qq) + d * d;
    }
  }
  const double nfps = r.last - r.first + 1;
  for (Eigen::Index q = 0; q < tf.size(); ++q)
    tf(q) = r.avgdens(q) != 0 ? std::sqrt(tf(q) / nfps) / r.avgdens(q) : 0.0;
  return cube_of(r.atoms, g, tf);
}

// ============================================================================================ aIGM / amIGM
namespace {
// sum of fragment gradients and of their norms (IGMgrad_promol or IGMgrad_Hirshpromol per fragment) at one point
double frag_dg_inter(const Wavefunction& w, const Vec3& p, const std::vector<std::vector<int>>& frags, bool hirsh,
                     bool cut1en5, std::vector<double>& arho, std::vector<std::array<double, 3>>& agrad) {
  const int n = w.natoms();
  double gi[3] = {0, 0, 0}, norm = 0;
  if (!hirsh) {  // IGMgrad_promol: proatmgrad(2) per fragment atom
    for (const auto& f : frags) {
      double gt[3] = {0, 0, 0}, rho, ag[3];
      for (int a : f) {
        detail::promol_atom(w, a - 1, p, 2, rho, ag);
        for (int c = 0; c < 3; ++c) gt[c] = gt[c] + ag[c];
      }
      for (int c = 0; c < 3; ++c) gi[c] = gi[c] + gt[c];
      norm = norm + std::sqrt(ssq3(gt));
    }
    return norm - std::sqrt(ssq3(gi));
  }
  for (int i = 0; i < n; ++i) {
    if (cut1en5) detail::promol_atom_sto_1en5(w, i, p, arho[static_cast<size_t>(i)], agrad[static_cast<size_t>(i)].data());
    else detail::promol_atom(w, i, p, 2, arho[static_cast<size_t>(i)], agrad[static_cast<size_t>(i)].data());
  }
  double prorho = 0, prograd[3] = {0, 0, 0};
  for (int i = 0; i < n; ++i) prorho += arho[static_cast<size_t>(i)];
  if (prorho != 0) {
    for (int c = 0; c < 3; ++c)
      for (int i = 0; i < n; ++i) prograd[c] += agrad[static_cast<size_t>(i)][static_cast<size_t>(c)];
    for (const auto& f : frags) {
      double gt[3] = {0, 0, 0};
      for (int a : f) {
        const size_t i = static_cast<size_t>(a - 1);
        for (int c = 0; c < 3; ++c) gt[c] = gt[c] + (2 * arho[i] / prorho * prograd[c] - agrad[i][static_cast<size_t>(c)]);
      }
      for (int c = 0; c < 3; ++c) gi[c] = gi[c] + gt[c];
      norm = norm + std::sqrt(ssq3(gt));
    }
  }
  return norm - std::sqrt(ssq3(gi));
}
}  // namespace

AigmResult aigm(const std::vector<std::vector<Atom>>& frames, const GridSpec& g, const AigmOptions& o) {
  if (o.type != 1 && o.type != -1) throw std::invalid_argument("aIGM type must be 1 or -1");
  if (o.fragments.size() < 2) throw std::invalid_argument("At least two fragments should be defined");
  const int nat = static_cast<int>(frames.front().size());
  for (const auto& f : o.fragments)
    for (int a : f)
      if (a < 1 || a > nat) throw std::invalid_argument("fragment atom index out of range");
  AigmResult r;
  r.grid = g;
  r.type = o.type;
  r.fragments = o.fragments;
  r.first = o.first;
  r.last = o.last == 0 ? static_cast<int>(frames.size()) : o.last;
  if (r.first < 1 || r.last < r.first || r.last > static_cast<int>(frames.size())) throw std::invalid_argument("frame range out of bounds");
  std::ostringstream rep;
  if (o.last != 0)
    rep << " Selected" << I(r.last - r.first + 1, 8) << " frames, frames from" << I(r.first, 8) << " to" << I(r.last, 8) << " will be processed\n";
  const size_t np = g.size();
  std::vector<Vec3> pts(np);
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) pts[static_cast<size_t>(i + g.nx * (j + g.ny * k))] = gridxyz(g, i, j, k);
  auto within = [](const Vec3& p, const Atom& a, double scale) {
    const double d = std::sqrt((p[0] - a.xyz_bohr[0]) * (p[0] - a.xyz_bohr[0]) + (p[1] - a.xyz_bohr[1]) * (p[1] - a.xyz_bohr[1]) +
                               (p[2] - a.xyz_bohr[2]) * (p[2] - a.xyz_bohr[2]));
    return d < scale * vdwr_bohr_table().at(static_cast<size_t>(a.Z));
  };
  if (o.vdw_scale != 0) {
    rep << " \n Prescreening grids with amIGMvdwscl parameter:" << fmt_F(o.vdw_scale, 6, 2) << "\n";
    r.dogrid.assign(np, 0);
    const std::vector<Atom>& f1 = frames.front();  // a(:) is still the first frame here
    for (size_t q = 0; q < np; ++q)
      for (int a : o.fragments[0])
        if (within(pts[q], f1[static_cast<size_t>(a - 1)], o.vdw_scale)) {
          r.dogrid[q] = 1;
          break;
        }
    auto pct = [&](const std::vector<char>& d) {
      long long nf = 0;
      for (char x : d) nf += !x;
      return fmt_F(static_cast<double>(nf) / static_cast<double>(np) * 100, 10, 2);
    };
    rep << " first stage percent of screened grids:" << pct(r.dogrid) << "%\n";
    std::vector<char> tmp(np, 0);
    for (int fr = r.first; fr <= r.last; ++fr) {
      const auto& at = frames[static_cast<size_t>(fr - 1)];
      for (size_t q = 0; q < np; ++q) {
        if (!r.dogrid[q] || tmp[q]) continue;
        for (size_t fi = 1; fi < o.fragments.size() && !tmp[q]; ++fi)
          for (int a : o.fragments[fi])
            if (within(pts[q], at[static_cast<size_t>(a - 1)], o.vdw_scale)) {
              tmp[q] = 1;
              break;
            }
      }
    }
    for (size_t q = 0; q < np; ++q)
      if (!tmp[q]) r.dogrid[q] = 0;
    rep << " Final percent of screened grids:" << pct(r.dogrid) << "%\n";
  }
  // avg_rhogradhess (dogrid points only) + avg_RDG_sl2r (all points)
  const double nfps = r.last - r.first + 1;
  std::vector<double> dens(np, 0.0);
  std::vector<std::array<double, 3>> grad(np, {0, 0, 0});
  std::vector<std::array<double, 6>> hess(np, {0, 0, 0, 0, 0, 0});
  Wavefunction w;
  for (int fr = r.first; fr <= r.last; ++fr) {
    w.atoms = frames[static_cast<size_t>(fr - 1)];
#pragma omp parallel for num_threads(o.nthreads) schedule(dynamic, 64)
    for (long long qq = 0; qq < static_cast<long long>(np); ++qq) {
      const size_t q = static_cast<size_t>(qq);
      if (!r.dogrid.empty() && !r.dogrid[q]) continue;
      double rho, gr[3], h[6];
      detail::promol_density(w, pts[q], rho, gr, h);
      dens[q] = dens[q] + rho;
      for (int c = 0; c < 3; ++c) grad[q][static_cast<size_t>(c)] = grad[q][static_cast<size_t>(c)] + gr[c];
      for (int c = 0; c < 6; ++c) hess[q][static_cast<size_t>(c)] = hess[q][static_cast<size_t>(c)] + h[c];
    }
  }
  r.avgdens.resize(static_cast<Eigen::Index>(np));
  r.avgrdg.resize(static_cast<Eigen::Index>(np));
  r.avgsl2r.resize(static_cast<Eigen::Index>(np));
  for (size_t q = 0; q < np; ++q) {
    const double d = dens[q] / nfps;
    double ag[3], ah[6];
    for (int c = 0; c < 3; ++c) ag[c] = grad[q][static_cast<size_t>(c)] / nfps;
    for (int c = 0; c < 6; ++c) ah[c] = hess[q][static_cast<size_t>(c)] / nfps;
    const auto qi = static_cast<Eigen::Index>(q);
    r.avgdens(qi) = d;
    const double gn = std::sqrt(ssq3(ag));
    if (0.1 != 0.0 && d >= 0.1) r.avgrdg(qi) = 100.0;  // RDGprodens_maxrho
    else if (gn == 0.0 || d == 0.0) r.avgrdg(qi) = 999.0;
    else r.avgrdg(qi) = 0.161620459673995 * gn / std::pow(d, 4.0 / 3.0);
    Eigen::MatrixXd H(3, 3), S;
    H << ah[0], ah[3], ah[4], ah[3], ah[1], ah[5], ah[4], ah[5], ah[2];
    Eigen::VectorXd ev;
    detail::diagmat(H, S, ev, 100, 1e-6);
    detail::sort_ascending(ev);
    r.avgsl2r(qi) = ev(1) != 0.0 ? d * ev(1) / std::abs(ev(1)) : -d;
  }
  // averaged delta-g_inter
  r.dg_inter = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(np));
  for (int fr = r.first; fr <= r.last; ++fr) {
    w.atoms = frames[static_cast<size_t>(fr - 1)];
#pragma omp parallel num_threads(o.nthreads)
    {
      std::vector<double> arho(static_cast<size_t>(nat));
      std::vector<std::array<double, 3>> agrad(static_cast<size_t>(nat));
#pragma omp for schedule(dynamic, 64)
      for (long long qq = 0; qq < static_cast<long long>(np); ++qq) {
        const size_t q = static_cast<size_t>(qq);
        if (o.vdw_scale != 0 && !r.dogrid[q]) continue;
        r.dg_inter(qq) = r.dg_inter(qq) + frag_dg_inter(w, pts[q], o.fragments, o.type == -1, true, arho, agrad);
      }
    }
  }
  r.dg_inter = r.dg_inter / nfps;
  r.atoms = frames[static_cast<size_t>(r.last - 1)];
  r.report = rep.str();
  return r;
}

std::string aigm_scatter_text(const AigmResult& r) {
  const GridSpec& g = r.grid;
  std::string f;
  int col = 0;
  for (int i = 0; i < g.nx; ++i)
    for (int j = 0; j < g.ny; ++j)
      for (int k = 0; k < g.nz; ++k) {
        const auto q = static_cast<Eigen::Index>(i + g.nx * (j + g.ny * k));
        for (double v : {r.avgsl2r(q), r.dg_inter(q)}) {
          f += fmt_E(v, 16, 8);
          if (++col == 2) f += "\n", col = 0;
        }
      }
  if (col) f += "\n";
  return f;
}

std::string aigm_cube_text(const AigmResult& r, const std::string& which) {
  if (which == "avgdg_inter") return cube_of(r.atoms, r.grid, r.dg_inter);
  if (which == "avgsl2r") return cube_of(r.atoms, r.grid, r.avgsl2r);
  if (which == "avgRDG") return cube_of(r.atoms, r.grid, r.avgrdg);
  throw std::invalid_argument("cube must be avgdg_inter, avgsl2r or avgRDG");
}

std::string aigm_tfi_cube_text(const std::vector<std::vector<Atom>>& frames, const AigmResult& r, int nthreads) {
  AnciResult a;
  a.grid = r.grid;
  a.avgdens = r.avgdens;
  a.atoms = r.atoms;
  a.first = r.first;
  a.last = r.last;
  return anci_tfi_cube_text(frames, a, nthreads);
}

std::pair<std::string, std::string> aigm_std_cube_texts(const std::vector<std::vector<Atom>>& frames, const AigmResult& r,
                                                        int nthreads) {
  const GridSpec& g = r.grid;
  const size_t np = g.size();
  const int nat = static_cast<int>(frames.front().size());
  std::vector<Vec3> pts(np);
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i) pts[static_cast<size_t>(i + g.nx * (j + g.ny * k))] = gridxyz(g, i, j, k);
  Eigen::VectorXd sd = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(np));
  Wavefunction w;
  for (int fr = r.first; fr <= r.last; ++fr) {
    w.atoms = frames[static_cast<size_t>(fr - 1)];
#pragma omp parallel num_threads(nthreads)
    {
      std::vector<double> arho(static_cast<size_t>(nat));
      std::vector<std::array<double, 3>> agrad(static_cast<size_t>(nat));
#pragma omp for schedule(dynamic, 64)
      for (long long qq = 0; qq < static_cast<long long>(np); ++qq) {
        const size_t q = static_cast<size_t>(qq);
        if (!r.dogrid.empty() && !r.dogrid[q]) continue;
        const double d = frag_dg_inter(w, pts[q], r.fragments, true, false, arho, agrad) - r.dg_inter(qq);
        sd(qq) = sd(qq) + d * d;
      }
    }
  }
  const double nfps = r.last - r.first + 1;
  for (Eigen::Index q = 0; q < sd.size(); ++q) sd(q) = std::sqrt(sd(q) / nfps);
  const std::string stdcube = cube_of(r.atoms, g, sd);
  for (Eigen::Index q = 0; q < sd.size(); ++q) sd(q) = sd(q) / r.dg_inter(q);
  return {stdcube, cube_of(r.atoms, g, sd)};
}

// ============================================================================================ vdW potential
GridSpec vdw_grid(const Wavefunction& w, int quality) { return w.cell.dims > 0 ? grid_pbc(w, quality) : grid_quality(w, quality, 8.0); }

VdwPotentialGrids vdw_potential(const Wavefunction& w, const GridSpec& g, int probe, int nthreads) {
  const auto& uff = data_table("element_UFF");  // Z D x
  if (probe < 1 || probe > static_cast<int>(uff.size())) throw std::invalid_argument("probe element out of range");
  VdwPotentialGrids v;
  v.grid = g;
  std::string name(element_symbol(probe));
  if (name.size() < 2) name += ' ';
  std::ostringstream rep;
  rep << " Parameters of UFF forcefield are used in this module\n";
  rep << " Element of probe atom: " << name << "\n";
  rep << " UFF atomic well depth:" << fmt_F(uff[static_cast<size_t>(probe - 1)][1], 10, 3) << " kcal/mol\n";
  rep << " UFF atomic radius:    " << fmt_F(uff[static_cast<size_t>(probe - 1)][2] / 2, 10, 3) << " Angstrom\n";
  v.report = rep.str();
  const size_t np = g.size();
  v.repulsion.resize(static_cast<Eigen::Index>(np));
  v.dispersion.resize(static_cast<Eigen::Index>(np));
  v.vdw.resize(static_cast<Eigen::Index>(np));
  std::string err;
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 16)
  for (long long qq = 0; qq < static_cast<long long>(np); ++qq) {
    try {
      const int i = static_cast<int>(qq % g.nx), j = static_cast<int>((qq / g.nx) % g.ny), k = static_cast<int>(qq / (static_cast<long long>(g.nx) * g.ny));
      double rp, dp;
      detail::vdw_potential_parts(w, gridxyz(g, i, j, k), probe, rp, dp);
      v.repulsion(qq) = rp;
      v.dispersion(qq) = dp;
      v.vdw(qq) = rp + dp;
    } catch (const std::exception& e) {
#pragma omp critical
      err = e.what();
    }
  }
  if (!err.empty()) throw std::invalid_argument(err);
  return v;
}

std::string vdw_cube_text(const Wavefunction& w, const VdwPotentialGrids& v, const std::string& which) {
  const Eigen::VectorXd* d = which == "repul" ? &v.repulsion : which == "disp" ? &v.dispersion : which == "vdW" ? &v.vdw : nullptr;
  if (!d) throw std::invalid_argument("cube must be repul, disp or vdW");
  Cube c;
  c.atoms = w.atoms;
  c.org = v.grid.org;
  c.axes = v.grid.axes();
  c.nx = v.grid.nx;
  c.ny = v.grid.ny;
  c.nz = v.grid.nz;
  c.values = *d;
  return gridproc_export_cube(c).file;
}

}  // namespace openmtf
