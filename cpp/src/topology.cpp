// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Topology analysis (topology.f90): topo_main menu actions, findcp (2096), sortCP (2295), findpath (1919), sortpath
// (2319), path_cp (2044), genbassurf (1811), NCP2atmidx / BCP2atmidx, retainpath, showtoposummary, export_all_BP_CP,
// showPHrelat. The original runs the searches in parallel with a critical section; openMTF runs them in order, which
// is what the original does with nthreads=1.
#include "openmtf/topology.hpp"

#include <cmath>

#include "openmtf/errors.hpp"
#include <map>
#include <sstream>
#include <stdexcept>

#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/point_report.hpp"
#include "openmtf/tables.hpp"

#include "fortran_fmt.hpp"
#include "krout.hpp"
#include "linalg3.hpp"
#include "pbc.hpp"
#include "mwfn_linalg.hpp"
#include "delvirorb.hpp"

extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);
extern "C" int LAPACKE_dgesvd(int matrix_layout, char jobu, char jobvt, int m, int n, double* a, int lda, double* s,
                              double* u, int ldu, double* vt, int ldvt, double* superb);

namespace openmtf {

namespace detail {
std::vector<int> delvirorb_kept(const Wavefunction& w) {
  const int wt = static_cast<int>(w.kind);
  const int nmo = w.nmo();
  constexpr int nvirsave = 10;
  if (w.basis && (wt == 0 || wt == 1 || wt == 2)) {
    if (wt == 0 || wt == 2) {
      int idxHOMO = 0;
      if (wt == 0)
        for (idxHOMO = nmo; idxHOMO >= 1; --idxHOMO)
          if (std::lround(w.occ[static_cast<size_t>(idxHOMO - 1)]) == 2) break;
      if (wt == 0 && nmo > idxHOMO + nvirsave) {
        std::vector<int> idx;
        for (int i = 0; i < idxHOMO + nvirsave; ++i) idx.push_back(i);
        return idx;
      }
    } else {  // U: getHOMOidx by orbital energies, then keep LUMO+9 of both spins
      int idxHOMO = 0;
      bool anyene = false;
      for (double e : w.energy)
        if (e != 0) anyene = true;
      if (anyene) {
        double ealow = -1e20;
        for (int imo = 1; imo <= nmo; ++imo) {
          if (std::lround(w.occ[static_cast<size_t>(imo - 1)]) == 0) continue;
          if (w.spin[static_cast<size_t>(imo - 1)] == Spin::Alpha && w.energy[static_cast<size_t>(imo - 1)] >= ealow) {
            idxHOMO = imo;
            ealow = w.energy[static_cast<size_t>(imo - 1)];
          }
        }
      } else {
        int itmp;
        for (itmp = nmo; itmp >= 1; --itmp)
          if (w.spin[static_cast<size_t>(itmp - 1)] == Spin::Alpha) break;
        for (idxHOMO = itmp; idxHOMO >= 1; --idxHOMO)
          if (std::lround(w.occ[static_cast<size_t>(idxHOMO - 1)]) == 1) break;
      }
      const int npres = idxHOMO + nvirsave;
      if (nmo / 2 > npres) {
        std::vector<int> idx;
        for (int i = 0; i < npres; ++i) idx.push_back(i);
        for (int i = 0; i < npres; ++i) idx.push_back(nmo / 2 + i);
        return idx;
      }
    }
  }
  return {};
}

Wavefunction delvirorb(const Wavefunction& in, bool* deleted) {
  Wavefunction w = in;
  const std::vector<int> idx = delvirorb_kept(in);
  if (deleted) *deleted = !idx.empty();
  if (idx.empty()) return w;
  Eigen::MatrixXd c(static_cast<Eigen::Index>(idx.size()), w.gtf.coef.cols());
  std::vector<double> occ, ene;
  std::vector<Spin> sp;
  for (size_t k = 0; k < idx.size(); ++k) {
    c.row(static_cast<Eigen::Index>(k)) = in.gtf.coef.row(idx[k]);
    occ.push_back(in.occ[static_cast<size_t>(idx[k])]);
    ene.push_back(in.energy[static_cast<size_t>(idx[k])]);
    sp.push_back(in.spin[static_cast<size_t>(idx[k])]);
  }
  w.gtf.coef = c;
  w.occ = occ;
  w.energy = ene;
  w.spin = sp;
  return w;
}
}  // namespace detail


namespace {

constexpr double kPi = 3.141592653589793;
constexpr double kB2A = 0.529177210903;

size_t U(int i) { return static_cast<size_t>(i); }
std::string F(double x, int w, int d) { return detail::fmt_F(x, w, d); }
std::string I(long v, int w) {
  return detail::fmt_I(v, w);
}
std::string A2(std::string s) {
  s.resize(2, ' ');
  return s;
}
const char* lab(int type) {
  static const char* L[5] = {"  ??  ", "(3,-3)", "(3,-1)", "(3,+1)", "(3,+3)"};
  return L[(type >= 0 && type <= 4) ? type : 0];
}
/// nearest_dist for periodic systems (image of b nearest to a), plain distance otherwise
double pdist(const Wavefunction& w, const Vec3& a, const Vec3& b);
double dist3(const Vec3& a, const Vec3& b) {
  return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
}
double pdist(const Wavefunction& w, const Vec3& a, const Vec3& b) {
  return w.cell.dims > 0 ? nearest_dist(w.cell, pbc_flags(w.cell), a, b) : dist3(a, b);
}
const std::vector<double>& table_bohr(const char* name) {
  static std::map<std::string, std::vector<double>> cache;
  auto it = cache.find(name);
  if (it != cache.end()) return it->second;
  std::vector<double> v(kNumElements + 1, 0.0);
  for (const auto& row : data_table(name)) {
    const int z = static_cast<int>(row.at(0));
    if (z >= 0 && z <= kNumElements) v[U(z)] = row.at(1) / kB2A;
  }
  return cache.emplace(name, std::move(v)).first->second;
}

detail::Mat3 to_mat3(const Eigen::Matrix3d& h) {
  detail::Mat3 m;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) m[U(i)][U(j)] = h(i, j);
  return m;
}

/// topo_main entry: delvirorb(1) (sub.f90:2602, idelvirorb=1) and gen_GTFuniq(0) (sub.f90:2773).
Wavefunction topo_wavefunction(const Wavefunction& in, std::string& note) {
  bool deleted = false;
  Wavefunction w = detail::delvirorb(in, &deleted);
  std::ostringstream o;
  if (deleted) o << " Note: Virtual orbitals higher than LUMO+9 have been temporarily discarded for saving computational time\n\n";
  // gen_GTFuniq: GTFs with identical centre, type and exponent combined, coefficients summed in order
  const int np = w.nprims();
  if (np > 0) {
    std::vector<int> combined(U(np), 0);
    std::vector<Primitive> prims;
    std::vector<Eigen::VectorXd> cols;
    for (int i = 0; i < np; ++i) {
      if (combined[U(i)]) continue;
      prims.push_back(w.gtf.prims[U(i)]);
      Eigen::VectorXd c = w.gtf.coef.col(i);
      for (int j = i + 1; j < np; ++j) {
        const Primitive& a = w.gtf.prims[U(i)];
        const Primitive& b = w.gtf.prims[U(j)];
        if (b.center == a.center && b.type == a.type && b.exp == a.exp) {
          c = c + w.gtf.coef.col(j);
          combined[U(j)] = 1;
        }
      }
      cols.push_back(c);
    }
    Eigen::MatrixXd coef(w.gtf.coef.rows(), static_cast<Eigen::Index>(prims.size()));
    for (size_t k = 0; k < cols.size(); ++k) coef.col(static_cast<Eigen::Index>(k)) = cols[k];
    w.gtf.prims = prims;
    w.gtf.coef = coef;
    o << " Unique GTFs have been constructed. Number of unique GTFs:" << I(static_cast<long>(prims.size()), 8) << "\n";
  }
  o << " \n          !!! Note: All length units in this module are Bohr !!!\n";
  note = o.str();
  return w;
}

}  // namespace

Topology::Topology(const Wavefunction& w, int nthreads) : nthreads_(nthreads) {
  w_ = topo_wavefunction(w, entry_);
}

// ------------------------------------------------------------------------------------------------ -11 / -1
std::string Topology::select_function(int func, const FuncParams& par, int iri_type) {
  if (!is_real_space_func(func)) throw std::invalid_argument("topology: function must be 1..25, 44 or 100");
  std::ostringstream o;
  if (!cps_.empty() || !paths_.empty() || !surfs_.empty()) o << " Note: All found CPs, paths, surfaces have been cleaned\n";
  cps_.clear();
  paths_.clear();
  surfs_.clear();
  cp2surf_.clear();
  p_.value_low = p_.value_high = 0;
  func_ = func;
  par_ = par;
  const int user = func == static_cast<int>(Func::User) ? par.user.id : 0;
  if (func == 1 || func == 2 || func == 4 || (user >= 49 && user <= 51)) {
    p_.gradconv = 1e-7;
    p_.dispconv = 1e-8;
  } else if (func == 3 || func == 9 || func == 10 || user == 52) {
    p_.gradconv = 1e-5;
    p_.dispconv = 1e-6;
  } else {
    p_.gradconv = 1e-4;
    p_.dispconv = 1e-5;
  }
  o << " Note: Some CP searching and path generating parameters have been automatically reset\n";
  p_.method = 1;
  p_.sphrad = 3.0;
  p_.nsurfpt = 100;
  if (func == 1) {
    p_.maxpathpttry = 451;
    p_.pathstepsize = 0.03;
    p_.nsurfpathpercp = 60;
    p_.surfpathstpsiz = 0.03;
  } else {
    if (func == 4) p_.sphrad = 1.5;
    p_.maxpathpttry = 901;
    p_.pathstepsize = 0.015;
    if (func == 4) p_.numsearchpt = 5000;
    p_.nsurfpathpercp = 200;
    p_.surfpathstpsiz = 0.008;
  }
  if (func == 13 && par_.rdg_maxrho != 0) {
    o << " Note: RDG_maxrho parameter has been temporarily set to 0\n";
    par_.rdg_maxrho = 0;
  }
  if (func == 24 && par_.iri_rhocut != 0) {
    o << " Note: IRI_rhocut parameter has been temporarily set to 0\n";
    par_.iri_rhocut = 0;
  }
  if (func == 13 || func == 24) {
    if (func == 24 && iri_type == 2) {
      o << " Note: CP searching method has been changed to Barzilai-Borwein\n";
      p_.method = 2;
    } else {
      o << " Note: CP searching method has been changed to steepest descent method, because it is most suitable for this "
           "case. In addition, gradient convergence criterion has been changed to a very large value (1000) to deactivate "
           "its effect, because for IRI or RDG, it is almost impossible to use steepest descent method to converge very "
           "accurately to a position with small enough gradient\n";
      p_.method = 4;
      p_.dispconv = 0.0001;
      p_.gradconv = 1000;
      p_.numsearchpt = 1000;
    }
  } else if (func == 25) {
    o << " Note: CP searching method has been changed to steepest descent method, because it is most suitable for this case\n";
    p_.method = 4;
    p_.numsearchpt = 100;
  }
  return o.str();
}

void Topology::restore_search_defaults() {  // -1 -> -1 (note: the original sets "gradonv", a typo, not gradconv)
  p_.maxcyc = 120;
  p_.stepscale = 1.0;
  p_.dispconv = 1e-9;
  p_.minicpdis = 0.03;
  p_.vdwsumcrit = 1.2;
  p_.value_low = p_.value_high = 0;
  p_.singularcrit = 5e-22;
  p_.trustrad = 0.5;
  p_.method = 1;
  isearch_ = 0;
  searchlist_.clear();
}

std::string Topology::set_search_atoms(const std::vector<int>& atoms) {
  for (int a : atoms)
    if (a < 0 || a > w_.natoms()) {
      isearch_ = 0;
      searchlist_.clear();
      return " Error: The range exceeded valid range!\n";
    }
  if (atoms.empty()) {
    isearch_ = 0;
    searchlist_.clear();
    return "";
  }
  isearch_ = 1;
  searchlist_.clear();
  for (int a : atoms) searchlist_.push_back(a - 1);
  return " Done! There are" + I(static_cast<long>(atoms.size()), 6) + " atoms in the range\n";
}

std::string Topology::set_search_fragments(const std::vector<int>& l1, const std::vector<int>& l2) {
  const int n = w_.natoms();
  for (int a : l1)
    if (a < 0 || a > n) throw std::invalid_argument("topology: atom index out of range");
  for (int a : l2)
    if (a < 0 || a > n) throw std::invalid_argument("topology: atom index out of range");
  inlist1_.assign(U(n), false);
  inlist2_.assign(U(n), false);
  for (int a : l1) inlist1_[U(a - 1)] = true;
  for (int a : l2) inlist2_[U(a - 1)] = true;
  isearch_ = 2;
  searchlist_.clear();
  for (int a : l1) searchlist_.push_back(a - 1);
  for (int a : l2) searchlist_.push_back(a - 1);
  return " Done! There are" + I(static_cast<long>(l1.size()), 6) + " atoms in the range\n \n Done! There are" +
         I(static_cast<long>(l2.size()), 6) + " atoms in the range\n";
}

std::vector<int> Topology::search_list() const {
  if (isearch_ != 0) return searchlist_;
  std::vector<int> l;
  for (int i = 0; i < w_.natoms(); ++i) l.push_back(i);
  return l;
}

// ------------------------------------------------------------------------------------------------ findcp
void Topology::grad_at(const Vec3& r, double& value, double g[3]) const {
  const FunctionDerivatives d = function_derivatives(w_, static_cast<Func>(func_), r, par_);
  value = d.value;
  for (int c = 0; c < 3; ++c) g[c] = d.grad[c];
}

bool find_cp(const Wavefunction& w, int func, const FuncParams& par, const TopoParams& p, const Vec3& start,
             std::vector<CriticalPoint>& cps) {
  Eigen::Vector3d coord(start[0], start[1], start[2]);
  Eigen::Vector3d grad = Eigen::Vector3d::Zero(), disp = Eigen::Vector3d::Zero(), gvec = Eigen::Vector3d::Zero(), gvec_old;
  Eigen::Matrix3d hess = Eigen::Matrix3d::Zero();
  double value = 0;
  const Func f = static_cast<Func>(func);
  auto at = [&](const Eigen::Vector3d& c) { return Vec3{c[0], c[1], c[2]}; };
  const bool pbc = w.cell.dims > 0;
  const PbcFlags pf = pbc_flags(w.cell);
  auto wrap = [&](Eigen::Vector3d& c) {  // move_to_cell
    const Vec3 m = move_to_cell(w.cell, pf, at(c));
    c = Eigen::Vector3d(m[0], m[1], m[2]);
  };
  if (pbc) wrap(coord);  // topology.f90:2109
  for (int i = 1; i <= p.maxcyc; ++i) {
    if (p.method == 1) {
      const FunctionDerivatives d = function_derivatives(w, f, at(coord), par);
      value = d.value;
      grad = d.grad;
      hess = d.hess;
      if (std::abs(detail::detmat3(to_mat3(hess))) < p.singularcrit) break;
      const Eigen::MatrixXd inv = detail::invmat_krout(Eigen::MatrixXd(hess));
      for (int r = 0; r < 3; ++r) {  // disp=-matmul(invmat(hess,3),grad)
        double s = 0;
        for (int k = 0; k < 3; ++k) s = s + inv(r, k) * grad[k];
        disp[r] = -s;
      }
    } else if (p.method == 2) {
      gvec_old = gvec;
      const FunctionDerivatives d = function_derivatives(w, f, at(coord), par);
      value = d.value;
      gvec = d.grad;
      if (i > 1) {
        const Eigen::Vector3d dvec = disp;
        double val1 = 0, val2 = 0;
        for (int k = 0; k < 3; ++k) val1 = val1 + dvec[k] * (gvec[k] - gvec_old[k]);
        for (int k = 0; k < 3; ++k) val2 = val2 + (gvec[k] - gvec_old[k]) * (gvec[k] - gvec_old[k]);
        disp = -val1 / val2 * gvec;
      } else {
        const double gn = std::sqrt(gvec[0] * gvec[0] + gvec[1] * gvec[1] + gvec[2] * gvec[2]);
        if (gn < 1e-20) disp.setZero();
        else disp = -gvec * 0.01 / gn;
      }
      grad = gvec;
    } else {  // 3 steepest ascent, 4 steepest descent: line search
      const FunctionDerivatives d = function_derivatives(w, f, at(coord), par);
      value = d.value;
      gvec = d.grad;
      const double gn = std::sqrt(gvec[0] * gvec[0] + gvec[1] * gvec[1] + gvec[2] * gvec[2]);
      const Eigen::Vector3d tv = gvec / gn;
      double sclfac = 0.1;
      constexpr int micromax = 30;
      int imicro;
      for (imicro = 1; imicro <= micromax; ++imicro) {
        const Eigen::Vector3d dt = p.method == 3 ? Eigen::Vector3d(sclfac * tv) : Eigen::Vector3d(-sclfac * tv);
        const Vec3 test{coord[0] + dt[0], coord[1] + dt[1], coord[2] + dt[2]};
        const double tval = evaluate(w, f, std::span<const Vec3>(&test, 1), par)(0);
        if ((p.method == 3 && tval > value) || (p.method == 4 && tval < value)) {
          disp = dt;
          break;
        }
        sclfac = sclfac / 2.5;
      }
      if (imicro == micromax + 1) {
        disp.setZero();
        gvec.setZero();
      }
      grad = gvec;
    }
    const double gradnorm = std::sqrt(grad[0] * grad[0] + grad[1] * grad[1] + grad[2] * grad[2]);
    disp = p.stepscale * disp;
    if (p.trustrad > 0) {
      const double dn = std::sqrt(disp[0] * disp[0] + disp[1] * disp[1] + disp[2] * disp[2]);
      if (dn > p.trustrad) disp = disp * p.trustrad / dn;
    }
    const double dispnorm = std::sqrt(disp[0] * disp[0] + disp[1] * disp[1] + disp[2] * disp[2]);
    coord = coord + disp;
    if (pbc) wrap(coord);  // topology.f90:2208
    if (dispnorm < p.dispconv && gradnorm < p.gradconv) {
      if (p.method != 1) {
        const FunctionDerivatives d = function_derivatives(w, f, at(coord), par);
        value = d.value;
        hess = d.hess;
      }
      bool inew = true;
      for (const auto& c : cps)
        if ((pbc ? nearest_dist(w.cell, pf, at(coord), c.r) : dist3(at(coord), c.r)) <= p.minicpdis) {
          inew = false;
          break;
        }
      if (p.value_low != p.value_high && (value < p.value_low || value > p.value_high)) inew = false;
      int igt0 = 0;
      if (inew) {  // diagsymat (DSYEV)
        Eigen::Matrix3d a = hess;
        Eigen::Vector3d ev;
        const int info = LAPACKE_dsyev(102, 'V', 'U', 3, a.data(), 3, ev.data());
        for (int k = 0; k < 3; ++k)
          if (ev[k] > 0) ++igt0;
        if (info != 0) inew = false;
        if (ev[0] == 0 && ev[1] == 0 && ev[2] == 0) inew = false;
      }
      if (p.method == 3 && igt0 != 0) inew = false;
      if (p.method == 4 && igt0 != 3) inew = false;
      if (inew) cps.push_back({at(coord), igt0 == 3 ? 4 : igt0 == 2 ? 3 : igt0 == 1 ? 2 : 1});
      return inew;
    }
  }
  return false;
}

void Topology::findcp(const Vec3& start) { find_cp(w_, func_, par_, p_, start, cps_); }



void Topology::sort_cps(size_t first) {  // sortCP: exchange sort on 0.234134x+1.9837322y-0.5413578924z
  auto key = [](const Vec3& r) { return r[0] * 0.234134 + r[1] * 1.9837322 - r[2] * 0.5413578924; };
  for (size_t i = first; i < cps_.size(); ++i)
    for (size_t j = i + 1; j < cps_.size(); ++j)
      if (key(cps_[i].r) > key(cps_[j].r)) std::swap(cps_[i], cps_[j]);
}

std::string Topology::new_cp_summary(size_t numcpold) const {
  std::ostringstream o;
  o << "                             ---- Summary ----\n";
  o << "  Index                       Coordinate               Type\n";
  for (size_t i = numcpold; i < cps_.size(); ++i)
    o << I(static_cast<long>(i + 1), 6) << F(cps_[i].r[0], 15, 8) << F(cps_[i].r[1], 15, 8) << F(cps_[i].r[2], 15, 8) << "   "
      << lab(cps_[i].type) << "\n";
  return o.str();
}

// ------------------------------------------------------------------------------------------------ searches 1-6
std::string Topology::search_from_points(const std::vector<Vec3>& starts, const std::vector<std::string>& lines) {
  std::ostringstream o;
  const size_t old = cps_.size();
  for (size_t k = 0; k < starts.size(); ++k) {
    if (k < lines.size()) o << lines[k];
    findcp(starts[k]);
  }
  if (cps_.size() == old) {
    o << " No new critical point was found\n";
  } else {
    o << " Found" << I(static_cast<long>(cps_.size() - old), 5) << " new critical points\n";
    sort_cps(old);
    o << new_cp_summary(old);
  }
  return o.str();
}

std::string Topology::search_nuclei() {
  const std::vector<int> l = search_list();
  const size_t old = cps_.size();
  const double gbk = p_.gradconv;
  p_.gradconv = 1;  // removed for the sharp density of heavy nuclei
  for (int ia : l) findcp(w_.atoms[U(ia)].xyz_bohr);
  std::ostringstream o;
  if (cps_.size() != old) {
    sort_cps(old);
    o << new_cp_summary(old);
  }
  o << " Totally find" << I(static_cast<long>(cps_.size() - old), 6) << " new critical points\n";
  p_.gradconv = gbk;
  int nncp = 0;
  for (const auto& c : cps_)
    if (c.type == 1) ++nncp;
  if (func_ == 1 && nncp < static_cast<int>(l.size()))
    o << " Warning: Some (3,-3) may missing, try to search again with different parameters\n";
  return o.str();
}

std::string Topology::search_pairs() {
  const std::vector<int> l = search_list();
  const std::vector<double>& vdwr = table_bohr("element_vdwr");
  const int n = static_cast<int>(l.size());
  std::vector<Vec3> starts;
  if (w_.cell.dims > 0) {  // topology.f90:1103: own images too (jdx >= idx), shifts -1..1 along all three vectors
    long npair = 0;
    for (int idx = 0; idx < n; ++idx)
      for (int jdx = idx; jdx < n; ++jdx) {
        const int ia = l[U(idx)], ja = l[U(jdx)];
        if (isearch_ == 2 && ((inlist1_[U(ia)] && inlist1_[U(ja)]) || (inlist2_[U(ia)] && inlist2_[U(ja)]))) continue;
        ++npair;
        const Atom &A = w_.atoms[U(ia)], &B = w_.atoms[U(ja)];
        for (int ic = -1; ic <= 1; ++ic)
          for (int jc = -1; jc <= 1; ++jc)
            for (int kc = -1; kc <= 1; ++kc) {
              if (jdx == idx && ic == 0 && jc == 0 && kc == 0) continue;
              const Vec3 t = tvec_pbc(w_.cell, ic, jc, kc);
              const double ax = B.xyz_bohr[0] + t[0], ay = B.xyz_bohr[1] + t[1], az = B.xyz_bohr[2] + t[2];
              const double d = std::sqrt((ax - A.xyz_bohr[0]) * (ax - A.xyz_bohr[0]) + (ay - A.xyz_bohr[1]) * (ay - A.xyz_bohr[1]) +
                                         (az - A.xyz_bohr[2]) * (az - A.xyz_bohr[2]));
              if (d > p_.vdwsumcrit * (vdwr[U(A.Z)] + vdwr[U(B.Z)])) continue;
              starts.push_back({(A.xyz_bohr[0] + ax) / 2.0, (A.xyz_bohr[1] + ay) / 2.0, (A.xyz_bohr[2] + az) / 2.0});
            }
      }
    std::ostringstream o;
    o << " Note: Looping atoms in this mode considers image ones\n";
    o << " Number of atom pairs:" << I(npair, 8) << "\n";
    const size_t old = cps_.size();
    for (const auto& s : starts) findcp(s);
    if (cps_.size() != old) {
      sort_cps(old);
      o << new_cp_summary(old);
    }
    o << " Totally find" << I(static_cast<long>(cps_.size() - old), 6) << " new critical points\n";
    return o.str();
  }
  for (int idx = 0; idx < n; ++idx)
    for (int jdx = idx + 1; jdx < n; ++jdx) {
      const int ia = l[U(idx)], ja = l[U(jdx)];
      if (isearch_ == 2 && ((inlist1_[U(ia)] && inlist1_[U(ja)]) || (inlist2_[U(ia)] && inlist2_[U(ja)]))) continue;
      const Atom &A = w_.atoms[U(ia)], &B = w_.atoms[U(ja)];
      if (dist3(A.xyz_bohr, B.xyz_bohr) > p_.vdwsumcrit * (vdwr[U(A.Z)] + vdwr[U(B.Z)])) continue;
      starts.push_back({(A.xyz_bohr[0] + B.xyz_bohr[0]) / 2.0, (A.xyz_bohr[1] + B.xyz_bohr[1]) / 2.0,
                        (A.xyz_bohr[2] + B.xyz_bohr[2]) / 2.0});
    }
  std::ostringstream o;
  o << " Number of starting points:" << I(static_cast<long>(starts.size()), 8) << "\n";
  const size_t old = cps_.size();
  for (const auto& s : starts) findcp(s);
  if (cps_.size() != old) {
    sort_cps(old);
    o << new_cp_summary(old);
  }
  o << " Totally find" << I(static_cast<long>(cps_.size() - old), 6) << " new critical points\n";
  return o.str();
}

std::string Topology::search_triangles() {
  const std::vector<int> l = search_list();
  const std::vector<double>& vdwr = table_bohr("element_vdwr");
  const int n = static_cast<int>(l.size());
  auto R = [&](int ia) { return vdwr[U(w_.atoms[U(ia)].Z)]; };
  auto X = [&](int ia) { return w_.atoms[U(ia)].xyz_bohr; };
  const PbcFlags pf = pbc_flags(w_.cell);
  auto near = [&](int ia, int ja) {  // nearest_atmdistxyz: image of ja closest to ia (ja itself when isolated)
    return w_.cell.dims > 0 ? nearest_mirror(w_.cell, pf, X(ia), X(ja)) : X(ja);
  };
  std::vector<Vec3> starts;
  for (int idx = 0; idx < n; ++idx) {
    const int ia = l[U(idx)];
    for (int jdx = idx + 1; jdx < n; ++jdx) {
      const int ja = l[U(jdx)];
      const Vec3 Xj = near(ia, ja);
      if (dist3(X(ia), Xj) > p_.vdwsumcrit * (R(ia) + R(ja))) continue;
      for (int kdx = jdx + 1; kdx < n; ++kdx) {
        const int ka = l[U(kdx)];
        if (isearch_ == 2 && ((inlist1_[U(ia)] && inlist1_[U(ja)] && inlist1_[U(ka)]) ||
                              (inlist2_[U(ia)] && inlist2_[U(ja)] && inlist2_[U(ka)])))
          continue;
        const Vec3 Xk = near(ia, ka);
        const double dki = dist3(X(ia), Xk), dkj = dist3(Xk, Xj);
        if (dki > p_.vdwsumcrit * (R(ka) + R(ia)) || dkj > p_.vdwsumcrit * (R(ka) + R(ja))) continue;
        starts.push_back({(X(ia)[0] + Xj[0] + Xk[0]) / 3.0, (X(ia)[1] + Xj[1] + Xk[1]) / 3.0,
                          (X(ia)[2] + Xj[2] + Xk[2]) / 3.0});
      }
    }
  }
  std::ostringstream o;
  o << " Number of starting points:" << I(static_cast<long>(starts.size()), 8) << "\n";
  const size_t old = cps_.size();
  for (const auto& s : starts) findcp(s);
  if (cps_.size() != old) {
    sort_cps(old);
    o << new_cp_summary(old);
  }
  o << " Totally find" << I(static_cast<long>(cps_.size() - old), 6) << " new critical points\n";
  return o.str();
}

std::string Topology::search_pyramids() {
  const std::vector<int> l = search_list();
  const std::vector<double>& vdwr = table_bohr("element_vdwr");
  const int n = static_cast<int>(l.size());
  auto R = [&](int ia) { return vdwr[U(w_.atoms[U(ia)].Z)]; };
  auto X = [&](int ia) { return w_.atoms[U(ia)].xyz_bohr; };
  const double c = p_.vdwsumcrit;
  const PbcFlags pf = pbc_flags(w_.cell);
  auto near = [&](int ia, int ja) {  // nearest_atmdistxyz
    return w_.cell.dims > 0 ? nearest_mirror(w_.cell, pf, X(ia), X(ja)) : X(ja);
  };
  std::vector<Vec3> starts;
  for (int idx = 0; idx < n; ++idx) {
    const int ia = l[U(idx)];
    for (int jdx = idx + 1; jdx < n; ++jdx) {
      const int ja = l[U(jdx)];
      const Vec3 Xj = near(ia, ja);
      if (dist3(X(ia), Xj) > c * (R(ia) + R(ja))) continue;
      for (int kdx = jdx + 1; kdx < n; ++kdx) {
        const int ka = l[U(kdx)];
        const Vec3 Xk = near(ia, ka);
        const double dik = dist3(X(ia), Xk), dkj = dist3(Xj, Xk);
        if (dkj > c * (R(ka) + R(ja))) continue;
        for (int ldx = kdx + 1; ldx < n; ++ldx) {
          const int la = l[U(ldx)];
          if (isearch_ == 2 && ((inlist1_[U(ia)] && inlist1_[U(ja)] && inlist1_[U(ka)] && inlist1_[U(la)]) ||
                                (inlist2_[U(ia)] && inlist2_[U(ja)] && inlist2_[U(ka)] && inlist2_[U(la)])))
            continue;
          const Vec3 Xl = near(ia, la);
          const double dli = dist3(X(ia), Xl), dlk = dist3(Xl, Xk), dlj = dist3(Xl, Xj);
          if (dlk > c * (R(la) + R(ka)) || dli > c * (R(la) + R(ia)) || dlj > c * (R(la) + R(ja)) || dik > c * (R(ia) + R(ka)))
            continue;
          starts.push_back({(X(ia)[0] + Xj[0] + Xk[0] + Xl[0]) / 4.0, (X(ia)[1] + Xj[1] + Xk[1] + Xl[1]) / 4.0,
                            (X(ia)[2] + Xj[2] + Xk[2] + Xl[2]) / 4.0});
        }
      }
    }
  }
  std::ostringstream o;
  if (w_.cell.dims > 0) o << " Note: Looping atoms in this mode does not consider image ones\n";
  o << " Number of starting points:" << I(static_cast<long>(starts.size()), 8) << "\n";
  const size_t old = cps_.size();
  for (const auto& s : starts) findcp(s);
  if (cps_.size() != old) {
    sort_cps(old);
    o << new_cp_summary(old);
  }
  o << " Totally found" << I(static_cast<long>(cps_.size() - old), 6) << " new critical points\n";
  return o.str();
}

std::string Topology::search_sphere(const std::vector<int>& centers, unsigned long long seed) {
  rng_.seed(seed);
  std::uniform_real_distribution<double> U01(0.0, 1.0);
  const size_t old = cps_.size();
  const int ntmp = static_cast<int>(std::lround(8.0 / 4.189 * p_.numsearchpt));
  std::vector<Vec3> cens;
  if (centers.empty()) cens.push_back(p_.sphcen);
  for (int a : centers) {
    if (a < 1 || a > w_.natoms()) throw std::invalid_argument("topology: atom index out of range");
    cens.push_back(w_.atoms[U(a - 1)].xyz_bohr);
  }
  const double r = p_.sphrad;
  for (const Vec3& c : cens) {
    std::vector<double> x(U(ntmp)), y(U(ntmp)), z(U(ntmp));
    for (auto& v : x) v = U01(rng_);
    for (auto& v : y) v = U01(rng_);
    for (auto& v : z) v = U01(rng_);
    for (int i = 0; i < ntmp; ++i) {
      x[U(i)] = x[U(i)] * 2 * r + (c[0] - r);
      y[U(i)] = y[U(i)] * 2 * r + (c[1] - r);
      z[U(i)] = z[U(i)] * 2 * r + (c[2] - r);
    }
    x[0] = c[0];
    y[0] = c[1];
    z[0] = c[2];
    for (int i = 0; i < ntmp; ++i) {
      const Vec3 s{x[U(i)], y[U(i)], z[U(i)]};
      if (dist3(s, c) > r) continue;
      findcp(s);
    }
  }
  std::ostringstream o;
  if (cps_.size() != old) o << " \n" << new_cp_summary(old);
  o << " Totally find" << I(static_cast<long>(cps_.size() - old), 6) << " new critical points\n \n";
  return o.str();
}

// ------------------------------------------------------------------------------------------------ CP outputs
std::string Topology::poincare_hopf() const {
  int n[5] = {0, 0, 0, 0, 0};
  for (const auto& c : cps_)
    if (c.type >= 1 && c.type <= 4) ++n[c.type];
  const int ph = n[1] - n[2] + n[3] - n[4];
  std::ostringstream o;
  o << " The number of critical points of each type:\n";
  o << " (3,-3):" << I(n[1], 6) << ",   (3,-1):" << I(n[2], 6) << ",   (3,+1):" << I(n[3], 6) << ",   (3,+3):" << I(n[4], 6) << "\n";
  o << " Poincare-Hopf verification:" << I(n[1], 6) << "  -" << I(n[2], 6) << "  +" << I(n[3], 6) << "  -" << I(n[4], 6)
    << "  =" << I(ph, 6) << "\n";
  if (ph == (w_.cell.dims > 0 ? 0 : 1)) o << " Fine, Poincare-Hopf relationship is satisfied, all CPs may have been found\n";
  else o << " Warning: Poincare-Hopf relationship is not satisfied, some CPs may be missing\n";
  return o.str();
}

int Topology::ncp_atom(int icp) const {  // NCP2atmidx (0-based icp; returns 1-based atom or 0)
  for (int ia = 0; ia < w_.natoms(); ++ia)
    if (pdist(w_, cps_[U(icp)].r, w_.atoms[U(ia)].xyz_bohr) < 0.15 / kB2A) return ia + 1;  // nearest_dist
  return 0;
}

void Topology::bcp_atoms(int icp, int& iatm, int& jatm) const {  // BCP2atmidx
  iatm = jatm = 0;
  for (int ip = 0; ip < static_cast<int>(paths_.size()); ++ip) {
    int c1, c2, t;
    path_cp(ip, c1, c2, t);
    if (c1 == icp + 1 && t == 1) {
      if (iatm == 0) iatm = c2 > 0 ? ncp_atom(c2 - 1) : 0;
      else jatm = c2 > 0 ? ncp_atom(c2 - 1) : 0;
    }
    if (iatm != 0 && jatm != 0) break;
  }
}

namespace {
std::string cp_line14(const Vec3& r) { return F(r[0], 14, 8) + F(r[1], 14, 8) + F(r[2], 14, 8); }
}  // namespace

std::string Topology::summary() const {
  std::ostringstream o;
  if (!paths_.empty()) {
    o << " Summary of generated topology paths:\n";
    for (int i = 0; i < static_cast<int>(paths_.size()); ++i) {
      int c1, c2, t;
      path_cp(i, c1, c2, t);
      const std::string t1 = c1 == 0 ? "   Unknown  " : I(c1, 5) + " " + lab(cps_[U(c1 - 1)].type);
      const std::string t2 = c2 == 0 ? "  Unknown   " : I(c2, 5) + " " + lab(cps_[U(c2 - 1)].type);
      o << " Path" << I(i + 1, 5) << ",    CP:" << t1 << " --> CP:" << t2 << "   Length:" << F(path_length(i), 9, 5) << " Bohr\n";
    }
  } else {
    o << " No path has been generated\n";
  }
  o << " \n";
  if (!cps_.empty()) {
    o << " Summary of found CPs:\n";
    o << "  Index            XYZ Coordinate (Bohr)            Type\n";
    for (int i = 0; i < static_cast<int>(cps_.size()); ++i) {
      const int t = cps_[U(i)].type;
      o << I(i + 1, 6) << cp_line14(cps_[U(i)].r) << "   " << lab(t);
      if (func_ == 1 && t == 1) {
        const int ia = ncp_atom(i);
        if (ia == 0) o << "   Nucleus: Unknown";
        else o << "   Nucleus:" << I(ia, 5) << "(" << A2(w_.atoms[U(ia - 1)].symbol) << ")";
      } else if (func_ == 1 && t == 2) {
        int ia, ja;
        bcp_atoms(i, ia, ja);
        if (ia != 0 && ja != 0)
          o << I(ia, 5) << "(" << A2(w_.atoms[U(ia - 1)].symbol) << ") --" << I(ja, 5) << "(" << A2(w_.atoms[U(ja - 1)].symbol) << ")";
      }
      o << "\n";
    }
    o << poincare_hopf();
    if (!surfs_.empty()) o << " The number of generated interbasin surfaces:" << I(static_cast<long>(surfs_.size()), 8) << "\n";
  } else {
    o << " No CP has been found\n";
  }
  return o.str();
}

std::string Topology::cp_summary(bool angstrom) const {
  if (cps_.empty()) return " No CP has been found\n";
  std::ostringstream o;
  o << " Summary of found CPs:\n  Index         X               Y               Z         Type\n";
  const double s = angstrom ? kB2A : 1.0;
  for (int i = 0; i < static_cast<int>(cps_.size()); ++i)
    o << I(i + 1, 6) << F(cps_[U(i)].r[0] * s, 16, 9) << F(cps_[U(i)].r[1] * s, 16, 9) << F(cps_[U(i)].r[2] * s, 16, 9) << "   "
      << lab(cps_[U(i)].type) << "\n";
  return o.str();
}

std::string Topology::cps_txt() const {
  std::ostringstream o;
  o << I(static_cast<long>(cps_.size()), 6) << "\n";
  for (int i = 0; i < static_cast<int>(cps_.size()); ++i)
    o << I(i + 1, 6) << F(cps_[U(i)].r[0], 12, 6) << F(cps_[U(i)].r[1], 12, 6) << F(cps_[U(i)].r[2], 12, 6) << "   "
      << I(cps_[U(i)].type, 4) << "\n";
  return o.str();
}

std::string Topology::load_cps_txt(const std::string& text) {
  std::istringstream in(text);
  int n = 0;
  in >> n;
  std::vector<CriticalPoint> v;
  for (int i = 0; i < n; ++i) {
    int idx;
    CriticalPoint c;
    if (!(in >> idx >> c.r[0] >> c.r[1] >> c.r[2] >> c.type)) throw std::runtime_error("topology: bad CPs.txt");
    v.push_back(c);
  }
  cps_ = v;
  return " Done, CP information has been retrieved from the file\n";
}

std::string Topology::add_cp(const Vec3& r, int type) {
  cps_.push_back({r, type});
  return "";
}

std::string Topology::delete_cps(int mode, const std::vector<int>& list, double lo, double hi, double factor) {
  std::ostringstream o;
  if (cps_.empty()) return " There is no CP currently\n";
  if (!surfs_.empty()) {  // the original asks; deleting CPs discards the surfaces
    surfs_.clear();
    cp2surf_.clear();
  }
  if (mode == -1) {
    cps_.clear();
    return " Done, all CPs have been deleted\n";
  }
  std::vector<int> t(cps_.size());
  for (size_t i = 0; i < cps_.size(); ++i) t[i] = cps_[i].type;
  if (mode == 1) {
    for (int k : list)
      if (k >= 1 && k <= static_cast<int>(t.size())) t[U(k - 1)] = -1;
  } else if (mode == 2) {
    for (size_t i = 0; i < cps_.size(); ++i) {
      const double v = evaluate(w_, Func::Rho, std::span<const Vec3>(&cps_[i].r, 1), {})(0);
      if (v >= lo && v <= hi) t[i] = -1;
    }
  } else if (mode >= 3 && mode <= 6) {
    for (auto& x : t)
      if (x == mode - 2) x = -1;
  } else if (mode == 7) {
    const std::vector<double>& covr = table_bohr("element_covr");
    for (size_t i = 0; i < cps_.size(); ++i) {
      bool near = false;
      for (int a : list)
        if (dist3(cps_[i].r, w_.atoms[U(a - 1)].xyz_bohr) < covr[U(w_.atoms[U(a - 1)].Z)] * factor) {
          near = true;
          break;
        }
      if (!near) t[i] = -1;
    }
  } else {
    throw std::invalid_argument("topology: CP deletion mode must be -1..7");
  }
  const size_t old = cps_.size();
  std::vector<CriticalPoint> keep;
  for (size_t i = 0; i < cps_.size(); ++i)
    if (t[i] != -1) keep.push_back({cps_[i].r, t[i]});
  cps_ = keep;
  o << I(static_cast<long>(old - cps_.size()), 6) << " CPs were deleted, now there are" << I(static_cast<long>(cps_.size()), 6) << " CPs left\n";
  return o.str();
}

std::string Topology::cp_properties(int icp, std::string* file_text) const {
  PointReportOptions po;
  po.par = par_;
  po.iprintfunc = func_;
  std::ostringstream o;
  if (icp == 0 || icp == -1) {
    po.show_esp = icp == 0;
    std::ostringstream f;
    o << " Please wait...\n";
    for (int i = 0; i < static_cast<int>(cps_.size()); ++i) {
      o << " Outputting properties of CP" << I(i + 1, 6) << "  /" << I(static_cast<long>(cps_.size()), 6) << "\n";
      f << " ----------------   CP" << I(i + 1, 6) << ",     Type " << lab(cps_[U(i)].type) << "   ----------------\n";
      if (func_ == 1) {
        if (cps_[U(i)].type == 1) {
          const int ia = ncp_atom(i);
          if (ia == 0) f << " Corresponding nucleus:  Unknown\n";
          else f << " Corresponding nucleus:" << I(ia, 6) << "(" << A2(w_.atoms[U(ia - 1)].symbol) << ")\n";
        } else if (cps_[U(i)].type == 2) {
          int ia, ja;
          bcp_atoms(i, ia, ja);
          if (ia != 0 && ja != 0)
            f << " Connected atoms:" << I(ia, 6) << "(" << A2(w_.atoms[U(ia - 1)].symbol) << ")   --" << I(ja, 6) << "("
              << A2(w_.atoms[U(ja - 1)].symbol) << ")\n";
        }
      }
      const Vec3& r = cps_[U(i)].r;
      f << " Position (Bohr):    " << F(r[0], 18, 12) << F(r[1], 18, 12) << F(r[2], 18, 12) << "\n";
      f << " Position (Angstrom):" << F(r[0] * kB2A, 18, 12) << F(r[1] * kB2A, 18, 12) << F(r[2] * kB2A, 18, 12) << "\n";
      f << format_point_report(point_report(w_, r, po), po) << " \n";
    }
    o << " Done! The results have been outputted to CPprop.txt in current folder\n";
    o << " Note: Unless otherwise specified, all units are in a.u.\n";
    if (file_text) *file_text = f.str();
  } else if (icp > 0 && icp <= static_cast<int>(cps_.size())) {
    const Vec3& r = cps_[U(icp - 1)].r;
    o << " Note: Unless otherwise specified, all units are in a.u.\n";
    o << " Position (Bohr):    " << F(r[0], 18, 12) << F(r[1], 18, 12) << F(r[2], 18, 12) << "\n";
    o << " Position (Angstrom):" << F(r[0] * kB2A, 18, 12) << F(r[1] * kB2A, 18, 12) << F(r[2] * kB2A, 18, 12) << "\n";
    o << " CP type: " << lab(cps_[U(icp - 1)].type) << "\n";
    o << format_point_report(point_report(w_, r, po), po);
  } else {
    o << " Error: Invalid input\n";
  }
  return o.str();
}

// ------------------------------------------------------------------------------------------------ paths
void Topology::findpath(int icp, int kind) {
  const Func f = static_cast<Func>(func_);
  const FunctionDerivatives d = function_derivatives(w_, f, cps_[U(icp)].r, par_);
  Eigen::MatrixXd h = d.hess, vec;
  Eigen::VectorXd ev;
  detail::diagmat(h, vec, ev, 300, 1e-12);
  const double valueCP = d.value;
  int ip = 0;
  for (ip = 0; ip < 3; ++ip)
    if ((kind == 1 && ev[ip] > 0) || (kind == 2 && ev[ip] < 0)) break;
  if (ip == 3) ip = 2;  // the original loop leaves iposi = 4 (out of range); not expected for a valid CP type
  const double vn = std::sqrt(vec(0, ip) * vec(0, ip) + vec(1, ip) * vec(1, ip) + vec(2, ip) * vec(2, ip));
  const double step = p_.pathstepsize;
  for (int idir = 1; idir <= 2; ++idir) {
    std::vector<Vec3> pt;
    pt.push_back(cps_[U(icp)].r);
    Vec3 p2;
    for (int c = 0; c < 3; ++c)
      p2[U(c)] = idir == 1 ? pt[0][U(c)] + step * vec(c, ip) / vn : pt[0][U(c)] - step * vec(c, ip) / vn;
    if (w_.cell.dims > 0) p2 = move_to_cell(w_.cell, pbc_flags(w_.cell), p2);  // topology.f90:1956
    pt.push_back(p2);
    bool dup = false;
    for (const auto& q : paths_)
      if (dist3(q[0], pt[0]) < 0.01 && dist3(q[1], pt[1]) < 0.01) {
        dup = true;
        break;
      }
    if (dup) continue;
    double value = valueCP;
    for (int ipt = 2; ipt <= p_.maxpathpttry; ++ipt) {
      const Vec3 cur = pt[U(ipt - 1)];
      int reach = -1;
      for (int jc = 0; jc < static_cast<int>(cps_.size()); ++jc) {
        if (jc == icp) continue;
        if (pdist(w_, cur, cps_[U(jc)].r) < p_.discritpathfin) {  // nearest image for periodic systems
          reach = jc;
          break;
        }
      }
      if (reach >= 0) {
        std::vector<Vec3> path = pt;
        path.push_back(w_.cell.dims > 0 ? nearest_mirror(w_.cell, pbc_flags(w_.cell), cur, cps_[U(reach)].r) : cps_[U(reach)].r);
        paths_.push_back(path);
        break;
      }
      if (ipt == p_.maxpathpttry) break;
      const double valueold = value;
      double g[3];
      grad_at(cur, value, g);
      if (func_ == 1 && kind == 1 && value < valueold) break;
      double gn = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
      const double k1[3] = {g[0] / gn, g[1] / gn, g[2] / gn};
      const Vec3 mid{cur[0] + step / 2 * k1[0], cur[1] + step / 2 * k1[1], cur[2] + step / 2 * k1[2]};
      grad_at(mid, value, g);
      gn = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
      const double k2[3] = {g[0] / gn, g[1] / gn, g[2] / gn};
      Vec3 nxt;
      for (int c = 0; c < 3; ++c) nxt[U(c)] = kind == 1 ? cur[U(c)] + step * k2[c] : cur[U(c)] - step * k2[c];
      if (w_.cell.dims > 0 && !check_on_plane(w_.cell, nxt, 0.001))  // topology.f90:2024: wrap unless on a cell wall
        nxt = move_to_cell(w_.cell, pbc_flags(w_.cell), nxt);
      pt.push_back(nxt);
    }
  }
}

void Topology::path_cp(int ipath, int& icp1, int& icp2, int& type) const {
  const auto& p = paths_[U(ipath)];
  const double c2 = p_.discritpathfin * p_.discritpathfin;
  auto find = [&](const Vec3& r) {
    for (int i = 0; i < static_cast<int>(cps_.size()); ++i) {
      const Vec3 c = w_.cell.dims > 0 ? nearest_mirror(w_.cell, pbc_flags(w_.cell), r, cps_[U(i)].r) : cps_[U(i)].r;
      if ((r[0] - c[0]) * (r[0] - c[0]) + (r[1] - c[1]) * (r[1] - c[1]) + (r[2] - c[2]) * (r[2] - c[2]) < c2) return i + 1;
    }
    return 0;
  };
  icp1 = find(p.front());
  icp2 = find(p.back());
  type = 0;
  if (icp1 == 0 || icp2 == 0) return;
  const int t1 = cps_[U(icp1 - 1)].type, t2 = cps_[U(icp2 - 1)].type;
  if (t1 == 2 && t2 == 1) type = 1;
  else if (t1 == 3 && t2 == 4) type = 2;
  else if ((t1 == 2 && t2 == 3) || (t1 == 3 && t2 == 2)) type = 3;
}

void Topology::sort_paths() {  // sortpath; the second loop does not swap cp1/cp2, as in the original
  const int n = static_cast<int>(paths_.size());
  std::vector<int> cp1(U(n)), cp2(U(n));
  for (int i = 0; i < n; ++i) {
    int t;
    path_cp(i, cp1[U(i)], cp2[U(i)], t);
  }
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j)
      if (cp1[U(i)] > cp1[U(j)]) {
        std::swap(paths_[U(i)], paths_[U(j)]);
        std::swap(cp1[U(i)], cp1[U(j)]);
        std::swap(cp2[U(i)], cp2[U(j)]);
      }
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j)
      if (cp1[U(i)] == cp1[U(j)] && cp2[U(i)] > cp2[U(j)]) std::swap(paths_[U(i)], paths_[U(j)]);
}

double Topology::path_length(int ipath) const {
  double s = 0;
  const auto& p = paths_[U(ipath)];
  for (size_t k = 1; k < p.size(); ++k) s = s + pdist(w_, p[k], p[k - 1]);  // nearest_dist for periodic systems
  return s;
}

std::string Topology::generate_paths(int kind) {
  int nsrc = 0, ndst = 0;
  const int src = kind == 1 ? 2 : 3, dst = kind == 1 ? 1 : 4;
  for (const auto& c : cps_) {
    if (c.type == src) ++nsrc;
    if (c.type == dst) ++ndst;
  }
  std::ostringstream o;
  if (kind == 1) {
    if (nsrc == 0) return " Error: You must at least locate one (3,-1) CP before trying to generate topology paths!\n";
    if (ndst == 0) return " Error: You must locate (3,-3) CPs first before trying to generate topology paths!\n";
    o << " Number of (3,-1) CPs:" << I(nsrc, 6) << "    Generating topology paths...\n";
  } else {
    if (nsrc == 0) return " Error: You must at least locate one (3,+1) CP before trying to generate topology paths!\n";
    if (ndst == 0) return " Error: You must at least locate one (3,+3) CP before trying to generate topology paths!\n";
    o << " Number of (3,+1) CPs:" << I(nsrc, 6) << "    Generating topology paths...\n";
  }
  const size_t old = paths_.size();
  for (int i = 0; i < static_cast<int>(cps_.size()); ++i)
    if (cps_[U(i)].type == src) findpath(i, kind);
  sort_paths();
  o << " Totally found" << I(static_cast<long>(paths_.size() - old), 6) << " new paths\n";
  return o.str();
}

std::string Topology::path_summary() const {
  if (paths_.empty()) return " No path has been generated\n";
  std::ostringstream o;
  for (int i = 0; i < static_cast<int>(paths_.size()); ++i) {
    int c1, c2, t;
    path_cp(i, c1, c2, t);
    const std::string t1 = c1 == 0 ? "   Unknown  " : I(c1, 5) + " " + lab(cps_[U(c1 - 1)].type);
    const std::string t2 = c2 == 0 ? "  Unknown   " : I(c2, 5) + " " + lab(cps_[U(c2 - 1)].type);
    o << " #" << I(i + 1, 5) << "     CP:" << t1 << " ---> CP:" << t2 << "   Length:" << F(path_length(i), 9, 5) << "\n";
  }
  return o.str();
}

std::string Topology::path_detail(int ipath) const {
  if (ipath < 1 || ipath > static_cast<int>(paths_.size())) return " Error: Invalid path index!\n";
  const auto& p = paths_[U(ipath - 1)];
  std::ostringstream o;
  o << " Path:" << I(ipath, 6) << "   Length:" << F(path_length(ipath - 1), 10, 5) << " Bohr   Total points:" << I(static_cast<long>(p.size()), 5) << "\n";
  o << " From" << F(p.front()[0], 18, 12) << F(p.front()[1], 18, 12) << F(p.front()[2], 18, 12) << "\n to  " << F(p.back()[0], 18, 12)
    << F(p.back()[1], 18, 12) << F(p.back()[2], 18, 12) << "\n";
  o << " The X/Y/Z coordinate (Bohr) and length of points in the path:\n";
  double cur = 0;
  for (size_t k = 0; k < p.size(); ++k) {
    if (k > 0) cur = cur + pdist(w_, p[k], p[k - 1]);
    o << I(static_cast<long>(k + 1), 6) << F(p[k][0], 16, 10) << F(p[k][1], 16, 10) << F(p[k][2], 16, 10) << F(cur, 10, 5) << "\n";
  }
  return o.str();
}

std::string Topology::delete_paths(const std::vector<int>& list) {
  const size_t old = paths_.size();
  if (!list.empty() && list[0] == 0) {
    paths_.clear();
  } else {
    std::vector<int> l = list;
    for (size_t k = 0; k < l.size(); ++k) {
      const int idx = l[k];
      if (idx < 1 || idx > static_cast<int>(paths_.size())) continue;
      paths_.erase(paths_.begin() + (idx - 1));
      for (size_t m = k + 1; m < l.size(); ++m)
        if (l[m] > idx) l[m] -= 1;
    }
  }
  return I(static_cast<long>(old - paths_.size()), 6) + " paths were deleted, now there are" + I(static_cast<long>(paths_.size()), 6) +
         " paths left\n";
}

std::string Topology::paths_txt() const {
  std::ostringstream o;
  o << I(static_cast<long>(paths_.size()), 10) << "\n";
  for (int i = 0; i < static_cast<int>(paths_.size()); ++i) {
    o << "\nPath index:" << I(i + 1, 10) << "\n" << I(static_cast<long>(paths_[U(i)].size()), 10) << "\n";
    for (const auto& q : paths_[U(i)])
      o << detail::fmt_E(q[0], 20, 12) << detail::fmt_E(q[1], 20, 12) << detail::fmt_E(q[2], 20, 12) << "\n";
  }
  return o.str();
}

std::string Topology::load_paths_txt(const std::string& text) {
  std::istringstream in(text);
  std::string line;
  int n = 0;
  if (!std::getline(in, line)) throw std::runtime_error("topology: bad paths.txt");
  n = std::stoi(line);
  std::vector<std::vector<Vec3>> v;
  for (int i = 0; i < n; ++i) {
    std::getline(in, line);
    std::getline(in, line);
    int np = 0;
    in >> np;
    std::vector<Vec3> p(U(np));
    for (auto& q : p) {
      std::string a, b, c;
      in >> a >> b >> c;
      auto rd = [](std::string s) {
        for (auto& ch : s)
          if (ch == 'D' || ch == 'd') ch = 'E';
        return std::stod(s);
      };
      q = {rd(a), rd(b), rd(c)};
    }
    std::getline(in, line);
    v.push_back(p);
  }
  paths_ = v;
  return " Done, path information has been recovered from the file\n";
}

std::string Topology::retain_paths(const std::vector<int>& frag1, const std::vector<int>& frag2, bool delete_bcps) {
  std::vector<int> delcp, delpath;
  for (int icp = 0; icp < static_cast<int>(cps_.size()); ++icp) {
    if (cps_[U(icp)].type != 2) continue;
    int found = 0, ip1 = -1, ip2 = -1, ia1 = 0, ia2 = 0;
    for (int ip = 0; ip < static_cast<int>(paths_.size()); ++ip) {
      int c1, c2, t;
      path_cp(ip, c1, c2, t);
      if (c1 == icp + 1) {
        ++found;
        if (found == 1) {
          ip1 = ip;
          ia1 = c2 > 0 ? ncp_atom(c2 - 1) : 0;
        } else {
          ip2 = ip;
          ia2 = c2 > 0 ? ncp_atom(c2 - 1) : 0;
          break;
        }
      }
    }
    auto in = [](const std::vector<int>& f, int a) {
      for (int x : f)
        if (x == a) return true;
      return false;
    };
    if ((in(frag1, ia1) && in(frag2, ia2)) || (in(frag1, ia2) && in(frag2, ia1))) continue;
    delcp.push_back(icp);
    if (found == 1 || found == 2) delpath.push_back(ip1);
    if (found == 2) delpath.push_back(ip2);
  }
  for (size_t k = 0; k < delpath.size(); ++k) {
    const int ip = delpath[k];
    paths_.erase(paths_.begin() + ip);
    for (size_t m = k + 1; m < delpath.size(); ++m)
      if (delpath[m] > ip) delpath[m] -= 1;
  }
  std::ostringstream o;
  o << " Please wait...\n" << I(static_cast<long>(delpath.size()), 6) << " bond paths have been deleted, also delete corresponding BCPs? (y/n)\n";
  if (delete_bcps) {
    for (size_t k = 0; k < delcp.size(); ++k) {
      const int c = delcp[k];
      cps_.erase(cps_.begin() + c);
      for (size_t m = k + 1; m < delcp.size(); ++m)
        if (delcp[m] > c) delcp[m] -= 1;
    }
    o << I(static_cast<long>(delcp.size()), 6) << " BCPs have been deleted\n";
  }
  return o.str();
}

std::string Topology::bpcp_txt(std::string* file_text) const {
  std::ostringstream f, o;
  if (func_ != 1)
    o << " \n Warning: This function is only meaningful when topology analysis was performed for electron density. The "
         "current data exported may be fully meaningless!\n";
  if (w_.cell.dims > 0) o << " \n Warning: This function is not fully compatible with PBC cases\n";  // topology.f90:2807
  std::vector<int> cp2atm(cps_.size(), 0);
  f << " -----------------------------------\n ----- Information of all CPs  -----\n -----------------------------------\n";
  f << "  Index            XYZ Coordinate (Bohr)            Type\n";
  for (int i = 0; i < static_cast<int>(cps_.size()); ++i) {
    const int t = cps_[U(i)].type;
    f << I(i + 1, 6) << cp_line14(cps_[U(i)].r) << "   " << lab(t);
    if (func_ == 1 && t == 1) {
      const int ia = ncp_atom(i);
      cp2atm[U(i)] = ia;
      if (ia == 0) f << "   Nucleus: Unknown";
      else f << "   Nucleus:" << I(ia, 5) << "(" << A2(w_.atoms[U(ia - 1)].symbol) << ")";
    } else if (func_ == 1 && t == 2) {
      int ia, ja;
      bcp_atoms(i, ia, ja);
      if (ia != 0 && ja != 0)
        f << I(ia, 5) << "(" << A2(w_.atoms[U(ia - 1)].symbol) << ") --" << I(ja, 5) << "(" << A2(w_.atoms[U(ja - 1)].symbol) << ")";
    }
    f << "\n";
  }
  f << " \n \n -------------------------------------\n ----- Information of bond paths -----\n -------------------------------------\n";
  int nbcp = 0;
  for (int icp = 0; icp < static_cast<int>(cps_.size()); ++icp) {
    if (cps_[U(icp)].type != 2) continue;
    ++nbcp;
    f << "\n ***** Information of bond path corresponding to CP" << I(icp + 1, 5) << " (BCP" << I(nbcp, 5) << "):\n";
    int ip = -1, jp = -1, kp;
    const int np = static_cast<int>(paths_.size());
    for (kp = 0; kp < np; ++kp) {
      int c1, c2, t;
      path_cp(kp, c1, c2, t);
      if (t == 1 && (c1 == icp + 1 || c2 == icp + 1)) {
        if (ip < 0) ip = kp;
        else {
          jp = kp;
          break;
        }
      }
    }
    if (kp == np) {
      // The original writes this line with format (i5,a) given a string first, which aborts the program there
      f << " Warning: Unable to find two paths emitted from CP" << I(icp + 1, 5) << ", this BCP is ignored\n";
      continue;
    }
    f << " Indices of the two paths constituting the bond path:" << I(ip + 1, 6) << I(jp + 1, 6) << "\n";
    int nouse, c1, c2, t;
    path_cp(ip, nouse, c1, t);
    path_cp(kp, nouse, c2, t);
    auto atm = [&](int c) { return c > 0 ? cp2atm[U(c - 1)] : 0; };
    if (atm(c1) == 0) f << " Starting from (3,-3) CP  " << I(c1, 5) << ", corresponding to NNA\n";
    else f << " Starting from (3,-3) CP  " << I(c1, 5) << ", corresponding to atom" << I(atm(c1), 5) << "\n";
    f << " Passing through (3,-1) CP" << I(icp + 1, 5) << "\n";
    if (atm(c2) == 0) f << " Ending at (3,-3) CP      " << I(c2, 5) << ", corresponding to NNA\n";
    else f << " Ending at (3,-3) CP      " << I(c2, 5) << ", corresponding to atom" << I(atm(c2), 5) << "\n";
    f << " Points on the bond path:\n  Index              X/Y/Z Coordinate (Bohr)              Dist.\n";
    const auto& P = paths_[U(ip)];
    const auto& Q = paths_[U(jp)];
    int k = 0;
    double d = 0;
    for (int q = static_cast<int>(P.size()) - 1; q >= 0; --q) {
      ++k;
      if (q != static_cast<int>(P.size()) - 1) d = d + dist3(P[U(q)], P[U(q + 1)]);
      f << I(k, 6) << F(P[U(q)][0], 16, 10) << F(P[U(q)][1], 16, 10) << F(P[U(q)][2], 16, 10) << F(d, 10, 5) << "\n";
    }
    const int ib = k;
    for (size_t q = 1; q < Q.size(); ++q) {
      ++k;
      d = d + dist3(Q[q], Q[q - 1]);
      f << I(k, 6) << F(Q[q][0], 16, 10) << F(Q[q][1], 16, 10) << F(Q[q][2], 16, 10) << F(d, 10, 5) << "\n";
    }
    f << " Note: Point" << I(ib, 5) << " corresponds to BCP\n";
  }
  o << " Done! All critical points and bond paths have been exported to bpcp.txt in current folder\n";
  if (file_text) *file_text = f.str();
  return o.str();
}

// ------------------------------------------------------------------------------------------------ surfaces (10)
void Topology::gen_surface(int icp, std::vector<std::vector<Vec3>>& surf) const {
  const FunctionDerivatives d = function_derivatives(w_, static_cast<Func>(func_), cps_[U(icp)].r, par_);
  Eigen::MatrixXd h = d.hess, vec;
  Eigen::VectorXd ev;
  detail::diagmat(h, vec, ev, 300, 1e-12);
  double b1[3] = {0, 0, 0}, b2[3] = {0, 0, 0};
  int itmp = 0;
  for (int i = 0; i < 3; ++i) {
    if (ev[i] >= 0) continue;
    const double rn = std::sqrt(vec(0, i) * vec(0, i) + vec(1, i) * vec(1, i) + vec(2, i) * vec(2, i));
    double* b = itmp == 0 ? b1 : b2;
    for (int c = 0; c < 3; ++c) b[c] = vec(c, i) / rn;
    if (itmp == 0) itmp = 1;
  }
  const double init = p_.surfpathstpsiz / 4.0, step = p_.surfpathstpsiz;
  const double angstp = 360.0 / p_.nsurfpathpercp;
  surf.assign(U(p_.nsurfpathpercp), {});
  const Vec3& c0 = cps_[U(icp)].r;
  for (int i = 1; i <= p_.nsurfpathpercp; ++i) {
    const double ang = (i - 1) * angstp / 180.0 * kPi;
    Vec3 q;
    for (int c = 0; c < 3; ++c) q[U(c)] = init * (std::sin(ang) * b1[c] + std::cos(ang) * b2[c]) + c0[U(c)];
    surf[U(i - 1)].push_back(q);
  }
  for (auto& path : surf)
    for (int ipt = 2; ipt <= p_.nsurfpt; ++ipt) {
      const Vec3 cur = path.back();
      double v, g[3];
      grad_at(cur, v, g);
      double gn = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
      const double k1[3] = {g[0] / gn, g[1] / gn, g[2] / gn};
      grad_at({cur[0] + step / 2 * k1[0], cur[1] + step / 2 * k1[1], cur[2] + step / 2 * k1[2]}, v, g);
      gn = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
      path.push_back({cur[0] - step * (g[0] / gn), cur[1] - step * (g[1] / gn), cur[2] - step * (g[2] / gn)});
    }
}

std::string Topology::surfaces(int icp) {
  int nbcp = 0;
  for (const auto& c : cps_)
    if (c.type == 2) ++nbcp;
  if (nbcp == 0) return " Error: You have to find at least one (3,-1) critical point\n";
  cp2surf_.resize(cps_.size(), 0);
  std::ostringstream o;
  const int n = static_cast<int>(cps_.size());
  if (icp == 0) {
    if (!surfs_.empty()) {
      surfs_.clear();
      std::fill(cp2surf_.begin(), cp2surf_.end(), 0);
      return "";
    }
    o << I(nbcp, 8) << " surfaces will be generated, please wait...\n";
    for (int i = 0; i < n; ++i)
      if (cps_[U(i)].type == 2) {
        surfs_.emplace_back();
        cp2surf_[U(i)] = static_cast<int>(surfs_.size());
        gen_surface(i, surfs_.back());
        o << " Finished the surface generation from (3,-1) with index of" << I(i + 1, 6) << "\n";
      }
    return o.str();
  }
  const int k = std::abs(icp);
  if (k > n) return " Error: This CP is nonexisted\n";
  if (cps_[U(k - 1)].type != 2) return " This CP is not (3,-1), input again\n";
  if (icp > 0) {
    if (cp2surf_[U(k - 1)] != 0) return " The interbasin surface has already been generated\n";
    surfs_.emplace_back();
    gen_surface(k - 1, surfs_.back());
    cp2surf_[U(k - 1)] = static_cast<int>(surfs_.size());
    return " Please wait...\n Done!\n";
  }
  const int del = cp2surf_[U(k - 1)];
  if (del == 0) return " Surface has not been generated from this CP\n";
  surfs_.erase(surfs_.begin() + (del - 1));
  cp2surf_[U(k - 1)] = 0;
  for (auto& s : cp2surf_)
    if (s > del) --s;
  return "";
}

std::string Topology::surpath_txt(int icp, std::string* file_text) const {
  if (icp > static_cast<int>(cps_.size()) || icp <= 0) return " Error: The index of the surface is nonexistent\n";
  const int s = icp - 1 < static_cast<int>(cp2surf_.size()) ? cp2surf_[U(icp - 1)] : 0;
  if (s == 0) return " Error: This CP is not (3,-1), input again\n";
  std::ostringstream f;
  const auto& surf = surfs_[U(s - 1)];
  for (size_t ip = 0; ip < surf.size(); ++ip) {
    f << " Path" << I(static_cast<long>(ip + 1), 8) << "\n";
    for (size_t k = 0; k < surf[ip].size(); ++k)
      f << I(static_cast<long>(k + 1), 6) << F(surf[ip][k][0], 14, 8) << F(surf[ip][k][1], 14, 8) << F(surf[ip][k][2], 14, 8) << "\n";
  }
  if (file_text) *file_text = f.str();
  return "The coordinates of the paths of the surface have been exported to surpath.txt in current folder\n";
}

// ------------------------------------------------------------------------------------------------ 20 / 21 / -9
std::string Topology::shannon_aromaticity(const std::vector<int>& idx) const {
  if (func_ != 1) throw std::invalid_argument("topology: Shannon aromaticity needs function 1");
  std::vector<double> rho;
  for (int c : idx) {
    if (c < 1 || c > static_cast<int>(cps_.size())) throw std::invalid_argument("topology: CP index out of range");
    rho.push_back(evaluate(w_, Func::Rho, std::span<const Vec3>(&cps_[U(c - 1)].r, 1), {})(0));
  }
  double tot = 0;
  for (double r : rho) tot = tot + r;
  std::ostringstream o;
  o << " \n";
  double shant = 0;
  for (size_t k = 0; k < idx.size(); ++k) {
    const double s = -rho[k] / tot * std::log(rho[k] / tot);
    o << " Electron density at CP" << I(idx[k], 3) << ":" << F(rho[k], 15, 10) << "  Local entropy:" << F(s, 15, 10) << "\n";
    shant = shant + s;
  }
  const double smax = std::log(static_cast<double>(idx.size()));
  o << " Total electron density:" << F(tot, 15, 10) << "\n Total Shannon entropy:" << F(shant, 15, 10)
    << "\n Expected maximum Shannon entropy:" << F(smax, 15, 10) << "\n \n Shannon aromaticity index:" << F(smax - shant, 16, 10) << "\n";
  return o.str();
}

std::string Topology::curvature(int icp, const Vec3& point, const Vec3& dir, const std::vector<int>& plane_atoms) const {
  if (func_ != 1) throw std::invalid_argument("topology: option 21 needs function 1");
  const Vec3 r = icp > 0 ? cps_.at(U(icp - 1)).r : point;
  double xn = dir[0], yn = dir[1], zn = dir[2];
  if (!plane_atoms.empty()) {  // ptsfitplane (util.f90:568): normal = left singular vector of the smallest singular value
    const int m = static_cast<int>(plane_atoms.size());
    double cx = 0, cy = 0, cz = 0;
    for (int a : plane_atoms) cx = cx + w_.atoms.at(U(a - 1)).xyz_bohr[0];
    for (int a : plane_atoms) cy = cy + w_.atoms.at(U(a - 1)).xyz_bohr[1];
    for (int a : plane_atoms) cz = cz + w_.atoms.at(U(a - 1)).xyz_bohr[2];
    cx /= m;
    cy /= m;
    cz /= m;
    std::vector<double> A(U(3 * m));
    for (int k = 0; k < m; ++k) {
      const Vec3& p = w_.atoms[U(plane_atoms[U(k)] - 1)].xyz_bohr;
      A[U(3 * k)] = p[0] - cx;
      A[U(3 * k + 1)] = p[1] - cy;
      A[U(3 * k + 2)] = p[2] - cz;
    }
    double s[3], u[9], superb[3];
    std::vector<double> vt(U(m * m));
    LAPACKE_dgesvd(102, 'A', 'A', 3, m, A.data(), 3, s, u, 3, vt.data(), m, superb);
    int il = 0;
    for (int k = 1; k < std::min(3, m); ++k)
      if (s[k] < s[il]) il = k;
    if (m < 3) il = m;  // fewer singular values than 3: the original minloc on an undefined tail; not meaningful
    xn = u[3 * il];
    yn = u[3 * il + 1];
    zn = u[3 * il + 2];
  }
  const double fn = std::sqrt(xn * xn + yn * yn + zn * zn);
  xn /= fn;
  yn /= fn;
  zn /= fn;
  std::ostringstream o;
  const FunctionDerivatives d = function_derivatives(w_, Func::Rho, r, par_);
  const double g = xn * d.grad[0] + yn * d.grad[1] + zn * d.grad[2];
  const auto& H = d.hess;
  const double c = xn * xn * H(0, 0) + xn * yn * H(0, 1) + xn * zn * H(0, 2) + yn * xn * H(1, 0) + yn * yn * H(1, 1) +
                   yn * zn * H(1, 2) + zn * xn * H(2, 0) + zn * yn * H(2, 1) + zn * zn * H(2, 2);
  o << " X,Y,Z of unit direction vector is" << F(xn, 14, 8) << F(yn, 14, 8) << F(zn, 14, 8) << "\n";
  o << " Electron density is          " << F(d.value, 30, 10) << " a.u.\n";
  o << " Electron density gradient is " << F(g, 30, 10) << " a.u.\n";
  o << " Electron density curvature is" << F(c, 30, 10) << " a.u.\n \n";
  o << " BTW: The X,Y,Z coordinates (row) of current point, the points below and above 1 Angstrom of the plane from "
       "current point, respectively (in Angstrom)\n";
  o << F(r[0] * kB2A, 16, 10) << F(r[1] * kB2A, 16, 10) << F(r[2] * kB2A, 16, 10) << "\n";
  o << F((r[0] - xn / kB2A) * kB2A, 16, 10) << F((r[1] - yn / kB2A) * kB2A, 16, 10) << F((r[2] - zn / kB2A) * kB2A, 16, 10) << "\n";
  o << F((r[0] + xn / kB2A) * kB2A, 16, 10) << F((r[1] + yn / kB2A) * kB2A, 16, 10) << F((r[2] + zn / kB2A) * kB2A, 16, 10) << "\n \n";
  return o.str();
}

std::string Topology::measure(const std::string& spec) const {
  std::vector<std::string> t;
  std::string cur;
  for (char ch : spec) {
    if (ch == ',' || ch == ' ') {
      if (!cur.empty()) t.push_back(cur);
      cur.clear();
    } else {
      cur += ch;
    }
  }
  if (!cur.empty()) t.push_back(cur);
  if (t.size() < 2 || t.size() > 4) return " Input error\n";
  std::vector<Vec3> p;
  for (const auto& s : t) {
    const int k = std::stoi(s.substr(1));
    if (s[0] == 'a') p.push_back(w_.atoms.at(U(k - 1)).xyz_bohr);
    else if (s[0] == 'c') p.push_back(cps_.at(U(k - 1)).r);
    else return " Input error\n";
  }
  std::ostringstream o;
  if (p.size() == 2) {
    const double d = dist3(p[0], p[1]);
    o << " The distance is" << F(d, 12, 6) << " Bohr (" << F(d * kB2A, 12, 6) << " Angstrom)\n";
  } else if (p.size() == 3) {  // xyz2angle
    const double v1[3] = {p[0][0] - p[1][0], p[0][1] - p[1][1], p[0][2] - p[1][2]};
    const double v2[3] = {p[2][0] - p[1][0], p[2][1] - p[1][1], p[2][2] - p[1][2]};
    const double dot = v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2];
    const double n1 = std::sqrt(v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2]), n2 = std::sqrt(v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2]);
    double c = dot / (n1 * n2);
    c = std::max(-1.0, std::min(1.0, c));
    o << " The angle is" << F(std::acos(c) / kPi * 180, 12, 6) << " degree\n";
  } else {  // xyz2dih_sign
    auto cross = [](const double a[3], const double b[3], double c[3]) {
      c[0] = a[1] * b[2] - a[2] * b[1];
      c[1] = a[2] * b[0] - a[0] * b[2];
      c[2] = a[0] * b[1] - a[1] * b[0];
    };
    const double v12[3] = {p[1][0] - p[0][0], p[1][1] - p[0][1], p[1][2] - p[0][2]};
    const double v23[3] = {p[2][0] - p[1][0], p[2][1] - p[1][1], p[2][2] - p[1][2]};
    const double v34[3] = {p[3][0] - p[2][0], p[3][1] - p[2][1], p[3][2] - p[2][2]};
    double p1[3], p2[3], tt[3];
    cross(v12, v23, p1);
    cross(v23, v34, p2);
    double c = (p1[0] * p2[0] + p1[1] * p2[1] + p1[2] * p2[2]) /
               (std::sqrt(p1[0] * p1[0] + p1[1] * p1[1] + p1[2] * p1[2]) * std::sqrt(p2[0] * p2[0] + p2[1] * p2[1] + p2[2] * p2[2]));
    c = std::max(-1.0, std::min(1.0, c));
    double dih = std::acos(c) / kPi * 180;
    cross(p1, p2, tt);
    if (tt[0] * v23[0] + tt[1] * v23[1] + tt[2] * v23[2] < 0) dih = -dih;
    o << " The dihedral angle is" << F(dih, 12, 6) << " degree\n";
  }
  return o.str();
}

}  // namespace openmtf
