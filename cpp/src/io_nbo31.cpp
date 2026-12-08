// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// NBO plot files (fileIO.f90:2567 read31): the basis of a .31 file and the orbitals of one of .32-.40 (PNAO, NAO,
// PNHO, NHO, PNBO, NBO, PNLMO, NLMO, MO). Only the GTF layer is built, as the original discards the basis functions.
#include <algorithm>
#include <cmath>
#include <string>

#include "basis_tools.hpp"
#include "fortran_io.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/io.hpp"

namespace openmtf {
using detail::LineReader;

namespace {

int bastype2func(int t) {
  switch (t) {
    case 1: return 1;
    case 101: return 2; case 102: return 3; case 103: return 4;
    case 201: return 5; case 202: return 8; case 203: return 9; case 204: return 6; case 205: return 10; case 206: return 7;
    case 301: return 11; case 302: return 14; case 303: return 15; case 304: return 17; case 305: return 20;
    case 306: return 18; case 307: return 12; case 308: return 16; case 309: return 19; case 310: return 13;
    case 401: return 35; case 402: return 34; case 403: return 33; case 404: return 32; case 405: return 31;
    case 406: return 30; case 407: return 29; case 408: return 28; case 409: return 27; case 410: return 26;
    case 411: return 25; case 412: return 24; case 413: return 23; case 414: return 22; case 415: return 21;
    default: return 0;
  }
}

/// read(10,"(1x,5f15.9)",iostat=ierror) v(1:n): false on a non-numeric field or the end of file
bool read_5f15(LineReader& r, int n, std::vector<double>& v) {
  v.assign(static_cast<size_t>(n), 0.0);
  int k = 0;
  while (k < n) {
    if (r.eof()) return false;
    const std::string& l = r.next();
    for (int j = 0; j < 5 && k < n; ++j, ++k) {
      double x = 0;
      if (!detail::parse_fortran_real(detail::field(l, static_cast<size_t>(1 + 15 * j), 15), x)) return false;
      v[static_cast<size_t>(k)] = x;
    }
  }
  return true;
}

}  // namespace

Wavefunction read_nbo_plot(const std::string& path31, const std::string& path3x) {
  const std::string suf = path3x.size() >= 2 ? path3x.substr(path3x.size() - 2) : "";
  // ---- .31: atoms and shells
  LineReader r(path31);
  r.next();
  r.next();
  r.next();
  auto hdr = detail::read_list_reals(r, 3, "ncenter,nshell,nprimshell");
  const int nat = static_cast<int>(hdr[0]), nshell = static_cast<int>(hdr[1]), nprim = static_cast<int>(hdr[2]);
  Wavefunction w;
  w.source_path = path3x;
  w.format = "nbo";
  r.next();
  constexpr double b2a = kBohrToAngstrom;
  for (int i = 0; i < nat; ++i) {
    const std::string& l = r.next("atom");
    auto t = detail::tokens(l);
    long z = 0;
    double x[3];
    if (t.size() < 4 || !detail::parse_fortran_int(t[0], z) || !detail::parse_fortran_real(t[1], x[0]) || !detail::parse_fortran_real(t[2], x[1]) ||
        !detail::parse_fortran_real(t[3], x[2]))
      throw ParseError(path31, r.line_no(), "Error: Coordinate of atom " + std::to_string(i + 1) + " cannot be normally loaded!");
    Atom a;
    a.Z = static_cast<int>(z);
    a.nuclear_charge = static_cast<double>(z);  // .31 does not record charge and index separately
    a.symbol = std::string(element_symbol(a.Z));
    a.xyz_bohr = {x[0] / b2a, x[1] / b2a, x[2] / b2a};
    w.atoms.push_back(a);
  }
  r.next();
  std::vector<int> shellcon(static_cast<size_t>(nshell)), shell2atom(static_cast<size_t>(nshell)), shellnumbas(static_cast<size_t>(nshell)),
      shell2prm(static_cast<size_t>(nshell));
  std::vector<int> bt;
  int bastype_p[3] = {101, 102, 103};
  for (int i = 0; i < nshell; ++i) {
    auto v = detail::read_list_reals(r, 4, "shell");
    shell2atom[static_cast<size_t>(i)] = static_cast<int>(v[0]);
    shellnumbas[static_cast<size_t>(i)] = static_cast<int>(v[1]);
    shell2prm[static_cast<size_t>(i)] = static_cast<int>(v[2]);
    shellcon[static_cast<size_t>(i)] = static_cast<int>(v[3]);
    auto b = detail::read_list_reals(r, static_cast<size_t>(v[1]), "basis labels");
    for (double x : b) bt.push_back(static_cast<int>(x));
    if (v[1] == 3)
      for (int k = 0; k < 3; ++k) bastype_p[k] = static_cast<int>(b[static_cast<size_t>(k)]);
  }
  const bool sph = std::any_of(bt.begin(), bt.end(), [](int t) { return t == 251 || t == 351 || t == 451; });
  if (std::any_of(bt.begin(), bt.end(), [](int t) { return t == 451; }))
    throw Unsupported(
        "Error: Multiwfn does not support spherical harmonic Gaussian functions with g or higher angular moment in NBO plot files. If you used Gaussian "
        "to generate them, you should add \"6d 10f\" keywords and regenerate these files");
  r.next();
  const auto pexp = detail::read_list_reals(r, static_cast<size_t>(nprim), "exponents");
  r.next();
  const auto cs = detail::read_list_reals(r, static_cast<size_t>(nprim), "CS");
  r.next();
  const auto cp = detail::read_list_reals(r, static_cast<size_t>(nprim), "CP");
  r.next();
  const auto cd = detail::read_list_reals(r, static_cast<size_t>(nprim), "CD");
  r.next();
  const auto cf = detail::read_list_reals(r, static_cast<size_t>(nprim), "CF");
  std::vector<double> cg(static_cast<size_t>(nprim), 0.0);
  if (!r.eof()) {
    r.next();  // read(10,"(a)") chartemp; backspace; read(10,*) cg — the label line itself is read again
    r.back();
    std::vector<double> t;
    try {
      r.next();
      t = detail::read_list_reals(r, static_cast<size_t>(nprim), "CG");
      cg = t;
    } catch (const std::exception&) {
    }
  }
  int nbasis = 0;
  for (int x : shellnumbas) nbasis += x;

  // ---- .3x: orbitals (and occupations of .37/.39)
  LineReader q(path3x);
  q.next();
  q.next();
  q.next();
  const std::string chartemp = q.next();
  const bool occ_file = suf == "37" || suf == "39";
  Eigen::MatrixXd C;  // nbasis x nmo
  int nmo = 0;
  std::vector<double> occ;
  std::vector<Spin> spin;
  const std::string head11 = chartemp.substr(0, std::min<size_t>(11, chartemp.size()));
  if (head11 == " ALPHA SPIN" || head11 == " alpha spin") {
    nmo = 2 * nbasis;
    C = Eigen::MatrixXd::Zero(nbasis, nmo);
    occ.assign(static_cast<size_t>(nmo), 0.0);
    spin.assign(static_cast<size_t>(nmo), Spin::Alpha);
    for (int i = nbasis; i < nmo; ++i) spin[static_cast<size_t>(i)] = Spin::Beta;
    int nload = 0;
    std::vector<double> v;
    for (int i = 0; i < nbasis; ++i) {
      if (!read_5f15(q, nbasis, v)) break;
      for (int k = 0; k < nbasis; ++k) C(k, i) = v[static_cast<size_t>(k)];
      ++nload;
    }
    const int nNAO = nload;  // the original asks for the number of NAOs when nload /= nbasis (suggesting nload)
    if (occ_file) {
      auto o = detail::read_list_reals(q, static_cast<size_t>(nNAO), "occupations");
      for (int i = 0; i < nNAO; ++i) occ[static_cast<size_t>(i)] = o[static_cast<size_t>(i)];
    }
    const bool upper = head11 == " ALPHA SPIN";
    if (q.locate(upper ? " BETA  SPIN" : " beta  spin")) {
      q.next();
      for (int i = nbasis; i < nbasis + nNAO; ++i) {
        auto c = detail::read_list_reals(q, static_cast<size_t>(nbasis), "beta orbital");
        for (int k = 0; k < nbasis; ++k) C(k, i) = c[static_cast<size_t>(k)];
      }
      if (occ_file) {
        auto o = detail::read_list_reals(q, static_cast<size_t>(nNAO), "occupations");
        for (int i = 0; i < nNAO; ++i) occ[static_cast<size_t>(nbasis + i)] = o[static_cast<size_t>(i)];
      }
    } else {
      w.warnings.push_back("Beta-spin information was not found in this file!");
    }
    w.kind = WfnKind::UnrestrictedMC;
  } else {
    nmo = nbasis;
    C = Eigen::MatrixXd::Zero(nbasis, nmo);
    occ.assign(static_cast<size_t>(nmo), 0.0);
    spin.assign(static_cast<size_t>(nmo), Spin::AlphaBeta);
    q.back();
    int nload = 0;
    std::vector<double> v;
    for (int i = 0; i < nmo; ++i) {
      if (!read_5f15(q, nbasis, v)) break;
      for (int k = 0; k < nbasis; ++k) C(k, i) = v[static_cast<size_t>(k)];
      ++nload;
    }
    if (occ_file) {
      int nNAO = nbasis;
      if (nload != nbasis) {  // the original asks for the number of NAOs (suggesting nload) and rereads the orbitals
        nNAO = nload;
        LineReader q2(path3x);
        q2.next();
        q2.next();
        q2.next();
        C.setZero();
        for (int i = 0; i < nNAO; ++i) {
          auto c = detail::read_list_reals(q2, static_cast<size_t>(nbasis), "orbital");
          for (int k = 0; k < nbasis; ++k) C(k, i) = c[static_cast<size_t>(k)];
        }
        auto o = detail::read_list_reals(q2, static_cast<size_t>(nNAO), "occupations");
        for (int i = 0; i < nNAO; ++i) occ[static_cast<size_t>(i)] = o[static_cast<size_t>(i)];
      } else {
        auto o = detail::read_list_reals(q, static_cast<size_t>(nNAO), "occupations");
        for (int i = 0; i < nNAO; ++i) occ[static_cast<size_t>(i)] = o[static_cast<size_t>(i)];
      }
    }
    w.kind = WfnKind::RestrictedMC;
  }

  // ---- spherical functions: coefficients converted to Cartesian (5D->6D, 7F->10F)
  std::vector<int> nb = shellnumbas;
  if (sph) {
    const double s3 = std::sqrt(3.0) / 2.0;
    Eigen::MatrixXd c5(6, 5), c7(10, 7);
    c5.setZero();
    c7.setZero();
    c5(0, 0) = -0.5, c5(3, 0) = -0.5, c5(5, 0) = 1.0, c5(2, 1) = 1.0, c5(4, 2) = 1.0, c5(0, 3) = s3, c5(3, 3) = -s3, c5(1, 4) = 1.0;
    c7(2, 0) = -0.721962098225322, c7(7, 0) = -0.721962098225322, c7(9, 0) = 0.481308065483548;
    c7(0, 1) = -0.281160203343101, c7(3, 1) = -0.281160203343101, c7(5, 1) = 1.1246408133724;
    c7(1, 2) = -0.281160203343101, c7(6, 2) = -0.281160203343101, c7(8, 2) = 1.1246408133724;
    c7(2, 3) = s3, c7(7, 3) = -s3, c7(4, 4) = 1.0, c7(0, 5) = 0.369693511996758, c7(3, 5) = -1.10908053599027;
    c7(1, 6) = 1.10908053599027, c7(6, 6) = -0.369693511996758;
    int ncart = 0;
    for (int& x : nb) {
      if (x == 5) x = 6;
      else if (x == 7) x = 10;
      else if (x == 9) x = 15;
      ncart += x;
    }
    Eigen::MatrixXd Cc = Eigen::MatrixXd::Zero(ncart, nmo);
    bt.clear();
    int p5 = 0, p6 = 0;
    for (int i = 0; i < nshell; ++i) {
      const int n5 = shellnumbas[static_cast<size_t>(i)], n6 = nb[static_cast<size_t>(i)];
      if (n6 == 1) bt.push_back(1);
      else if (n6 == 3) bt.insert(bt.end(), bastype_p, bastype_p + 3);
      else if (n6 == 4) bt.insert(bt.end(), {1, 101, 102, 103});
      else if (n6 == 6) for (int j = 1; j <= 6; ++j) bt.push_back(200 + j);
      else if (n6 == 10) for (int j = 1; j <= 10; ++j) bt.push_back(300 + j);
      else if (n6 == 15) for (int j = 1; j <= 15; ++j) bt.push_back(400 + j);
      if (n5 == 1 || n5 == 3 || n5 == 4) Cc.block(p6, 0, n6, nmo) = C.block(p5, 0, n5, nmo);
      else if (n5 == 5) Cc.block(p6, 0, 6, nmo) = c5 * C.block(p5, 0, 5, nmo);
      else if (n5 == 7) Cc.block(p6, 0, 10, nmo) = c7 * C.block(p5, 0, 7, nmo);
      else if (n5 == 9) Cc.block(p6, 0, 15, nmo).setZero();  // conv9g15g is never filled in the original
      p5 += n5;
      p6 += n6;
    }
    C = Cc;
  }

  // ---- GTFs
  int nprims = 0;
  for (int i = 0; i < nshell; ++i) nprims += shellcon[static_cast<size_t>(i)] * nb[static_cast<size_t>(i)];
  w.gtf.prims.resize(static_cast<size_t>(nprims));
  w.gtf.coef = Eigen::MatrixXd::Zero(nmo, nprims);
  int ig = 0, ib = 0;
  for (int i = 0; i < nshell; ++i) {
    for (int j = 0; j < nb[static_cast<size_t>(i)]; ++j, ++ib) {
      const int t31 = bt[static_cast<size_t>(ib)];
      for (int k = 0; k < shellcon[static_cast<size_t>(i)]; ++k, ++ig) {
        const size_t pp = static_cast<size_t>(shell2prm[static_cast<size_t>(i)] + k - 1);
        const double ex = pexp[pp];
        w.gtf.prims[static_cast<size_t>(ig)] = {shell2atom[static_cast<size_t>(i)] - 1, bastype2func(t31), ex};
        double con = 0;
        if (t31 == 1) {
          con = cs[pp];
        } else if (t31 <= 200) {
          con = cp[pp];
        } else if (t31 <= 300) {
          con = cd[pp];
          if (t31 == 202 || t31 == 203 || t31 == 205) con = con / detail::normgau(5, ex) * detail::normgau(8, ex);
        } else if (t31 <= 400) {
          con = cf[pp];
          if (t31 != 301 && t31 != 307 && t31 != 310) {
            const double nn = (t31 == 305) ? detail::normgau(20, ex) : detail::normgau(14, ex);
            con = con / detail::normgau(11, ex) * nn;
          }
        } else if (t31 <= 500) {
          con = cg[pp];
          if (t31 != 401 && t31 != 411 && t31 != 415) {
            double nn = 0;
            if (t31 == 402 || t31 == 403 || t31 == 407 || t31 == 410 || t31 == 412 || t31 == 414) nn = detail::normgau(22, ex);
            else if (t31 == 404 || t31 == 406 || t31 == 413) nn = detail::normgau(23, ex);
            else nn = detail::normgau(27, ex);
            con = con / detail::normgau(21, ex) * nn;
          }
        }
        for (int m = 0; m < nmo; ++m) w.gtf.coef(m, ig) = C(ib, m) * con;
      }
    }
  }
  w.occ = occ;
  w.energy.assign(static_cast<size_t>(nmo), 0.0);
  w.spin = spin;
  w.total_energy = 0.0;
  w.virial_ratio = 0.0;
  return w;
}

}  // namespace openmtf
