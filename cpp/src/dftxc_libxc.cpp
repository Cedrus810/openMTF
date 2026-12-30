// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
// Exchange-correlation functionals from libxc (S. Lehtola et al., SoftwareX 7, 1 (2018)).
#include <xc.h>
#include <xc_funcs.h>

#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

#include "dftxc.hpp"

namespace openmtf::detail {
namespace {

/// Total density below which the original's functionals return zero (DFTxclib tol). libxc also raises each spin density
/// to its threshold, so it gets half of the value, and the matching gradient threshold.
constexpr double kDensityThreshold = 1e-20;

/// Multiwfn iDFTxcsel -> libxc functionals that are added up
const std::map<int, std::vector<int>>& functional_ids() {
  static const std::map<int, std::vector<int>> ids{{0, {XC_LDA_X}},
                                                   {1, {XC_GGA_X_B88}},
                                                   {2, {XC_GGA_X_PBE}},
                                                   {3, {XC_GGA_X_PW91}},
                                                   {30, {XC_LDA_C_VWN}},
                                                   {31, {XC_GGA_C_P86}},
                                                   {32, {XC_GGA_C_LYP}},
                                                   {33, {XC_GGA_C_PW91}},
                                                   {34, {XC_GGA_C_PBE}},
                                                   {70, {XC_HYB_GGA_XC_B97}},  // its semilocal part
                                                   {71, {XC_GGA_XC_HCTH_407}},
                                                   {80, {XC_LDA_X, XC_LDA_C_VWN}},
                                                   {81, {XC_GGA_X_B88, XC_GGA_C_P86}},
                                                   {82, {XC_GGA_X_B88, XC_GGA_C_LYP}},
                                                   {83, {XC_GGA_X_B88, XC_GGA_C_PW91}},
                                                   {84, {XC_GGA_X_PBE, XC_GGA_C_PBE}},
                                                   {85, {XC_GGA_X_PW91, XC_GGA_C_PW91}}};
  return ids;
}

}  // namespace

bool is_xc_functional(int sel) {
  return functional_ids().count(sel) > 0;
}

void XcFunctional::Deleter::operator()(xc_func_type* f) const {
  xc_func_end(f);
  xc_func_free(f);
}

XcFunctional::XcFunctional(int sel) {
  const auto it = functional_ids().find(sel);
  if (it == functional_ids().end())
    throw std::invalid_argument("unknown exchange-correlation functional " + std::to_string(sel));
  for (int id : it->second) {
    xc_func_type* f = xc_func_alloc();
    if (xc_func_init(f, id, XC_POLARIZED) != 0) {
      xc_func_free(f);
      throw std::runtime_error("libxc cannot initialize functional " + std::to_string(id));
    }
    terms_.emplace_back(f);
    xc_func_set_dens_threshold(f, kDensityThreshold / 2);
    xc_func_set_sigma_threshold(f, std::pow(kDensityThreshold / 2, 4.0 / 3.0));
  }
}

double XcFunctional::energy_density(const XcInput& in) const {
  if (in[0] + in[1] <= kDensityThreshold)
    return 0;
  const double rho[2] = {in[0], in[1]}, sigma[3] = {in[2], in[4], in[3]};
  double e = 0;
  for (const auto& f : terms_) {
    double z = 0;
    if (f->info->family == XC_FAMILY_LDA)
      xc_lda_exc(f.get(), 1, rho, &z);
    else
      xc_gga_exc(f.get(), 1, rho, sigma, &z);
    e += z;
  }
  return e * (rho[0] + rho[1]);
}

XcDerivatives XcFunctional::derivatives(const XcInput& in) const {
  if (in[0] + in[1] <= kDensityThreshold)
    return {};
  const double rho[2] = {in[0], in[1]}, sigma[3] = {in[2], in[4], in[3]};
  constexpr size_t kSigma[3] = {2, 4, 3};  // aa, ab, bb of libxc in the order of XcInput
  constexpr size_t kPair[6][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}};
  XcDerivatives r;
  auto add = [&](size_t i, size_t j, double v) {
    r.dd[i][j] += v;
    if (i != j)
      r.dd[j][i] += v;
  };
  for (const auto& f : terms_) {
    double z = 0, vr[2] = {}, vs[3] = {}, rr[3] = {}, rs[6] = {}, ss[6] = {};
    if (f->info->family == XC_FAMILY_LDA)
      xc_lda_exc_vxc_fxc(f.get(), 1, rho, &z, vr, rr);
    else
      xc_gga_exc_vxc_fxc(f.get(), 1, rho, sigma, &z, vr, vs, rr, rs, ss);
    r.value += z * (rho[0] + rho[1]);
    r.d[0] += vr[0], r.d[1] += vr[1];
    for (size_t k = 0; k < 3; ++k)
      r.d[kSigma[k]] += vs[k];
    add(0, 0, rr[0]), add(0, 1, rr[1]), add(1, 1, rr[2]);
    for (size_t k = 0; k < 6; ++k) {
      add(k / 3, kSigma[k % 3], rs[k]);
      add(kSigma[kPair[k][0]], kSigma[kPair[k][1]], ss[k]);
    }
  }
  return r;
}

}  // namespace openmtf::detail
