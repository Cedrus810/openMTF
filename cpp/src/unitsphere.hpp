// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// unitspherept (util.f90): points on the unit sphere, shared by the ESP fitting (P3) and 100 -> 23 (fitfunc).
#pragma once
#include <cmath>
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

// unitspherept: numpt in, actual number of points out
inline std::vector<Vec3> unitspherept(int& numpt) {
  std::vector<Vec3> p;
  const double pi = 3.141592653589793;
  const int numequ = static_cast<int>(std::sqrt(numpt * pi));
  const int numvert = numequ / 2;
  int ipt = 0;
  for (int iv = 0; iv <= numvert; ++iv) {
    const double angz = static_cast<double>(iv) / numvert * pi;
    const double scalexy = std::sin(angz), z = std::cos(angz);
    int numxy = static_cast<int>(numequ * scalexy);
    if (numxy == 0) numxy = 1;
    for (int ih = 1; ih <= numxy; ++ih) {
      ++ipt;
      if (ipt > numpt) {
        numpt = ipt - 1;
        return p;
      }
      const double angxy = 2.0 * pi * ih / numxy;
      p.push_back({std::cos(angxy) * scalexy, std::sin(angxy) * scalexy, z});
    }
  }
  numpt = ipt;
  return p;
}

}  // namespace openmtf::detail
