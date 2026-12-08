// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// 100 -> 6 (otherfunc.f90:1125 monitorscf): SCF convergence of a Gaussian output file (#P). The table the original
// prints before drawing; the graph itself belongs to the GUI (P7).
#pragma once
#include <string>

namespace openmtf {

/// last = 0: all steps (the first display and option 1), otherwise the last `last` steps (options 2/3/4).
/// Throws when no SCF information is found ("Did you use #P as requested?").
std::string scf_monitor_text(const std::string& gaussian_output, int last = 0);

}  // namespace openmtf
