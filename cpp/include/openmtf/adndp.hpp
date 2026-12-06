// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main function 14 (AdNDP.f90): adaptive natural density partitioning on the NAO density matrix of an NBO output.
#pragma once
#include <map>
#include <string>
#include <vector>

#include "openmtf/nbo.hpp"

namespace openmtf {

/// A session of AdNDP menu actions on the Gaussian+NBO output `path` (the original's menu loop; candidate list and
/// residual electrons are printed before every menu as the original does). Actions: "spin=0|1|2" (open shell, first),
/// "search" (2), "comb:ATOMS|a" (1), "pick:SPEC" (0), "ncen:N" (3), "thres:X" (4), "show" (5), "del:L,H" (6),
/// "save" (11), "load" (12), "resid" (13), "list:CMD/CMD/..." (-1, commands as the original's, ending with x or q),
/// "detail" (-2 -> 1), "nprint:N" (-2 -> 2), "dmnao" (-2 -> 3, DMNAO.txt). `files` receives exported files.
std::string adndp_session(const std::string& path, const std::vector<std::string>& actions, std::map<std::string, std::string>* files);

}  // namespace openmtf
