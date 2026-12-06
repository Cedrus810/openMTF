// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/io.hpp"

#include <algorithm>
#include <cctype>
#include <cstring>
#include <string>

#include "openmtf/errors.hpp"

#include <fstream>

namespace openmtf {

namespace {
bool ends_with_ci(const std::string& s, const std::string& suf) {
  if (s.size() < suf.size()) return false;
  return std::equal(suf.rbegin(), suf.rend(), s.rbegin(), [](char a, char b) {
    return std::tolower(static_cast<unsigned char>(a)) == std::tolower(static_cast<unsigned char>(b));
  });
}
}  // namespace

namespace {
Wavefunction dispatch(const std::string& path, const ReadOptions& o) {
  if (ends_with_ci(path, ".wfn")) return read_wfn(path);
  if (ends_with_ci(path, ".wfx")) return read_wfx(path, o.read_edf);
  if (ends_with_ci(path, ".fch") || ends_with_ci(path, ".fchk")) return read_fch(path);
  if (ends_with_ci(path, ".molden") || ends_with_ci(path, ".molden.input")) return read_molden(path);
  if (ends_with_ci(path, ".mwfn")) return read_mwfn(path);
  // structure files, in the order of readinfile (fileIO.f90:2)
  auto ends = [&](const char* suf) { return path.size() >= std::strlen(suf) && path.compare(path.size() - std::strlen(suf), std::string::npos, suf) == 0; };
  if (ends("chg") || ends("CHG")) return read_structure_file(path, "chg");
  if (ends("31"))  // read31 asks for one of .32-.40; this reader takes that file and finds the .31 next to it
    throw Unsupported(path + ": load the NBO plot file with suffix .32 to .40 instead (its .31 file is read with it)");
  for (int k = 32; k <= 40; ++k)
    if (ends(("." + std::to_string(k)).c_str())) return read_nbo_plot(path.substr(0, path.size() - 2) + "31", path);
  if (ends("pqr") || ends("PQR")) return read_structure_file(path, "pqr");
  if (ends("pdb") || ends("PDB")) return read_structure_file(path, "pdb");
  if (ends("xyz") || ends("XYZ")) return read_structure_file(path, "xyz");
  if (ends("gro")) return read_structure_file(path, "gro");
  if (ends("gms")) return read_gms(path);
  if (ends("mol") || ends("sdf")) return read_structure_file(path, "mol");
  if (ends("mol2")) return read_structure_file(path, "mol2");
  if (ends("gjf") || ends("com")) return read_structure_file(path, "gjf");
  if (ends("mop") || ends("MOP")) return read_structure_file(path, "mop");
  if (ends("cif")) return read_structure_file(path, "cif");
  {
    const size_t slash = path.find_last_of('/');
    const std::string name = slash == std::string::npos ? path : path.substr(slash + 1);
    if (path.find("POSCAR") != std::string::npos && path.find(".in") == std::string::npos &&
        name.find("CHGCAR") == std::string::npos && name.find("CHG") == std::string::npos)
      return read_structure_file(path, "POSCAR");
  }
  // plain text file (readinfile, fileIO.f90:134): output of Gaussian / ORCA (outputprog), input of ORCA / CP2K / QE
  // (inputprog), Turbomole coordinates; otherwise nothing is loaded
  {
    std::ifstream in(path);
    if (!in) throw Unsupported(path + ": cannot open file");
    std::vector<std::string> L;
    for (std::string l; std::getline(in, l);) {
      if (!l.empty() && l.back() == '\r') l.pop_back();
      L.push_back(l);
    }
    auto within = [&](const std::string& lab, size_t maxline) {
      for (size_t i = 0; i < L.size() && i < maxline; ++i)
        if ((L[i].substr(0, std::min<size_t>(200, L[i].size())) + std::string(200, ' ')).substr(0, 200).find(lab) != std::string::npos) return true;  // character*200
      return false;
    };
    if (within("Gaussian, Inc", 500) || within("Entering Gaussian System", 200)) return read_structure_file(path, "gauout");
    if (within("O   R   C   A", 500)) return read_structure_file(path, "orcaout");
    // inputprog: ORCA input, CP2K input (.inp/.restart only), Quantum ESPRESSO input
    if (within("* xyz ", 500) || within("*xyz ", 500)) return read_structure_file(path, "orcainp");
    if (within("&COORD ", 20000) || within("&coord ", 20000)) {
      if (ends("inp") || ends("restart")) return read_structure_file(path, "cp2k");
    } else if (within("&control ", 1000) || within("&CONTROL ", 1000)) {
      return read_structure_file(path, "qe");
    }
    if (!L.empty() && L[0].find("$coord") != std::string::npos) return read_structure_file(path, "turbomole");
  }
  Wavefunction w;
  w.source_path = path;
  w.format = "text";
  w.warnings.push_back("Unable to recognize information from this file, so it is simply treated as a plain text file and no information is loaded temporarily");
  return w;
}
}  // namespace

Wavefunction read_wavefunction(const std::string& path, const ReadOptions& o) {
  if (o.supply_edf != 0 && o.supply_edf != 2)
    throw Unsupported("supply_edf = " + std::to_string(o.supply_edf) + " is not supported (use 0 or 2)");
  Wavefunction w = dispatch(path, o);
  if (o.supply_edf == 0) return w;
  bool library_tried = false;
  // readwfn (fileIO.f90:3745): any(a%index /= nint(a%charge)) -> readEDFlib
  if (w.format == "wfn" && w.needs_edf()) {
    attach_edf_library(w);
    library_tried = true;
  }
  // readinfile (fileIO.f90:185): a non-Bq atom with a%index /= a%charge (real comparison) and nEDFprims == 0
  bool ecp = false;
  for (const auto& a : w.atoms)
    if (a.nuclear_charge != 0 && static_cast<double>(a.Z) != a.nuclear_charge) ecp = true;
  if (ecp && w.edf.empty() && !library_tried) attach_edf_library(w);
  return w;
}

}  // namespace openmtf
