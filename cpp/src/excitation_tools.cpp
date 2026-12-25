// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024). Main function 18, options -1 (configuration coefficients), 2 (atom and fragment transition matrices)
// and 3 (charge transfer from a density difference).
#include <algorithm>
#include <cmath>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "excitation_analysis_internal.hpp"
#include "fortran_fmt.hpp"
#include "fortran_io.hpp"
#include "fuzzy_evengrid.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/matrix_analysis.hpp"

namespace openmtf {
namespace {

using detail::fmt_F, detail::fmt_I;

template <class Data>
auto& state_of(Data& data, int state_index) {
  if (state_index < 1 || state_index > static_cast<int>(data.states.size()))
    throw std::invalid_argument("excited-state index out of range");
  return data.states[static_cast<std::size_t>(state_index - 1)];
}

std::string spin_label(Spin s) {
  return s == Spin::Alpha ? "A" : s == Spin::Beta ? "B" : "";
}

/// Orbitals of one side of a coefficient edit: "*", "12", "12-15", "8A", "8A-10A".
struct OrbitalRange {
  int first = 1, last = 0;  ///< last = 0: every orbital
  Spin spin = Spin::AlphaBeta;
  bool holds(int orbital, Spin s) const {
    return last == 0 || (orbital >= first && orbital <= last && s == spin);
  }
};

OrbitalRange orbital_range(const std::string& text) {
  if (text == "*")
    return {};
  static const std::regex form(R"((\d+)([ABab]?)(?:-(\d+)([ABab]?))?)");
  std::smatch m;
  if (!std::regex_match(text, m, form))
    throw std::invalid_argument("orbital range '" + text + "' is not understood, e.g. 12, 12-15, 8A or *");
  const auto spin = [](const std::string& s) {
    return s.empty() ? Spin::AlphaBeta : s == "A" || s == "a" ? Spin::Alpha : Spin::Beta;
  };
  OrbitalRange r{std::stoi(m[1]), m[3].matched ? std::stoi(m[3]) : std::stoi(m[1]), spin(m[2])};
  if ((m[4].length() && spin(m[4]) != r.spin) || r.first < 1 || r.last < r.first)
    throw std::invalid_argument("invalid orbital range '" + text + "'");
  return r;
}

/// A matrix written by showmatgau with format f14.8: 6 marker columns, five columns per block.
Eigen::MatrixXd read_block_matrix(const std::string& path, int n) {
  detail::LineReader in(path);
  Eigen::MatrixXd m(n, n);
  in.next("title");
  for (int first = 0; first < n; first += 5) {
    in.next("column indices");
    for (int row = 0; row < n; ++row) {
      const std::string& line = in.next("matrix row");
      for (int col = first; col < std::min(n, first + 5); ++col)
        if (!detail::parse_fortran_real(detail::field(line, static_cast<std::size_t>(6 + 14 * (col - first)), 14),
                                        m(row, col)))
          in.fail("invalid matrix element");
    }
  }
  return m;
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return s;
}

}  // namespace

std::string set_coefficients(ExcitationData& data, int state_index, const std::string& edit) {
  auto& state = state_of(data, state_index);
  static const std::regex form(R"(\s*([^\s<>=]+)\s*(->|<-|<>)\s*([^\s<>=]+)\s*=\s*(\S+)\s*)");
  std::smatch m;
  double value = 0;
  if (!std::regex_match(edit, m, form) || !detail::parse_fortran_real(m[4].str(), value))
    throw std::invalid_argument("coefficient edit '" + edit +
                                "' is not understood, e.g. '12->46=0.1', '8A-9A->*=0' or '*<-*=0'");
  const OrbitalRange left = orbital_range(m[1]), right = orbital_range(m[3]);
  const std::string arrow = m[2];
  int count = 0;
  for (auto& t : state.transitions)
    if (left.holds(t.left, t.left_spin) && right.holds(t.right, t.right_spin) &&
        (arrow == "<>" || (t.direction == ExcitationDirection::Forward) == (arrow == "->"))) {
      t.coefficient = value;
      ++count;
    }
  if (!count)
    throw std::invalid_argument("no orbital pair matches '" + edit + "'");
  return " Coefficient of" + fmt_I(count, 7) + " orbital pairs have been set to" + fmt_F(value, 12, 7) + "\n";
}

std::string orbital_pair_table(const ExcitationData& data, int state_index, double threshold) {
  const auto& state = state_of(data, state_index);
  std::ostringstream out;
  double forward = 0, backward = 0;
  int count = 0;
  for (std::size_t i = 0; i < state.transitions.size(); ++i) {
    const auto& t = state.transitions[i];
    const bool excitation = t.direction == ExcitationDirection::Forward;
    const double square = t.coefficient * t.coefficient;
    (excitation ? forward : backward) += excitation ? square : -square;
    if (std::abs(t.coefficient) < threshold)
      continue;
    const bool closed = t.left_spin == Spin::AlphaBeta;
    const int width = closed ? 6 : 5;
    out << " #" << fmt_I(static_cast<long>(i + 1), 7) << "  " << fmt_I(t.left, width) << spin_label(t.left_spin)
        << (excitation ? " ->" : " <-") << fmt_I(t.right, width) << spin_label(t.right_spin)
        << "   Coeff.:" << fmt_F(t.coefficient, 10, 5)
        << "   Contri.:" << fmt_F((excitation ? 1 : -1) * square * (closed ? 200 : 100), 10, 4) << "%\n";
    ++count;
  }
  out << " There are" << fmt_I(count, 7) << " orbital pairs met the criterion you set\n"
      << " Sum of current coeff.^2 of excitation and de-excitation:" << fmt_F(forward, 11, 6) << fmt_F(backward, 11, 6)
      << "\n";
  return out.str();
}

std::string excited_state_text(const ExcitationData& data, int state_index) {
  const auto& state = state_of(data, state_index);
  std::string out = " Excited State 1" + fmt_I(state.multiplicity, 3) + fmt_F(state.energy_ev, 12, 6) + "\n";
  for (const auto& t : state.transitions) {
    const int width = t.left_spin == Spin::AlphaBeta ? 6 : 5;
    out += fmt_I(t.left, width) + spin_label(t.left_spin) +
           (t.direction == ExcitationDirection::Forward ? " ->" : " <-") + fmt_I(t.right, width) +
           spin_label(t.right_spin) + fmt_F(t.coefficient, 12, 6) + "\n";
  }
  return out;
}

void symmetrize(TransitionDensityMatrices& tdm, TdmSymmetry symmetry) {
  if (symmetry == TdmSymmetry::None)
    return;
  const double divisor = symmetry == TdmSymmetry::Mean ? 2.0 : std::sqrt(2.0);
  for (Eigen::MatrixXd* m : {&tdm.alpha, &tdm.beta})
    *m = ((*m + m->transpose()) / divisor).eval();
}

bool is_transition_matrix_file(const std::string& path) {
  const std::string name = lower(path.substr(path.find_last_of('/') + 1));
  return name.find("tdmat") != std::string::npos || name.find("aatrdip") != std::string::npos ||
         name.find("atmctmat") != std::string::npos;
}

Eigen::MatrixXd read_transition_matrix(const std::string& path, const Wavefunction& wfn, int contraction) {
  if (lower(path.substr(path.find_last_of('/') + 1)).find("tdmat") == std::string::npos)
    return read_block_matrix(path, wfn.natoms());
  if (!wfn.basis)
    throw std::invalid_argument("contracting a transition density matrix requires basis-function information");
  return atom_transition_matrix(wfn, read_block_matrix(path, wfn.basis->nbasis()), contraction);
}

Eigen::MatrixXd atom_transition_matrix(const Wavefunction& wfn, const Eigen::MatrixXd& tdm, int contraction) {
  if (contraction < 1 || contraction > 4)
    throw std::invalid_argument("the contraction of the transition density matrix must be 1, 2, 3 or 4");
  const BasisLayout layout = basis_layout(wfn);
  const auto n = static_cast<Eigen::Index>(layout.atom_start.size());
  Eigen::MatrixXd out = Eigen::MatrixXd::Zero(n, n);
  for (Eigen::Index i = 0; i < n; ++i)
    for (Eigen::Index j = 0; j < n; ++j) {
      const auto a = static_cast<std::size_t>(i), b = static_cast<std::size_t>(j);
      if (layout.atom_start[a] < 0 || layout.atom_start[b] < 0)
        continue;
      const auto block =
          tdm.block(layout.atom_start[a], layout.atom_start[b], layout.atom_end[a] - layout.atom_start[a],
                    layout.atom_end[b] - layout.atom_start[b]);
      if (contraction == 3)
        out(i, j) = block.cwiseAbs().sum();
      else if (contraction == 4 && i == j)
        // The original also runs its off-diagonal formula over the diagonal: sqrt(sum |P_ii| + sum P_ij^2)
        out(i, j) = block.diagonal().cwiseAbs().sum();
      else
        out(i, j) = contraction == 1 ? block.squaredNorm() : block.norm();
    }
  return out;
}

TransitionMatrixResult transition_matrix_map(const Wavefunction& wfn, const Eigen::MatrixXd& atoms,
                                             const std::vector<std::vector<int>>& fragments, bool hydrogens,
                                             bool normalize) {
  if (atoms.rows() != wfn.natoms() || atoms.cols() != wfn.natoms())
    throw std::invalid_argument("the atom transition matrix does not match the number of atoms");
  std::vector<int> heavy;
  for (int i = 0; i < wfn.natoms(); ++i)
    if (wfn.atoms[static_cast<std::size_t>(i)].Z != 1)
      heavy.push_back(i);
  const Eigen::MatrixXd selected = atoms(heavy, heavy);
  TransitionMatrixResult out;
  out.atoms = atoms;
  const auto summary = [](const Eigen::MatrixXd& m, const std::string& which, const std::string& pad) {
    if (!m.size())
      return std::string();
    return " Sum of all elements (" + which + " hydrogens):" + pad + fmt_F(m.sum(), 16, 8) +
           "\n Maximum and minimum (" + which + " hydrogens):" + pad + fmt_F(m.maxCoeff(), 16, 8) +
           fmt_F(m.minCoeff(), 16, 8) + "\n";
  };
  out.report = " The number of non-hydrogen atoms:" + fmt_I(static_cast<long>(heavy.size()), 10) + "\n" +
               summary(atoms, "including", "") + summary(selected, "without", "  ");
  if (normalize) {
    out.normalization = atoms.sum();
    out.report += " The normalization factor is" + fmt_F(out.normalization, 16, 8) + "\n";
  }
  if (!fragments.empty()) {
    const auto n = static_cast<Eigen::Index>(fragments.size());
    out.map = Eigen::MatrixXd::Zero(n, n);
    for (Eigen::Index i = 0; i < n; ++i)
      for (Eigen::Index j = 0; j < n; ++j)
        for (int a : fragments[static_cast<std::size_t>(i)])
          for (int b : fragments[static_cast<std::size_t>(j)]) {
            if (std::min(a, b) < 1 || std::max(a, b) > wfn.natoms())
              throw std::invalid_argument("fragment atom index out of range");
            out.map(i, j) += atoms(a - 1, b - 1);
          }
  } else {
    out.map = hydrogens ? atoms : selected;
  }
  out.map /= out.normalization;
  for (Eigen::Index i = 0; i < out.map.rows(); ++i)
    for (Eigen::Index j = 0; j < out.map.cols(); ++j)
      out.text += fmt_I(i + 1, 8) + fmt_I(j + 1, 8) + fmt_F(out.map(i, j), 12, 6) + "\n";
  return out;
}

DensityDifferenceResult density_difference_ct(const Cube& cube) {
  DensityDifferenceResult out;
  GridSpec& g = out.grid;
  g.org = cube.org;
  g.nx = cube.nx, g.ny = cube.ny, g.nz = cube.nz;
  g.vectors = true;
  g.gv = cube.axes;
  const double dvol = detail::evengrid_dvol(g);
  const Eigen::Index np = cube.values.size();
  Eigen::MatrixXd points(np, 3);
  for (Eigen::Index q = 0; q < np; ++q) {
    const Eigen::Index nx = g.nx, ny = g.ny;
    const Vec3 p = g.point(static_cast<int>(q % nx), static_cast<int>(q / nx % ny), static_cast<int>(q / (nx * ny)));
    points.row(q) << p[0], p[1], p[2];
  }
  const auto analyse = [&](const Eigen::VectorXd& density) {
    DensityPart part;
    part.integral = density.sum() * dvol;
    if (part.integral == 0)
      throw std::invalid_argument("the density difference has no positive or no negative part");
    const Eigen::RowVector3d centre = density.transpose() * points * (dvol / part.integral);
    const Eigen::MatrixXd square = (points.rowwise() - centre).cwiseAbs2();
    const Eigen::RowVector3d variance = density.transpose() * square * (dvol / part.integral);
    for (int c = 0; c < 3; ++c) {
      part.centroid_bohr[static_cast<std::size_t>(c)] = centre[c];
      part.rmsd_bohr[static_cast<std::size_t>(c)] = std::sqrt(variance[c]);
    }
    part.rmsd_norm = std::sqrt(variance.sum());
    const Eigen::VectorXd shape = (-(square * (0.5 * variance.cwiseInverse()).transpose())).array().exp();
    part.gaussian = shape * (part.integral / (shape.sum() * dvol));
    return part;
  };
  out.positive = analyse(cube.values.cwiseMax(0.0));
  out.negative = analyse(cube.values.cwiseMin(0.0));
  const DensityPart &p = out.positive, &n = out.negative;
  Vec3 distance{}, h{};
  double d2 = 0, hct2 = 0;
  for (std::size_t c = 0; c < 3; ++c) {
    const double d = p.centroid_bohr[c] - n.centroid_bohr[c];
    distance[c] = std::abs(d);
    out.dipole_variation[c] = -d * p.integral;
    h[c] = (p.rmsd_bohr[c] + n.rmsd_bohr[c]) / 2;
    d2 += d * d;
    hct2 += h[c] * h[c] * d * d;
  }
  out.distance_bohr = std::sqrt(d2);
  out.h_ct_bohr = std::sqrt(hct2) / out.distance_bohr;
  out.h_index_bohr = (p.rmsd_norm + n.rmsd_norm) / 2;
  out.t_index_bohr = out.distance_bohr - out.h_ct_bohr;
  out.delta_sigma_bohr = p.rmsd_norm - n.rmsd_norm;
  out.overlap = (p.gaussian / p.integral).cwiseSqrt().cwiseProduct((n.gaussian / n.integral).cwiseSqrt()).sum() * dvol;

  constexpr double b2a = kBohrToAngstrom, au2debye = 2.5417462;
  const auto three = [](const auto& v, double factor, int width) {
    return fmt_F(v[0] * factor, width, 3) + fmt_F(v[1] * factor, width, 3) + fmt_F(v[2] * factor, width, 3);
  };
  const Vec3 delta{p.rmsd_bohr[0] - n.rmsd_bohr[0], p.rmsd_bohr[1] - n.rmsd_bohr[1], p.rmsd_bohr[2] - n.rmsd_bohr[2]};
  const double dipole = out.distance_bohr * p.integral;
  std::ostringstream rep;
  rep << " q_CT (positive and negative parts):" << fmt_F(p.integral, 8, 3) << fmt_F(n.integral, 8, 3) << " a.u.\n"
      << " Barycenter of positive part in x,y,z (Angstrom):" << three(p.centroid_bohr, b2a, 8) << "\n"
      << " Barycenter of negative part in x,y,z (Angstrom):" << three(n.centroid_bohr, b2a, 8) << "\n"
      << " Distance of CT in x,y,z (Angstrom):" << three(distance, b2a, 8)
      << "  D index:" << fmt_F(out.distance_bohr * b2a, 8, 3) << "\n"
      << " Dipole moment variation (a.u.) :" << three(out.dipole_variation, 1, 8) << " Norm:" << fmt_F(dipole, 8, 3)
      << "\n Dipole moment variation (Debye):" << three(out.dipole_variation, au2debye, 8)
      << " Norm:" << fmt_F(dipole * au2debye, 8, 3) << "\n"
      << " RMSD of positive part in x,y,z (Angstrom):" << three(p.rmsd_bohr, b2a, 7)
      << " Total:" << fmt_F(p.rmsd_norm * b2a, 8, 3) << "\n"
      << " RMSD of negative part in x,y,z (Angstrom):" << three(n.rmsd_bohr, b2a, 7)
      << " Total:" << fmt_F(n.rmsd_norm * b2a, 8, 3) << "\n"
      << " Difference between RMSD of positive and negative parts (Angstrom):\n"
      << " X:" << fmt_F(delta[0] * b2a, 8, 3) << "  Y:" << fmt_F(delta[1] * b2a, 8, 3)
      << "  Z:" << fmt_F(delta[2] * b2a, 8, 3) << "  delta_sigma index:" << fmt_F(out.delta_sigma_bohr * b2a, 8, 3)
      << "\n H_x:" << fmt_F(h[0] * b2a, 7, 3) << "  H_y:" << fmt_F(h[1] * b2a, 7, 3)
      << "  H_z:" << fmt_F(h[2] * b2a, 7, 3) << "  H_CT:" << fmt_F(out.h_ct_bohr * b2a, 7, 3)
      << "  H index:" << fmt_F(out.h_index_bohr * b2a, 7, 3) << " Angstrom\n"
      << " t index:" << fmt_F(out.t_index_bohr * b2a, 8, 3) << " Angstrom\n"
      << " Overlap integral between C+ and C- (i.e. S+- index):" << fmt_F(out.overlap, 10, 6) << "\n";
  out.report = rep.str();
  Wavefunction atoms;
  atoms.atoms = cube.atoms;
  out.positive_cube = cube_text(atoms, g, p.gaussian);
  out.negative_cube = cube_text(atoms, g, n.gaussian);
  return out;
}

}  // namespace openmtf
