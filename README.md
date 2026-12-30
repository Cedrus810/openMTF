# openMTF

[English](README.md) | [中文](README.zh-CN.md)

A C++20 rewrite of [Multiwfn](http://sobereva.com/multiwfn/) 2026.11.29 (Tian Lu).

openMTF re-implements Multiwfn's wavefunction analysis as a C++20 library with a command-line tool (`openmtf`) and a Python module (`openmtf`). Calculation rules follow the original program, and results are verified value by value against the reference binary.

**Status:** under active development. Most Multiwfn main-menu analyses are implemented, including real-space functions, population and bond-order analyses, topology/basin/surface/fuzzy-space analyses, weak-interaction indices, DOS, spectra, excited-state analyses, (hyper)polarizabilities, user-defined functions, and plotting/3D views; many branches also support periodic systems. See [doc/status.md](doc/status.md) for verification numbers, known differences, and remaining gaps.

**This is not the original Multiwfn.** It is an independent C++20 implementation of Multiwfn-compatible behavior, not a drop-in replacement: there is no interactive menu and no menu-driven GUI; plots and 3D views are generated from the command line or Python.

## Contents

- [What is implemented](#what-is-implemented)
- [Input formats](#input-formats)
- [Build](#build)
- [Quick start](#quick-start)
- [Conventions](#conventions)
- [Documentation](#documentation)
- [Verification](#verification)
- [Acknowledgements](#acknowledgements)
- [License and citation](#license-and-citation)

## What is implemented

Numbers in brackets are the corresponding Multiwfn main functions or menu options.

| Area | Content |
|---|---|
| Wavefunction I/O | Readers for `.wfn`, `.wfx`, `.fch`/`.fchk`, `.molden`/`.molden.input`, `.mwfn`; cube files; ORCA and CP2K `.csr` Fock/KS matrices |
| Density & integrals | Electron/spin density, gradient and Hessian (with EDF core density for ECP atoms); overlap, dipole, and electronic ESP integrals |
| Real-space functions | Multiwfn functions 1–25 and 44 [3, 4, 5]; user-defined functions (100) with libxc-backed functionals and kinetic energy densities ([doc/user-functions.md](doc/user-functions.md), [doc/functionals.md](doc/functionals.md)); energetic information project [2000] |
| Points, lines, planes, grids | Point values and all-properties reports [1]; Lebedev–Laikov and Becke grids, whole-space integration, line/plane profiles, 3D grids and cube export [3, 4, 5] |
| Atomic charges & orbital composition | Matrix, space, and ESP-fitting charges [7]; orbital composition analyses and LOBA/mLOBA oxidation states [8]; external NBO output (NAO/NBO composition) |
| Bond orders | Matrix and grid-based bond orders, BOD/NAdO, atomic overlap matrices [9, 15] |
| DOS & COHP | TDOS, PDOS, OPDOS, COHP, local DOS, and photoelectron spectra [10] |
| Spectra | Gaussian, ORCA, and plain-text spectral-line readers; Lorentzian/Gaussian/pseudo-Voigt broadening; IR/Raman/UV-Vis/ECD/VCD/ROA, NMR, directional UV-Vis, multi-system mixed spectra, and single-transition contributions [11] |
| Excited-state analysis | Gaussian, ORCA, GAMESS-US/Firefly, BDF, and plain-text excitation readers (including ROHF and spin-flip); TDM/NTO, $\Delta r$, electric transition-dipole decomposition, IFCT/CTS, Mulliken transition charges, major MO transitions, $\Lambda$ index, ghost-hunter, hole–electron analysis, density polarization, and (hyper)polarizabilities [18] |
| Topology, surface, basin, fuzzy space | Critical points and bond paths [2]; quantitative molecular surface analysis [12]; basin analysis with AIM charges and delocalization indices [17]; fuzzy atomic space [15] |
| Grid processing & weak interactions | Grid-data operations, options 0–20 [13]; NCI, promolecular NCI, IRI, DORI, IGM/mIGM/IGMH, aNCI, aIGM/amIGM, and vdW potential [20] |
| Geometry, sessions & utilities | Geometry and periodic tools, wavefunction modification and orbital tools (`geom`, `modwfn`, `orthonorm`, `intgrid`, `chgint`), AdNDP, CDA, CDFT, ETS-NOCV, EDA-FF/EDA-SBL, file export [100 → 2], and Gaussian SCF monitor [100 → 6] |
| Plots & 3D views | Curve, plane, scatter, and matrix maps; molecules, isosurfaces, critical points and paths, molecular surfaces, and basins (`python3 -m openmtf.viz`, [doc/viz.md](doc/viz.md)) |

Not implemented: the interactive menu, a menu-driven GUI, and the remaining branches listed under "Not implemented" in [doc/status.md](doc/status.md).

## Input formats

- **Wavefunctions:** `.wfn`, `.wfx`, `.fch`/`.fchk`, `.molden`/`.molden.input`, `.mwfn`.
- **Excitations & spectra:** Gaussian, ORCA, GAMESS-US/Firefly, and BDF outputs (excitations); Gaussian, ORCA, and plain-text spectral-line files.
- **Other inputs:** Gaussian/CP2K cube files, `.chg` files, NBO output files, ORCA output / CP2K `.csr` Fock matrices, and multi-frame `.xyz` trajectories (for aNCI, aIGM, and amIGM).

Periodic systems (a file carrying a cell) are accepted by real-space functions, grids, several population methods, DOS, and periodic analyses; [doc/cli.md](doc/cli.md) documents which options support periodic systems and which are refused. ESP is for isolated systems only.

## Build

Requirements: CMake 3.24 or newer, a C++20 compiler with OpenMP (the reference build uses GCC 14), and optionally Python with development headers for the bindings. Third-party dependencies (Eigen, libcint, libxc, Catch2, pybind11) are downloaded as pinned tarballs by CMake; nothing is installed outside the build directory.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 16
```

The command-line tool is `build/apps/openmtf/openmtf`. The Python module is in `build/python`; add that directory to `PYTHONPATH`, or install it with `cmake --install build --component python --prefix /path/to/site-packages`.

Details, offline builds, and running the test suite: [doc/build.md](doc/build.md).

## Quick start

```sh
# Summary of a wavefunction file
openmtf info water.fch

# Density, gradient and Hessian at a point (Bohr by default; --unit angstrom to change)
openmtf point water.fch --xyz 0 0 0 --deriv 2

# All properties of a point, in the format of Multiwfn main function 1
openmtf point-report water.fch --xyz 0 0 0.8 --func 1

# Integrate the electron density over all space
openmtf integrate water.fch --func 1

# Electron localization function on a 3D grid, written as a cube file
openmtf grid water.fch --func 9 --quality medium --cube ELF.cub

# CHELPG charges
openmtf charge water.fch --method 12
```

```python
import sys
sys.path.append("build/python")
import openmtf

w = openmtf.load("water.fch")
rho = w.density([[0.0, 0.0, 0.0]], deriv=1)
print(w.natoms, w.nmo, rho)
```

Command reference: [doc/cli.md](doc/cli.md). Python API: [doc/python.md](doc/python.md).

## Conventions

These follow Multiwfn:

- Coordinates are in Bohr in the library and the Python module; methods that take points accept `unit="angstrom"`. The command-line tool accepts `--unit bohr|angstrom` (default Bohr).
- Orbital and atom indices are 1-based.
- Method numbers in `charge`, `orbcomp`, and `bondorder` are the option numbers of Multiwfn's main menus 7, 8, and 9.
- Real-space function numbers are those of Multiwfn's function list.
- Defaults of tunable settings match Multiwfn's `settings.ini`.

## Documentation

| Document | English | 中文 |
|---|---|---|
| Build and test | [doc/build.md](doc/build.md) | [doc/build.zh-CN.md](doc/build.zh-CN.md) |
| Command line | [doc/cli.md](doc/cli.md) | [doc/cli.zh-CN.md](doc/cli.zh-CN.md) |
| Python API | [doc/python.md](doc/python.md) | [doc/python.zh-CN.md](doc/python.zh-CN.md) |
| User-defined functions | [doc/user-functions.md](doc/user-functions.md) | [doc/user-functions.zh-CN.md](doc/user-functions.zh-CN.md) |
| Exchange-correlation functionals | [doc/functionals.md](doc/functionals.md) | [doc/functionals.zh-CN.md](doc/functionals.zh-CN.md) |
| Plots and 3D views | [doc/viz.md](doc/viz.md) | [doc/viz.zh-CN.md](doc/viz.zh-CN.md) |
| Verification status | [doc/status.md](doc/status.md) | [doc/status.zh-CN.md](doc/status.zh-CN.md) |

Run `openmtf` without arguments to print the full CLI usage.

## Verification

Results are compared against the original Multiwfn 2026.11.29 binary on its example wavefunction set, value by value, with tolerances of one unit in the last printed digit. The comparison engine lives in `tools/parity/` (`parity.py` and `openmtf_parity/`), tolerances in `refdata/tolerances.toml`, and reports in `experiments/`. Detailed counts, known differences, and upstream bugs corrected in openMTF are listed in [doc/status.md](doc/status.md).

CLI and Python API parity is checked by `tools/api/check_consistency.py` (74 command groups at the last run), alongside the CTest suite (155 tests).

## Acknowledgements

The development of openMTF used large language models made available through [StepThesis (阶跃科研助力计划)](https://platform.stepfun.com/stepthesis), the research support program of StepFun (阶跃星辰).

## License and citation

openMTF is open-source software and is not sold. It is licensed under the [MIT License](LICENSE).

Multiwfn by Tian Lu was used as a compatibility and numerical reference during development. When publishing research that uses openMTF, please cite:

- Tian Lu, Feiwu Chen, *J. Comput. Chem.* **33**, 580–592 (2012). [DOI: 10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885)
- Tian Lu, *J. Chem. Phys.* **161**, 082503 (2024). [DOI: 10.1063/5.0216316](https://doi.org/10.1063/5.0216316)

See [UPSTREAM.md](UPSTREAM.md) for reference provenance and [NOTICE](NOTICE) for the attribution summary.

Third-party components keep their own licenses: [Eigen](https://eigen.tuxfamily.org) (MPL2), [libcint](https://github.com/sunqm/libcint) (BSD-3), [libxc](https://libxc.gitlab.io) (MPL2), [Catch2](https://github.com/catchorg/Catch2) (BSL-1.0), [pybind11](https://github.com/pybind/pybind11) (BSD-3).
