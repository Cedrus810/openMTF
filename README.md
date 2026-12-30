# openMTF

A C++20 rewrite of [Multiwfn](http://sobereva.com/multiwfn/) 2026.11.29 (Tian Lu).

openMTF re-implements Multiwfn's wavefunction analysis as a C++20 library with a command-line tool (`openmtf`) and a Python module (`openmtf`). The rules follow the original, and results are checked value by value against the original program.

**Status:** under active development. Most Multiwfn main-menu analyses are implemented. P5 now has excitation and spectral-line readers for Gaussian, ORCA, GAMESS-US/Firefly/BDF (excitations) and plain-text files, Lorentzian/Gaussian/pseudo-Voigt broadening, transition density matrix/NTO analysis, Delta_r, electric transition-dipole decomposition, IFCT/CTS, Mulliken transition charges, major MO transitions, the lambda index, ghost-hunter, complete hole-electron and density-polarization analyses, and DOS/PDOS/COHP/local DOS/photoelectron spectra and (hyper)polarizabilities. NMR, directional UV-Vis and multi-system spectra and the user-defined real-space functions are implemented as well; many branches run for periodic systems. See [doc/status.md](doc/status.md) for verification numbers, known differences and remaining gaps.

**This is not the original Multiwfn.** It is an independent C++20 implementation of Multiwfn-compatible behavior, not a drop-in replacement: there is no interactive menu and no GUI with menus; plots and 3D views are drawn from the command line or Python.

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
- [中文说明](README.zh-CN.md)

## What is implemented

Numbers in brackets are the corresponding Multiwfn main functions or menu options.

| Area | Content |
|---|---|
| Wavefunction I/O | Readers for `.wfn`, `.wfx`, `.fch`/`.fchk`, `.molden`/`.molden.input`, `.mwfn`; cube files |
| Density | Electron density, spin density, gradient and Hessian, with EDF core density for ECP atoms as in the original |
| Integrals | Overlap and dipole integrals, electronic ESP |
| Real-space functions | Multiwfn functions 1–25 and 44 [3, 4, 5]; the user-defined functions (100) with their functionals and kinetic energy densities, see [doc/user-functions.md](doc/user-functions.md); energetic information project [2000] |
| Points and reports | Values at points; the all-properties report of a point or an atom [1] |
| Integration grids | Lebedev–Laikov spherical grids, Becke atomic grids, whole-space integration [5] |
| Lines, planes, grids | Line and plane profiles, 3D grids, cube export [3, 4, 5] |
| Atomic charges | Matrix, space and ESP-fitting methods of the population menu [7] |
| Orbital composition | Composition analyses and LOBA/mLOBA oxidation states [8] |
| Bond orders | Matrix and grid-based bond orders, BOD/NAdO, atomic overlap matrices [9, 15] |
| External NBO output | Reading an NBO output file (NAO analysis); NAO/NBO composition from the NAOMO coefficients |
| Grid processing | The grid-data operations of main function 13, options 0–20 [13] |
| Weak interactions | NCI, promolecular NCI, IRI, DORI, IGM/mIGM/IGMH, aNCI, aIGM/amIGM, vdW potential [20] |
| Topology analysis | Critical points, bond paths and the related reports of main function 2 (`topo`) |
| Basin analysis | Main function 17 (`basin`), including AIM charges and delocalization indices |
| Surface analysis | Main function 12 (`surface`) |
| Fuzzy atomic space | Main function 15 (`fuzzy`) |
| Geometry and wavefunction sessions | Geometry tools, periodic operations, wavefunction modification and orbital tools (`geom`, `modwfn`, `orthonorm`, `intgrid`, `chgint`) |
| AdNDP, CDA, CDFT, ETS-NOCV, other | `adndp`, `cda`, `cdft`, `etsnocv` and `other`, including EDA-FF and EDA-SBL |
| Export | Wavefunction, structure and quantum-chemistry input files, main function 100 option 2 (`export`, `modwfn`) |
| SCF monitor | SCF convergence table of a Gaussian output, main function 100 option 6 (`scfmon`) |
| Plots and 3D views | Curve, plane, scatter and matrix maps; molecules, isosurfaces, critical points and paths, molecular surfaces and basins (`python3 -m openmtf.viz`, [doc/viz.md](doc/viz.md)) |

Not implemented: some branches of the spectra and excited-state analyses (main functions 11, 18), the interactive menu and a GUI with menus, and the branches listed under "Not implemented" in [doc/status.md](doc/status.md).

## Input formats

Wavefunction files: `.wfn`, `.wfx`, `.fch`/`.fchk`, `.molden`/`.molden.input`, `.mwfn`. Other inputs: Gaussian/CP2K cube files, `.chg` files, NBO output files, multi-frame `.xyz` trajectories (for aNCI, aIGM and amIGM).

Periodic systems (a file that carries a cell) are accepted by the real-space functions, grids, several population methods and the periodic analyses; [doc/cli.md](doc/cli.md) states for each command which options run for periodic systems and which are refused. ESP is for isolated systems only.

## Build

Requirements: CMake 3.24 or newer, a C++20 compiler with OpenMP (the reference build uses GCC 14), and optionally Python with its development headers for the bindings. Third-party dependencies (Eigen, libcint, libxc, Catch2, pybind11) are downloaded as pinned tarballs by CMake; nothing is installed outside the build directory.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 16
```

The command-line tool is `build/apps/openmtf/openmtf`. The Python module is in `build/python`; add that directory to `PYTHONPATH`, or install it with `cmake --install build --component python --prefix /path/to/site-packages`.

Details, offline builds and running the tests: [doc/build.md](doc/build.md).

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

These follow Multiwfn.

- Coordinates are in Bohr in the library and the Python module; methods that take points accept `unit="angstrom"`. The command-line tool accepts `--unit bohr|angstrom` (default Bohr).
- Orbital and atom indices are 1-based.
- Method numbers in `charge`, `orbcomp` and `bondorder` are the option numbers of Multiwfn's main menus 7, 8 and 9.
- Real-space function numbers are those of Multiwfn's function list.
- Defaults of tunable settings are the defaults of Multiwfn's `settings.ini`.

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

The command-line tool prints its full usage when called without arguments: `openmtf`.

## Verification

Results are compared with the original Multiwfn 2026.11.29 binary on its example wavefunction set, value by value, with tolerances of one unit in the last printed digit. The comparison scripts are in `tools/parity/` (the unified engine is `tools/parity/parity.py` with the package `tools/parity/openmtf_parity/`; the older per-analysis scripts are thin wrappers around it), the tolerances in `refdata/tolerances.toml`, and the reports in `experiments/`. The numbers per area, the known differences and the bugs of the original that openMTF corrects are listed in [doc/status.md](doc/status.md).

The command-line interface and the Python module are checked against each other by `tools/api/check_consistency.py` (35 stable commands at the last run).

## Acknowledgements

The development of openMTF used large language models made available through [StepThesis (阶跃科研助力计划)](https://platform.stepfun.com/stepthesis), the research support program of StepFun (阶跃星辰).

## License and citation

openMTF is open-source software and is not sold. It is licensed under the [MIT License](LICENSE).

Multiwfn by Tian Lu was used as a compatibility and numerical reference during development. When publishing research that uses openMTF, please cite:

   - Tian Lu, Feiwu Chen, *J. Comput. Chem.* **33**, 580–592 (2012). [DOI: 10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885)
   - Tian Lu, *J. Chem. Phys.* **161**, 082503 (2024). [DOI: 10.1063/5.0216316](https://doi.org/10.1063/5.0216316)

See [UPSTREAM.md](UPSTREAM.md) for the reference provenance and [NOTICE](NOTICE) for the attribution summary.

Third-party components keep their own licenses: [Eigen](https://eigen.tuxfamily.org) (MPL2), [libcint](https://github.com/sunqm/libcint) (BSD-3), [libxc](https://libxc.gitlab.io) (MPL2), [Catch2](https://github.com/catchorg/Catch2) (BSL-1.0), [pybind11](https://github.com/pybind/pybind11) (BSD-3).
