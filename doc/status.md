# Verification status

[中文](status.zh-CN.md)

This page lists what is implemented, how it was compared with the original Multiwfn, and what is known to differ or has not been checked. It reflects the state of 2026-12-04.

## How results are compared

- **Reference program:** the original Multiwfn 2026.11.29 binary, driven through its standard input.
- **Reference set:** the example wavefunction files shipped with Multiwfn (199 files in the inventory, 198 of them non-periodic), plus generated cases such as point lists, lines, planes, grids and cube files.
- **Criterion:** value by value against the printed output of the original. The default tolerance is one unit in the last printed digit; analyses that need a different rule have their own criteria in `refdata/tolerances.toml`.
- **Where things are:** comparison scripts in `tools/parity/`, the case generators and runner in `tools/mwfn_ref/`, tolerances in `refdata/tolerances.toml`, reports in `experiments/`.

A comparison "passes" when every compared value is within its criterion. Values that are reported but not counted as failures are listed under [Open items](#open-items).

## Status by area

| Area | Compared with the original | Result |
|---|---|---|
| File readers, density, gradient, Hessian, overlap and dipole integrals, orbitals | 207663 values, including the ECP example files | 0 failures |
| Real-space functions 1–25 and 44 at points | 198 files × 26 functions, 67470 values | 0 failures |
| ESP at points and in the point report (main function 1) | 2595 point values, 168 menu-1 values | 0 failures |
| Lines, planes, 3D grids, cube files | 30 files; plane type 8 and ESP planes: 12016 values | 0 failures |
| Becke integration grids | 30 files, 5083008 grid lines | pass |
| Whole-space integration of ρ | 198 files, total and per-atom values | pass |
| Whole-space integration of ∇²ρ | 198 files, total and per-atom values | total passes; 4 accumulated values in one file exceed the tolerance, see open items |
| ESP integrals | 93 files, total and per-atom | pass |
| Matrix-based population, orbital composition and bond orders | 97 files, 33395 values | 0 failures |
| Grid-based charges, cMBIS/EMBIS/AEMBIS, grid-based orbital composition, FBO/LBO/IBSI, ESP fitting, LOBA, BOD | subsets of molecules | pass on the compared subsets; not run on the full reference set |
| Grid processing (main function 13) | 72 cases, 6393801 values | pass |
| Weak interactions (main function 20) | 32 cases, 26336476 values | pass, except 94 values pending a decision, see open items |

## Subsets that were not run on the full reference set

These were compared on the listed molecules only:

| Analysis | Molecules |
|---|---|
| Grid-based charges | 3 |
| cMBIS, EMBIS, AEMBIS | H2, H2O, benzene |
| Grid-based orbital composition | benzene HOMO |
| FBO, LBO, IBSI | 10 files |
| ESP fitting | 16 cases |
| LOBA | 7 molecules |
| BOD | 5 molecules |

## Open items

### Pending a decision

- **94 near-zero IGM `dg_inter` values** differ from the original beyond the tolerance. The original computes them with FMA rounding; whether to treat them as report-only is not decided.

### Recorded, not counted as failures

- **∇²ρ integration for `Re2Cl82-.fchk`:** the accumulated value exceeds the tolerance by 1.02–1.38 printed units at 4 atoms. The accumulation order and arithmetic of the original were checked and match; the difference comes from the last digit of the point values.
- **LOBA oxidation states at critical cases:** for O2 and benzene, contributions to some orbitals are equal to within 6e-16, so the assigned oxidation state depends on rounding. The original gives different answers for different thread counts. The differences are limited to these verified critical cases (criterion 1e-10).
- **Sign of the AEMBIS beta vectors** printed for benzene (6 values): the original also flips the sign when its thread count changes.
- **Constrained MBIS/EMBIS paths:** deviations of about 1e-7 in constraint residuals and derived values; iteration counts and convergence agree.
- **cMBIS constraints 41–43 (with hexadecapole):** the original does not converge either; dS-Info differs by 3–4e-5.

### Not implemented inside implemented menus

- Writing `NAdOs.mwfn` and the NAdO energies.
- BOD mode 2 (BOM, needs the basin analysis of a later phase) and mode 4 (`FOM.txt`): coded, but no reference data.
- ESP fitting with external points, extra fitting centers, dipole constraints, multiple conformers, and reading Gaussian ESP data.
- Periodic-system branches of all functions.
- MBIS with the enlarged grids the original uses for heavy elements.

### Translated but not exercised by the example files

- The ROHF and U post-HF delocalization-index paths of FBO.
- QEq charges when they hit their bounds, and the indefinite quadratic-programming branch.
- The non-zero initial charge rule of Gasteiger.
- Open-shell NBO output.

### Coverage limits of the reference data

- Reference data for lines and grids exists for function 1 only. ESP along lines and on grids was not compared with a dedicated export of the original; ESP point values, plane areas and integrals were.
- `graphene.fch` is periodic and is excluded from all comparisons.

## Acceptance state of the phases

| Phase | Content | State |
|---|---|---|
| P0 | Reference harness, tolerances | accepted |
| P1 | Core library, readers, density, integrals, CLI, Python | accepted |
| P2 | Real-space functions, grids, integration, point report | complete, awaiting acceptance |
| P3 | Population, orbital composition, bond orders | complete, **not accepted**: the items above are registered as gaps and deferred |
| P4 M1 | Grid processing | complete |
| P4 M2 | Weak interactions | complete, one open item |

## Not implemented

Topology analysis (critical points, basins, bond paths), orbital delocalization indices and spectra, electron excitation analyses, EDA, periodic systems, visualization and the GUI, user-defined real-space functions.
