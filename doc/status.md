# Verification status

[中文](status.zh-CN.md)

What is implemented, how it was compared with the original Multiwfn, and what differs or was not checked. State of
2026-12-29.

## How results are compared

- **Reference program:** the original Multiwfn 2026.11.29 binary, driven through its standard input.
- **Reference set:** the example files shipped with Multiwfn (199 wavefunction files, 198 non-periodic, plus cube,
  trajectory, structure and program-output examples) and generated cases (points, lines, planes, grids, periodic
  files converted by the original).
- **Criterion:** value by value against the printed output and files of the original; default tolerance one unit in
  the last printed digit. Other criteria and report-only rules are in `refdata/tolerances.toml`, each decided by the
  project owner. Report-only values are printed by the comparison but not counted as failures.
- **Where:** comparison engine `tools/parity/parity.py`, case generators in `tools/mwfn_ref/` and
  `experiments/*/make_cases.py`, reports in `experiments/`, archived raw outputs in `refdata/*.tar.zst`.

## Phases

| Phase | Main functions | State |
|---|---|---|
| P0 reference harness, P1 core | — | accepted 2026-12-02 |
| P2 real-space functions, grids, integration, point report | 1, 3, 4, 5 | complete, awaiting acceptance |
| P3 population, orbital composition, bond orders, NBO | 7, 8, 9 | complete, not accepted (gaps deferred) |
| P4 grid processing, weak interactions, fuzzy space, topology, basins, surfaces | 2, 12, 13, 15, 17, 20 | accepted 2026-12-09 |
| P5 DOS, spectra, excited states, (hyper)polarizability | 10, 11, 18, 24 | M1–M6 implemented; M7 interface/acceptance and ROHF/spin-flip support complete. Spin-flip TDM/NTO are explicitly rejected by spin orthogonality; other defined metrics are supported. GAMESS-US/Firefly/BDF excitation files are read; CP2K remains open |
| P6 wavefunction/geometry tools, AdNDP, CDA, localization, aromaticity, EDA, CDFT, ETS-NOCV, periodic systems, formats | 6, 14, 16, 19, 21–23, 25, 26, 100, 200, 300, 1000 | complete; Gaussian/ORCA-dependent items on hold |
| P7 plots and 3D views | drawing | awaiting acceptance |
| P8 engineering | — | accepted 2026-12-12 |

## Results by area

| Area | Compared | Result |
|---|---|---|
| Readers, density and derivatives, overlap/dipole integrals, orbitals | 207663 values | 0 failures |
| Real-space functions 1–25, 44 at points | 198 files × 26 functions, 67470 values | 0 failures |
| Point report (1) | 514632 values | 0 failures |
| ESP at points | 2595 point values, 168 menu-1 values | 0 failures |
| Lines, planes, grids, cube files | 30 files; plane type 8 and ESP planes 12016 values | 0 failures |
| Integration of ρ, ∇²ρ, ESP | 198 / 198 / 93 files | pass except `Re2Cl82-.fchk` ∇²ρ (below) |
| Matrix-based population, composition, bond orders | 97 files, 33395 values | 0 failures |
| Charge output in the original's format | 43776 values; grid-based 799 | 0 failures |
| Grid-based charges, MBIS variants, FBO/LBO/IBSI, ESP fitting, LOBA, BOD/NAdO, NBO | subsets (below) | pass; NAdO energies/export added 2026-12-23 and round-trip tested |
| Grid processing (13) | 72 cases, 6393801 values | 0 failures |
| Weak interactions (20) | 32 cases, 26336476 values | 0 failures; 94 IGM `dg_inter` report-only |
| Fuzzy atomic space (15) | 122 cases, 38107 values | 0 failures; 48 report-only |
| Topology (2) | 111386 values; CPs and paths identical | 0 failures; near-nucleus CP properties report-only |
| Basins (17), AIM charges and DI | 43 cases, 23833754 values | 325 failures (H2O ∇²ρ, below); 94 report-only |
| Surfaces (12) | 26 cases, 1335005 values | 0 failures |
| P6 M1 structures, geometry, cells | 222 cases, 248634 values | 0 failures; 2 cases changed by a corrected bug |
| P6 M2–M4 menu 6, writers, orbital tools, localization, aromaticity, AdNDP, CDA, EDA, CDFT, ETS-NOCV | 461 cases, 7481867 values | 0 failures |
| P6 M5 periodic systems | 186 cases, 1968000 values; topology, basins, surfaces separately | 0 failures; 75 periodic CP reports undecided |
| P6 M6 writers, input generators, new readers, SCF monitor | 6073954 values | 0 failures |
| P6 M7 functions of 100/200/300/1000 | 130 cases, 10755995 values | 0 failures |
| P5 M5 complete hole-electron analysis (18 → 1) | 4-nitroaniline, uracil, O2 (made-up excitations), graphene (periodic) | 13 cases, 120 items within one unit of the last printed digit, including 20 kinds of cube files |
| P5 M1/M4/M5 excitation reader, TDM/NTO, Delta_r, dipole decomposition, IFCT/CTS, transition charges, major MO transitions, lambda, ghost-hunter and density polarization | Gaussian/ORCA/plain text; uracil NTO; 4-nitroaniline metrics | parser tests pass; NTO top-10 sum 1.000888; TDM max difference about 5e-9; Delta_r 2.739249 Bohr; IFCT/CTS, transition charges, major transitions, lambda, ghost-hunter and density polarization match reference; polarization values match and all three cubes are byte-identical |
| P5 GAMESS-US/Firefly excitation reader (18), 2026-12-29 | H2CO examples: TDM, NTO, Delta_r, lambda, major transitions, state dipoles, hole-electron indices | 14 cases, 20 items identical to the reference. The original cannot load the Firefly example (its `readgms` hits end-of-file), so it was given a copy with the missing line added. Unrestricted GAMESS-US: synthetic test only |
| P5 BDF excitation reader (18), 2026-12-29 | output fragments from the BDF manual; 4-nitroaniline rewritten in BDF format | parser tests pass; matches the reference when all coefficients are positive, and matches the Gaussian source with signs. The original loses the signs. No real BDF output file was available |
| P5 ROHF excitation analysis corrected 2026-12-29 | three synthetic O2 states with beta excitations into singly occupied orbitals; the original run on the same orbitals written as UHF | TDM, NTO, Delta_r, lambda, transition charges, state dipoles, hole-electron indices and natural orbitals: 80 items, 0 failures |
| P5 M1/M2 spectral readers and broadening | Gaussian/ORCA/plain text; NH3BF3 IR; 4-nitroaniline UV-Vis; Raman/VCD/ECD/ROA tables | 7 core cases, 51 assertions; IR and UV-Vis curves and discrete lines byte-identical to the original; Python end-to-end passes |
| P5 M1/M2 spectrum branches added 2026-12-27 | NMR (Gaussian/ORCA/BDF/CP2K/plain text), directional UV-Vis, weighted mixtures, individual contributions | NMR default/reference-shift curves and lines, directional UV-Vis, contribution columns and mixture curves byte-identical to the original; 19 spectrum core cases, 135 assertions; Python end-to-end passes |
| P5 M7 and ROHF/spin-flip support added 2026-12-27 | synthetic ROHF O2 and UHF O2 spin-flip excitations; CLI/Python/JSON/artifacts | 8 new core cases pass; Python direct API and CLI artifact parity pass; full CTest 139/139; API consistency 71 cases, 0 failures. No real ROHF/spin-flip reference input was available |
| P5 M3 DOS, PDOS/OPDOS, MO-PDOS, COHP, local DOS, PES (10) | 40 cases, 122 output files and screen blocks: closed/open shell, periodic, level files, Gaussian output | byte-identical, apart from columns of undefined fragments (uninitialized memory in the original) and corrected bugs |
| P5 M5 second part (18): dipole moments between all states, magnetic dipoles, excited-state natural orbitals, g factors | 21 cases | 19 cases agree within one unit of the last digit; 2 show corrected bugs of the original |
| P5 M6 (hyper)polarizability (24): Gaussian outputs, SOS, vectors, densities | 31 cases, 93 output files and screen blocks | 92 byte-identical, 1 cube within one unit of the last digit; corrected bugs excepted |
| User-defined functions (function 100), menu 2000, 1000 → 1303, 2026-12-29 | 9 molecules (closed/open shell, ROHF, post-HF, EDF core), periodic graphene; all functions, 17 functionals, 24 kinetic energy densities; 66 cases of menu 2000; function 100 in point report, integration, topology, basins, surfaces and fuzzy space | 1672 point sets: 1531 within one unit of the last printed digit; the rest are finite-difference noise, last-digit rounding, the PW91 correlation of libxc ([functionals.md](functionals.md)) or corrected bugs of the original ([list](user-functions.md#differences-from-the-original)). 1303 has a reference only for `alpha` = `p` |
| Plots (P7) | curve, contour, colour-filled and isosurface pictures saved by the original | agree by eye; see [viz.md](viz.md) |

Subsets not run on the full example set: grid-based charges (3 molecules), cMBIS/EMBIS/AEMBIS (H2, H2O, benzene),
grid-based orbital composition (benzene HOMO), FBO/LBO/IBSI (10 files), ESP fitting (16 cases), LOBA (7 molecules),
BOD/NAdO/AOM (5 molecules), NBO (the NBO examples).

## Known differences

- **Basins of ∇²ρ for H2O, 325 values (failures):** the same partition on the original's grid values agrees; the
  difference is the last digit of the ∇²ρ grid values. Accepted with P4.
- **∇²ρ integration of `Re2Cl82-.fchk`:** 4 accumulated values exceed the tolerance by 1.02–1.38 printed units;
  accumulation order matches, the last digit of the point values does not.
- **Rounding-level ties (report-only):** the original itself changes its choice with the thread count — LOBA (O2,
  benzene), AEMBIS beta sign, AdNDP candidates, symmetric basin representatives, grid extreme ties, NOCV cube sign.
- **Constrained MBIS/EMBIS:** residuals differ by about 1e-7; cMBIS constraints 41–43 do not converge in the original
  either.
- **Printed matrices:** last-digit rounding is report-only.
- **Bugs of the original** are corrected, not reproduced (project owner, 2026-12-05); the list with source lines is in
  `docs/plans/P6R_ledger/README.md`.

## Not implemented

- CP2K excitations in main function 18. ROHF and spin-flip metrics are implemented; spin-flip TDM/NTO
  are explicitly rejected because the ground-state transition density vanishes. The P5-M1 excitation and
  spectral readers, P5-M2 broadening, P5-M4 transition density matrix/NTO analysis and P5-M5
  Delta_r/electric-dipole/IFCT/CTS/transition-charge/major-MO-transition/lambda/ghost-hunter/hole-electron/density-polarization/transition-matrix/density-difference-CT
  analyses are implemented (`openmtf excitation`, `openmtf spectrum`), as are main functions 10 (`openmtf dos`) and 24 (`openmtf polar`; numbers and
  text files, no plots).
- On hold for new Gaussian/ORCA outputs: 100 → 18, NICS_ZZ (100 → 24, 25 → 4), ICSS (200 → 4, 25 → 3), NICS scans
  (25 → 13/14), CP2Kmate 2/4/5/7/8/9. No reference: dispersion of 21 → 4.
- Inside implemented menus: ESP fitting with external points, extra centers, dipole constraints, several conformers,
  Gaussian ESP data; AIM orbital composition 8 → 11; periodic EMBIS/AEMBIS (the original's branch is broken; refused).
- Drawing: band structures, STM maps, level diagrams; no GUI with menus.

Translated but not exercised by the examples: ROHF/U post-HF paths of FBO, QEq at its bounds and the indefinite QP
branch, Gasteiger with non-zero initial charges, open-shell NBO output, BOD modes 2 and 4. Line and grid references
exist for function 1 only; multithreaded runs of the original were not compared for topology, surfaces and fuzzy
space.
