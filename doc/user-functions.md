# User-defined real-space functions

[中文](user-functions.zh-CN.md)

Function 100 of Multiwfn is the "user-defined function", chosen by `iuserfunc` in `settings.ini`. In openMTF it is
`--func 100` with `--user N` (the same number), and its settings are given with `--user-par NAME=VALUE` (repeatable).

```
openmtf func water.fch --func 100 --user 1200 --user-par ked=5 --xyz 0 0 1
openmtf integrate water.fch --func 100 --user 1000 --user-par xc=84
openmtf grid water.fch --func 100 --user 98 --quality medium --cube dual.cub
openmtf topo water.fch --user 50 --func 100 --search 2 --search 3 --summary
openmtf surface water.fch --user 98 --mapped -1 --analyze
openmtf other water.fch --actions "moment=3:100:1200:ked=5|1"
```

```python
w.func(100, pts, user=1200, user_par={"ked": 5})     # also user_par=["ked=5"]
w.integrate(100, user=1000, user_par={"xc": 84})
```

It is accepted by `func`, `point-report`, `integrate`, `line`, `plane`, `grid`, `fuzzy`, `topo`, `basin` and `surface`
(in the last three, `--user` and `--user-par` come before the action that uses the function; `--mapped -1` maps it on a
surface). Actions of `openmtf other` that take a function accept `100:N[:NAME=VALUE...]`.

## Functions

| `--user` | Function |
|---|---|
| −3, −1 | cubic-spline / trilinear interpolation of a grid file (`grid`) |
| −2 | promolecular density |
| 1, 2 | α, β density |
| 3, 6, 9 | r²ρ; 4πr²ρ; shape function ρ/N |
| 4, 5 | Weizsäcker potential; Weizsäcker kinetic energy density |
| 7, 1204 | local temperature from G(r), or from the kinetic energy density `ked` (`uservar` = density cutoff) |
| 8 | average local ESP, V/ρ |
| 10, 11, −11 | potential energy density; energy density; energy density scaled by (virial ratio − 1) |
| 12, 14, 39 | nuclear attraction energy density; ESP of the electrons; ESP without nucleus `skipnuc` |
| 13, 17, 25, 35 | G/ρ; H/ρ; \|∇ρ\|/2ρ; \|V\|/G |
| 15, 16 | bond metallicity, dimensionless form |
| 18, 19, 20, 37 | RoSE; SEDD; DORI; strong covalent interaction index (SCI) |
| 21–23 | x, y, z electric dipole integrand |
| 24 | approximate linear response kernel (`--ref`, closed shell) |
| 26 | Thomas-Fermi kinetic energy density |
| 27, −27, 28, 29 | local electron affinity; local electron attachment energy; local Mulliken electronegativity; local hardness (virtual orbitals needed) |
| 30, 31, 32, 115 | ellipticity; η index; η − 1; stiffness |
| 33, 34 | potential acting on one electron (PAEM) from the pair density / from the XC potential |
| 36 | on-top pair density |
| 38 | angle between the second eigenvector of the density Hessian and the normal of `plane` |
| 40–47 | steric energy density, potential, charge, force; damped potential and its force; damped force; damped charge (`steric-add`, `steric-cutrho`, `steric-const`) |
| 49, 50, 51, 52 | relative Shannon entropy (`atomwfn`); Shannon entropy; Fisher and second Fisher information densities |
| 53, 54 | Ghosh entropy density with G(r) / G(r) − ∇²ρ/8 |
| 55, 56, 100 | ρ²; ρ³; ρ² |
| 57–59 | g₁, g₂, g₃ relative to the promolecule (`atomwfn`) |
| 60–62, 63–65, 66–67 | Pauli potential, force, charge; quantum potential, force, charge; electrostatic force, charge |
| 68, 69, −69, 110–113 | terms and totals of the SBL energy decomposition: energy, potential, force, charge |
| 70 | phase-space-defined Fisher information density |
| 71–74, 75–78 | x, y, z components and magnitude of the linear momentum density / the magnetic dipole moment density |
| 79, 80 | gradient norm and Laplacian of the energy density |
| 81–83, 84–86 | x, y, z components of K(r) / G(r) |
| 87–89, 90 | total, dynamic, nondynamic local electron correlation; FOD (natural orbitals or fractional occupations) |
| 91 | Δg_inter of the IGMH model between `frag1` and `frag2` |
| 92–94 | vdW, repulsion, dispersion potential (`probe`) |
| 95–98 | orbital-weighted f⁺, f⁻, f⁰, dual descriptor (`orbwei-delta`) |
| 99 | IRI |
| 101, 102, 103 | positive part, negative part of the ESP; magnitude of the electric field |
| 114, 1200–1203, 1210 | kinetic energy density `ked`: minus Weizsäcker; itself; minus Weizsäcker; minus G(r); absolute difference from G(r); its potential (`ked` = 3, 5, 7) |
| 116–118 | stress tensor stiffness, polarizability, ellipticity |
| 802–807, 812–817 | functions 2–7 of the LSB set and their reciprocals |
| 819, 820, 821 | USI; BNI; ρ^(4/3)/\|∇ρ\| |
| 900–902 | x, y, z |
| 910–914 | weight of atom `uservar`: Hirshfeld; Becke with two radius sets; LT1, LT2 |
| 999 | local Hartree-Fock exchange energy |
| 1000, 1100, 1101, 1102 | exchange-correlation energy density `xc`; its potential for closed shells, α, β electrons |
| 1303 | fractional derivative of the orbitals, order `alpha` with inner integer order `p` (0 or 1); replaces menu 1000 → 1303 |
| 10000 + N | standard function N |

Not available: −10 (test code of the original), 200 (random numbers), 48 (undefined in the original).

## Parameters

| Name | Default | Setting of the original |
|---|---|---|
| `uservar` | 0 | `uservar`; with `ked` also the divisor of an added Laplacian term |
| `ked` | 0 | `iKEDsel`, 1–24 |
| `xc` | 84 | `iDFTxcsel`: 0 LSDA-X, 1 B88, 2 PBE-X, 3 PW91-X, 30 VWN5, 31 P86, 32 LYP, 33 PW91-C, 34 PBE-C, 70 B97, 71 HCTH407, 80 SVWN5, 81 BP86, 82 BLYP, 83 BPW91, 84 PBE, 85 PW91 |
| `skipnuc` | 0 | `iskipnuc` |
| `special` | 0 | `ispecial`: 1 = strict definition of the Pauli and quantum potentials (needs `ked`) |
| `steric-add`, `steric-cutrho`, `steric-const` | 1e-4, 0, 0 | `steric_addminimal`, `steric_potcutrho`, `steric_potcons` |
| `orbwei-delta` | 0.1 | delta of the orbital-weighted functions (a.u.) |
| `plane` | — | `A,B,C`, normal of the plane of function 38 |
| `alpha`, `p` | 0, 1 | order and inner order of function 1303 |
| `probe` | 6 | `ivdwprobe` |
| `atomwfn` | — | folder of element wavefunctions (`C .wfn`, `Cl.wfn`, …) |
| `grid` | — | grid file of −1 and −3 |
| `frag1`, `frag2` | — | atom lists of function 91 |

The functionals are evaluated by libxc, see [functionals.md](functionals.md).

## Energetic information project (main menu 2000)

```
openmtf other water.fch --actions "energy-info=INFO,DENSITY[,scaled][|promol=DIR or |ref=FILE][|grid=GRID][|NAME=VALUE...]"
```

INFO: 1 Shannon entropy, 2 Fisher information, 3 alternative Fisher information, 4–6 the same relative to a reference state
(`promol`: the promolecule from a folder of element wavefunctions; `ref`: another wavefunction file).
DENSITY: 1 total energy, 2/−2 kinetic energy K(r)/G(r), 3 electrostatic, 4 exchange-correlation (`xc`), 5 Weizsäcker,
6 Pauli (`ked`), 7/−7 Fermionic quantum energy. `scaled` divides the energy density by its integral. With `grid` the grid
data are written to `ITA.cub`; otherwise the integral and its atomic contributions are printed. Where the energy density
is negative, the logarithms of 1, 3, 4 and 6 give NaN, as in the original. Python: `openmtf.other.energy_information`.

## Differences from the original

- 74 and 78 are magnitudes; the original returns their squares.
- 42, 43, 46, 47 include the EDF core density like the potential 41; the original leaves it out of the derivatives.
- 1100 with `xc` 0, 30, 80 (LDA) and 1101/1102 likewise: the original uses derivatives it never sets.
- 1303 for general `alpha`: the 2F2 arguments of the original lack a factor 1/2. openMTF evaluates the defining integral.
- 36, 46, 47 change global variables in the original, so its multithreaded results can be wrong at some points.
- `ked=21` (LG94) uses the 6th power of the reduced gradient; the original multiplies by 6.
- `energy-info` with the electrostatic density and a promolecular reference: the original uses the ESP of the molecule for
  the promolecule.
- 999: the original has relative errors of 3–5 × 10⁻⁸ from single-precision constants.
- The PW91 correlation (`xc` = 33, 83, 85) is that of libxc, which differs slightly ([functionals.md](functionals.md)).
- 1101 and 1102 are analytic; the original differentiates numerically.
