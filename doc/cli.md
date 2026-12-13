# Command line

[中文](cli.zh-CN.md)

The executable is `build/apps/openmtf/openmtf`. Called without arguments it prints its usage.

## General rules

- `<file>` is a wavefunction file unless stated otherwise: `.wfn`, `.wfx`, `.fch`/`.fchk`, `.molden`/`.molden.input`, `.mwfn`.
- Coordinates on the command line are in Bohr unless `--unit angstrom` is given. `gridproc` is the exception: its lengths are in Angstrom, as in the prompts of the original.
- Atom and orbital indices are 1-based.
- Lists are comma separated: `--orbitals 1,2`, `--frag1 1,3-5`.
- `--nthreads` sets the number of OpenMP threads; the default is 1, and 0 uses the number of physical cores. `OMP_NUM_THREADS` is not read.
- All stable commands accept `--json`, which prints the canonical JSON envelope with `schema_version`, input hash, parameters, units, result, report, and diagnostics. `--json-envelope` is an alias.
- `--json-legacy` prints the JSON shape used before P8-M7 for compatibility; it cannot be combined with `--json` or `--json-envelope`.
- Stable commands are registered in the command registry: `openmtf help <command>` prints their options from the registry, the tables below are generated from it, and a usage error (unknown option, missing or malformed value, missing required option) exits with status 2. In canonical JSON mode the error is also emitted as a `status="error"` envelope on stdout. `openmtf commands [--json]` lists all registered commands. In Python, `openmtf.run(command, path, **params)` runs a stable command and returns the same envelope as `--json`.
- Files are written to the current directory with the names the original uses, unless `--out` or `--cube` is given.

## Wavefunction information

```
openmtf info      <file> [--json | --json-envelope | --json-legacy] [--with-coef]
openmtf orthonorm <file> [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:info (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |
| `--with-coef` | flag |  |  |  | `with_coef` |

<!-- END GENERATED options:info -->

<!-- BEGIN GENERATED options:orthonorm (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:orthonorm -->

`info` prints the system summary (atoms, basis, orbitals, EDF). `--with-coef` includes the orbital coefficients. `orthonorm` prints the largest deviation of C S Cᵀ from the identity over the orbitals in the file.

## Density and orbitals at points

```
openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]
              [--orbitals i,j,...] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:point (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--xyz` | vec3 |  | per `--unit` |  | `points` |
| `--points-file` | string |  |  |  | CLI only |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--deriv` | integer 0/1/2 | `2` |  |  | `deriv` |
| `--orbitals` | int_list |  |  | 1-based | `orbitals` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:point -->

Prints the electron density, the alpha and beta densities and the spin density at each point; with `--deriv 1` also the gradient, with `--deriv 2` (default) also the Hessian. `--orbitals` adds the values of the listed orbitals. A points file holds one point per line, as `x y z` or `x,y,z`.

## Real-space functions at points

```
openmtf func <file> --func N (--xyz X Y Z | --points-file F) [--unit bohr|angstrom]
              [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:func (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--func` | integer, required |  |  |  | `func` |
| `--xyz` | vec3 |  | per `--unit` |  | `points` |
| `--points-file` | string |  |  |  | CLI only |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--esp-code` | enumeration libreta/old | `libreta` |  |  | `esp_code` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:func -->

`--func` is a Multiwfn real-space function:

| N | Function | N | Function |
|---|---|---|---|---|
| 1 | Electron density | 14 | RDG, promolecular |
| 2 | Gradient norm of the density | 15 | sign(λ₂)ρ |
| 3 | Laplacian of the density | 16 | sign(λ₂)ρ, promolecular |
| 4 | Orbital value (`--orbital k`) | 17 | Pair function |
| 5 | Spin density | 18 | Average local ionization energy |
| 6 | Hamiltonian kinetic energy density K(r) | 19 | Source function |
| 7 | Lagrangian kinetic energy density G(r) | 20 | Electron delocalization range (EDR) |
| 8 | ESP of the nuclei | 21 | Orbital overlap distance D(r) |
| 9 | Electron localization function (ELF) | 22 | Δg, promolecular |
| 10 | Localized orbital locator (LOL) | 23 | Δg, Hirshfeld |
| 11 | Local information entropy | 24 | Interaction region indicator (IRI) |
| 12 | Total ESP | 25 | vdW potential |
| 13 | Reduced density gradient (RDG) | 44 | Orbital density \|φ\|² (`--orbital k`) |

`--edr-d` is the length scale *d* of function 20. `--esp-code` selects which of the original's two ESP codes evaluates function 12 (`libreta` by default, as in Multiwfn main functions 3–5; `old` as in main function 1).

## Point report

```
openmtf point-report <file> (--xyz X Y Z [--unit bohr|angstrom] | --atom N) [--func N]
                     [--orbital k] [--alie-decomp] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:point-report (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--alie-decomp` | flag |  |  |  | `alie_decomp` |
| `--atom` | integer | `0` |  |  | `atom` |
| `--func` | integer | `1` |  |  | `func` |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--xyz` | vec3 |  | per `--unit` |  | `points` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:point-report -->

All properties at a point or at a nucleus, in the screen format of Multiwfn main function 1.

## Whole-space integration

```
openmtf integrate <file> --func N [--radpot 75] [--sphpot 434] [--radcut 10] [--per-atom] [--orbital k]
                  [--edr-d D] [--ref x,y,z[A]] [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf intgrid   <file> [--radpot 75] [--sphpot 434] [--radcut 10] [--out intpt.txt] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:intgrid (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--radpot` | integer | `75` |  |  | `radpot` |
| `--sphpot` | integer | `434` |  |  | `sphpot` |
| `--radcut` | real | `10` | bohr |  | `radcut` |
| `--out` | string |  |  |  | `out` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:intgrid -->

<!-- BEGIN GENERATED options:integrate (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--func` | integer, required |  |  |  | `func` |
| `--radpot` | integer | `75` |  |  | `radpot` |
| `--sphpot` | integer | `434` |  |  | `sphpot` |
| `--radcut` | real | `10` | bohr |  | `radcut` |
| `--per-atom` | flag |  |  |  | CLI only |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:integrate -->

`integrate` integrates a function over all space on the Becke grid; the atomic contributions are always printed (`--per-atom` is accepted for compatibility and changes nothing). `--orbital`, `--edr-d` and `--ref` are the parameters of functions 4/44, 20 and 17/19, as for `func`. `--radpot` and `--sphpot` are the numbers of radial and spherical points per atom, `--radcut` the radial cutoff in Bohr. `intgrid` writes the grid itself in the `intpt.txt` format of the original.

## Lines, planes, grids

```
openmtf line  <file> --func N (--atoms a,b [--aug 1.5] | --points x1,y1,z1,x2,y2,z2[A]) [--unit bohr|angstrom]
               [--npts N] [--out line.txt] [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf plane <file> --func N (--points "P1;P2;P3" | --atoms a,b,c | --axis xy|xz|yz --at V)
               [--unit bohr|angstrom] [--n 100,100] [--aug 4.5] [--parallel-atoms a,b,c --distance D --length L] [--out plane.txt]
               [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf grid  <file> --func N (--quality low|medium|high | --counts nx,ny,nz | --origin x,y,z --spacing d[,dy,dz] --n nx,ny,nz)
               [--unit bohr|angstrom] [--aug 6] [--cube out.cub] [--vti out.vti] [--vasp out.vasp] [--stats]
               [--lengths a,b,c] [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:line (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--func` | integer, required |  |  |  | `func` |
| `--atoms` | string |  |  |  | `atoms` |
| `--points` | string |  |  |  | `points` |
| `--aug` | real |  | bohr |  | `aug` |
| `--npts` | integer |  |  |  | `npts` |
| `--out` | string |  |  |  | `out` |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--esp-code` | enumeration libreta/old | `libreta` |  |  | `esp_code` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:line -->

<!-- BEGIN GENERATED options:plane (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--func` | integer, required |  |  |  | `func` |
| `--atoms` | string |  |  |  | `atoms` |
| `--points` | string |  |  |  | `points` |
| `--axis` | enumeration xy/xz/yz |  |  |  | `axis` |
| `--at` | string | `0` |  |  | `at` |
| `--parallel-atoms` | string |  |  |  | `parallel_atoms` |
| `--distance` | real | `0` | angstrom |  | `distance` |
| `--length` | real | `0` | angstrom |  | `length` |
| `--aug` | real |  | bohr |  | `aug` |
| `--n` | string | `100,100` |  |  | `n` |
| `--out` | string |  |  |  | `out` |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--esp-code` | enumeration libreta/old | `libreta` |  |  | `esp_code` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:plane -->

<!-- BEGIN GENERATED options:grid (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--func` | integer, required |  |  |  | `func` |
| `--quality` | enumeration low/medium/high |  |  |  | `quality` |
| `--counts` | string |  |  |  | `counts` |
| `--origin` | string |  |  |  | `origin` |
| `--spacing` | string |  |  |  | `spacing` |
| `--lengths` | string |  |  |  | `lengths` |
| `--n` | string |  |  |  | `n` |
| `--aug` | real | `6` | bohr |  | `aug` |
| `--cube` | string |  |  |  | `cube` |
| `--vti` | string |  |  |  | `vti` |
| `--vasp` | string |  |  |  | `vasp` |
| `--stats` | flag |  |  |  | CLI only |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--esp-code` | enumeration libreta/old | `libreta` |  |  | `esp_code` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:grid -->

- `line`: between two atoms (extended by `--aug` Bohr at both ends) or between two explicit points; a trailing `A` marks Angstrom.
- `plane`: defined by three points, three atoms, or a coordinate axis plane at a given value. `--n` is the number of points along the two axes.
- `grid`: a 3D grid defined by a quality, point counts, or an explicit origin, spacing and number of points. `--aug` extends the box around the molecule. `--stats` prints statistics of the values.
- Periodic systems (the file carries a cell): every function sums over the neighbouring cell images as the original does. For `grid`, `--quality` and `--spacing D` alone give grids along the cell vectors covering one cell (setgrid options 1-4 of the original); `--origin x,y,z --lengths a,b,c [--spacing D]` is option 9 (a zero length means the cell length). ESP is refused for periodic systems.

## Atomic charges

```
openmtf charge <file> --method M [--frag1 1,3-5] [--atmrad DIR] [--chg FILE] [--net-charge Q]
               [--eem-set 1-4] [--qeq-variant 1-3] [--eqeq] [--pbc-grid 1] [--pbc-spacing 0.2] [--atoms LIST] [--esp-type 1|2] [--fit-radii 1|2]
               [--mk-density D] [--mk-layers a,b,..] [--chelpg-spacing B] [--chelpg-extension B]
               [--resp-one-stage] [--resp-grid 1|2] [--resp-eqv 0|2] [--resp-eqv-file F] [--resp-chgcons-file F]
               [--cmbis-grid Q] [--cmbis-constraint N] [--cmbis-dblint] [--cmbis-plot FILE] [--cmbis-mpl]
               [--out FILE] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:charge (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--method` | integer 1/2/5/6/7/8/9/10/11/12/13/15/16/-16/17/18/19/20/21/22/23/24, required |  |  |  | `method` |
| `--frag1` | index_set |  |  | 1-based | `frag1` |
| `--atmrad` | string |  |  |  | `atmrad` |
| `--chg` | string |  |  |  | `chg` |
| `--net-charge` | real |  |  |  | `net_charge` |
| `--eem-set` | integer 1/2/3/4 | `2` |  |  | `eem_set` |
| `--qeq-variant` | integer 1/2/3 | `1` |  |  | `qeq_variant` |
| `--eqeq` | flag |  |  |  | `eqeq` |
| `--pbc-grid` | integer | `1` |  |  | `pbc_grid` |
| `--pbc-spacing` | real | `0.2` | bohr |  | `pbc_spacing` |
| `--atoms` | index_set |  |  | 1-based | `atoms` |
| `--esp-type` | integer 1/2 | `1` |  |  | `esp_type` |
| `--fit-radii` | integer 1/2 | `1` |  |  | `fit_radii` |
| `--mk-density` | real | `0` |  |  | `mk_density` |
| `--mk-layers` | string |  |  |  | `mk_layers` |
| `--chelpg-spacing` | real | `0` |  |  | `chelpg_spacing` |
| `--chelpg-extension` | real | `0` |  |  | `chelpg_extension` |
| `--resp-one-stage` | flag |  |  |  | `resp_one_stage` |
| `--resp-grid` | integer 1/2 | `1` |  |  | `resp_grid` |
| `--resp-eqv` | integer 0/2 | `2` |  |  | `resp_eqv` |
| `--resp-eqv-file` | string |  |  |  | `resp_eqv_file` |
| `--resp-chgcons-file` | string |  |  |  | `resp_chgcons_file` |
| `--cmbis-grid` | integer | `0` |  |  | `cmbis_grid` |
| `--cmbis-constraint` | integer | `0` |  |  | `cmbis_constraint` |
| `--cmbis-dblint` | flag |  |  |  | `cmbis_dblint` |
| `--cmbis-plot` | string |  |  |  | `cmbis_plot` |
| `--cmbis-mpl` | flag |  |  |  | `cmbis_mpl` |
| `--out` | string |  |  |  | CLI only |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:charge -->

`--method` is an option number of Multiwfn main menu 7. Implemented: `1 2 5 6 7 8 9 10 11 12 13 15 16 -16 17 18 19 20 21 22 23 24`.

| Method | Option |
|---|---|
| Mulliken | 5 |
| Löwdin | 6 |
| SCPA | 7 |
| Stout–Politzer | 8 |
| Bickelhaupt | 9 |
| CHELPG | 12 |
| MK | 13 |
| RESP | 18 |
| EEM | 17 |
| Gasteiger (PEOE) | 19 |
| MBIS | 20 |
| cMBIS (MBIS with atomic multipoles) | 21 |
| EMBIS | 22 |
| AEMBIS | 23 |
| QEq / EQeq | 24 |

`--frag1` defines a fragment, whose charge and population are reported. `--chg` writes the charges as a `.chg` file. The options from `--eem-set` to `--eqeq` belong to the structure-only methods 17, 19 and 24; `--esp-type` to `--chelpg-extension` to the ESP-fitting methods; `--resp-*` to RESP; `--cmbis-*` to cMBIS. Charges of the cMBIS family can also be written as `.mbis_mpl`, `.embis_mpl` or `.aembis_mpl` parameter files.

Periodic systems: 1, 16 and -16 run Hirshfeld on the uniform grid along the cell as the original does (`--pbc-spacing` is its spacing in Bohr; `--pbc-grid` only supports 1); 17 and 24 use 3D Ewald, 2D-corrected Ewald or the 1D lattice sum; 5-9 use the overlap matrix summed over the neighbouring cell images; 2, 10, 11, 12, 13 and 18 are refused as in the original. 15 and 20-23 are not implemented for periodic systems yet and report an error.

```
openmtf chgint <file.chg> --frag1 LIST --frag2 LIST [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:chgint (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--frag1` | index_set, required |  |  | 1-based | `frag1` |
| `--frag2` | index_set, required |  |  | 1-based | `frag2` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:chgint -->

Electrostatic interaction energy between two fragments of point charges read from a `.chg` file (menu 7, option −2).

## Orbital composition

```
openmtf orbcomp <file> --method M [--orbitals 1,2] [--loba-threshold P] [--mloba] [--frag1 ...] [--frag2 ...]
                [--atmrad DIR] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:orbcomp (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--method` | integer 1/2/3/4/5/6/8/9/10/100, required |  |  |  | `method` |
| `--orbitals` | int_list |  |  | 1-based | `orbitals` |
| `--loba-threshold` | real | `50` |  |  | `loba_threshold` |
| `--mloba` | flag |  |  |  | `mloba` |
| `--frag1` | index_set |  |  | 1-based | `frag1` |
| `--frag2` | index_set |  |  | 1-based | `frag2` |
| `--atmrad` | string |  |  |  | `atmrad` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:orbcomp -->

`--method` is an option number of Multiwfn main menu 8: `1 2 3 4 5 6 8 9 10 100`. Methods 1, 2 and 3 are the matrix-based composition analyses, 4, 5 and 6 are the fragment-based ones. Method `100` is the LOBA oxidation-state analysis, with `--loba-threshold` as the percentage threshold and `--mloba` for mLOBA.

## Bond orders and atomic overlap matrices

```
openmtf bondorder <file> --method M [--atoms ...] [--bod-mode 1-4] [--bod-file F] [--ibsi-grid 1-5] [--ibsi-igm 1|2|-1]
                  [--orbital K] [--out bndmat.txt] [--mcbo-type 0|1|2] [--frag1 ...] [--frag2 ...] [--pbc-spacing S]
                  [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf aom <file> [--out AOM.txt] [--pbc-spacing S] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:aom (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--out` | string |  |  |  | `out` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--pbc-spacing` | real | `0.0` | bohr |  | `pbc_spacing` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:aom -->

<!-- BEGIN GENERATED options:bondorder (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--method` | integer 1/2/3/4/5/6/7/8/10/11/20, required |  |  |  | `method` |
| `--atoms` | index_set |  |  | 1-based | `atoms` |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--bod-mode` | integer 1/2/3/4 | `1` |  |  | `bod_mode` |
| `--bod-file` | string |  |  |  | `bod_file` |
| `--ibsi-grid` | integer 1/2/3/4/5 | `2` |  |  | `ibsi_grid` |
| `--ibsi-igm` | integer | `0` |  |  | `ibsi_igm` |
| `--mcbo-type` | integer 0/1/2 | `0` |  |  | `mcbo_type` |
| `--frag1` | index_set |  |  | 1-based | `frag1` |
| `--frag2` | index_set |  |  | 1-based | `frag2` |
| `--pbc-spacing` | real |  | bohr |  | `pbc_spacing` |
| `--out` | string |  |  |  | CLI only |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:bondorder -->

`--method` is an option number of Multiwfn main menu 9: `1 2 3 4 5 6 7 8 10 11 20`.

| Method | Option |
|---|---|
| Mayer | 1 |
| Wiberg | 3 |
| Mulliken | 4 |
| Per-orbital two-center Mulliken bond order | 5 |
| Fuzzy bond order (FBO) | 7 |
| Laplacian bond order (LBO) | 8 |
| Intrinsic bond strength index (IBSI) | 10 |
| BOD / NAdO analysis | 20 |

`--bod-mode` and `--bod-file` belong to method 20, `--ibsi-grid` and `--ibsi-igm` to method 10. `aom` writes the atomic overlap matrices of the occupied orbitals (`AOM.txt`, main function 15, option 3).

## NBO output

```
openmtf nbo <NBO-output> [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:nbo (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:nbo -->

Reads an NBO output file and reports the NAO analysis (NAO populations, NAO/MO and NAO/NAO matrices).

## Weak interactions

```
openmtf weak   <file> --option 1|2|4|5 [--grid-quality 1-3] [--scatter] [--cubes] [--set-within lo,hi,v]
               [--set-outside lo,hi,v] [--restore] [--screen-covalent] [--f2-range lo,hi] [--nthreads N]
               [--json | --json-envelope | --json-legacy]
openmtf igm    <file> --type 1|-1|2 --frag LIST [--frag LIST ...] [--sl2r 1|2] [--grid-quality 1-3] [--vdwscl S]
               [--screen-intra lo,hi] [--set-dg lo,hi,v] [--set-dginter lo,hi,v] [--scatter] [--cubes]
               [--pairs i,j] [--pair-grid 1-5] [--pdb] [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf vdwpot <file> [--probe Z] [--grid-quality 1-3] [--cubes] [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf aigm   <traj.xyz> --type 1|-1 --frag LIST --frag LIST [...] [--frames first,last] [--grid-quality 1-3]
               [--vdwscl S] [--scatter] [--cubes] [--avgrdg] [--tfi] [--std] [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf anci   <traj.xyz> [--frames first,last] [--grid-quality 1-3] [--scatter] [--cubes] [--tfi] [--avgdens]
               [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:aigm (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--type` | integer, required |  |  |  | `type` |
| `--frag` | string |  |  |  | `frag` |
| `--frames` | string |  |  |  | `frames` |
| `--grid-quality` | integer | `1` |  |  | `grid_quality` |
| `--vdwscl` | real | `2` |  |  | `vdwscl` |
| `--scatter` | flag |  |  |  | `scatter` |
| `--cubes` | flag |  |  |  | `cubes` |
| `--avgrdg` | flag |  |  |  | `avgrdg` |
| `--tfi` | flag |  |  |  | `tfi` |
| `--std` | flag |  |  |  | `std` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:aigm -->

<!-- BEGIN GENERATED options:anci (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--frames` | string |  |  |  | `frames` |
| `--grid-quality` | integer | `1` |  |  | `grid_quality` |
| `--scatter` | flag |  |  |  | `scatter` |
| `--cubes` | flag |  |  |  | `cubes` |
| `--tfi` | flag |  |  |  | `tfi` |
| `--avgdens` | flag |  |  |  | `avgdens` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:anci -->

<!-- BEGIN GENERATED options:vdwpot (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--probe` | integer | `6` |  | 1-based | `probe` |
| `--grid-quality` | integer | `1` |  |  | `grid_quality` |
| `--cubes` | flag |  |  |  | `cubes` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:vdwpot -->

<!-- BEGIN GENERATED options:weak (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--option` | integer 1/2/4/5, required |  |  |  | `option` |
| `--grid-quality` | integer | `1` |  |  | `grid_quality` |
| `--scatter` | flag |  |  |  | `scatter` |
| `--cubes` | flag |  |  |  | `cubes` |
| `--set-within` | string |  |  |  | `set_within` |
| `--set-outside` | string |  |  |  | `set_outside` |
| `--restore` | flag |  |  |  | `restore` |
| `--screen-covalent` | flag |  |  |  | `screen_covalent` |
| `--f2-range` | string |  |  |  | `f2_range` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:weak -->

<!-- BEGIN GENERATED options:igm (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--type` | integer 1/-1/2 | `1` |  |  | `type` |
| `--frag` | string, required |  |  |  | `frag` |
| `--sl2r` | integer | `0` |  |  | `sl2r` |
| `--grid-quality` | integer | `1` |  |  | `grid_quality` |
| `--vdwscl` | real | `0` |  |  | `vdwscl` |
| `--screen-intra` | string |  |  |  | `screen_intra` |
| `--set-dg` | string |  |  |  | `set_dg` |
| `--set-dginter` | string |  |  |  | `set_dginter` |
| `--scatter` | flag |  |  |  | `scatter` |
| `--cubes` | flag |  |  |  | `cubes` |
| `--pairs` | string |  |  |  | `pairs` |
| `--pair-grid` | integer | `2` |  |  | `pair_grid` |
| `--pdb` | flag |  |  |  | `pdb` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:igm -->

These correspond to Multiwfn main function 20. `--grid-quality 1|2|3` is Multiwfn's low, medium and high grid.

| Command | Option | Analysis |
|---|---|---|
| `weak` | 1 | NCI: sign(λ₂)ρ and RDG |
| `weak` | 2 | Promolecular NCI |
| `weak` | 4 | IRI |
| `weak` | 5 | DORI |
| `anci` | 3 | aNCI over trajectory frames |
| `vdwpot` | 6 | vdW potential of a probe atom (`--probe`, element number) |
| `igm` | 10 / −10 / 11 | IGM (`--type 1`), mIGM (`-1`), IGMH (`2`) |
| `aigm` | 12 / −12 | aIGM (`--type 1`), amIGM (`-1`) |

`--scatter` writes the scatter points to `output.txt`. `--cubes` writes cube files: `func1.cub` and `func2.cub` for `weak`; `sl2r.cub`, `dg_inter.cub` and the other grids of the analysis for `igm`; `repul.cub`, `disp.cub` and `vdW.cub` for `vdwpot`; averaged grids for `aigm` and `anci`. The `--set-*`, `--screen-*` and `--restore` options change function values in ranges of sign(λ₂)ρ, as the post-processing menu of the original does.

## Grid processing

```
openmtf gridproc <grid-file> --option 0-20 [--value V] [--value2 V] [--range a,b] [--range2 a,b] [--file2 F]
                 [--calc 1-22] [--var X|Y|Z] [--atoms LIST] [--frag1 LIST] [--frag2 LIST] [--points 9 numbers]
                 [--tol T] [--no-project] [--region 0-3] [--vrange a,b] [--cyl 7 numbers] [--sphere 4 numbers]
                 [--dir X|Y|Z] [--interp curve,pos] [--fractions a,b,c] [--wrap] [--dup n1,n2,n3] [--dup-atoms]
                 [--export out.cub] [--vasp-second] [--chg-density] [--locpot-esp] [--locpot-au]
                 [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:gridproc (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--option` | integer 0/1/2/3/4/5/6/7/8/9/10/11/12/13/14/15/16/17/18/19/20, required |  |  |  | `option` |
| `--value` | real |  |  |  | `value` |
| `--value2` | real |  |  |  | `value2` |
| `--range` | string |  |  |  | `range` |
| `--range2` | string |  |  |  | `range2` |
| `--file2` | string |  |  |  | `file2` |
| `--calc` | integer |  |  |  | `calc` |
| `--var` | string | `X` |  |  | `var` |
| `--atoms` | index_set |  |  | 1-based | `atoms` |
| `--frag1` | index_set |  |  | 1-based | `frag1` |
| `--frag2` | index_set |  |  | 1-based | `frag2` |
| `--points` | string |  |  |  | `points` |
| `--tol` | real | `0` |  |  | `tol` |
| `--no-project` | flag |  |  |  | `no_project` |
| `--region` | integer | `0` |  |  | `region` |
| `--vrange` | string |  |  |  | `vrange` |
| `--cyl` | string |  |  |  | `cyl` |
| `--sphere` | string |  |  |  | `sphere` |
| `--dir` | string | `Z` |  |  | `dir` |
| `--interp` | string |  |  |  | `interp` |
| `--fractions` | string |  |  |  | `fractions` |
| `--wrap` | flag |  |  |  | `wrap` |
| `--dup` | string |  |  |  | `dup` |
| `--dup-atoms` | flag |  |  |  | `dup_atoms` |
| `--export` | string |  |  |  | `export` |
| `--vasp-second` | flag |  |  |  | `vasp_second` |
| `--chg-density` | flag |  |  |  | `chg_density` |
| `--locpot-esp` | flag |  |  |  | `locpot_esp` |
| `--locpot-au` | flag |  |  |  | `locpot_au` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:gridproc -->

The operations of Multiwfn main function 13 on a grid file (cube, .grd, .vti, .dx, CHGCAR/CHG/ELFCAR/LOCPOT; `--vasp-second`, `--chg-density`, `--locpot-esp` and `--locpot-au` answer the original's questions for VASP files). Each option takes the inputs the original asks for; the complete list per option is in the comments of `cpp/include/openmtf/gridproc.hpp`.

| Option | Operation |
|---|---|
| 0 | Export the grid as a cube file (`--export`, required for this option) |
| 1 | All points to `output.txt` (Angstrom) |
| 2, 3, 4 | Points of the XY, YZ or XZ plane closest to a given position |
| 5, 6, 7 | Average of the XY, YZ or XZ planes within a range |
| 8, 9 | Projection onto a plane through three atoms (8) or three points (9) |
| 10 | Points with a value in a range |
| 11 | Grid-data calculation, sub-options 1–22 (`--calc`) |
| 12 | Values of a second grid at points whose value is within a deviation of a given value |
| 13 | Set points outside (or inside) a multiple of the vdW radius of given atoms |
| 14 | Set points outside the overlap region of two fragments |
| 15 | Set values in a range |
| 16 | Scale a range of values to a new range |
| 17 | Statistics, of all points or of a rectangle, cylinder or sphere (`--region`) |
| 18 | Integral curves along X, Y or Z |
| 19 | Translate the grid by fractions of the box |
| 20 | Duplicate the grid |

The screen lines that carry values are printed to standard output. The files the original writes (`output.txt`, `grid.xyz`, `intcurve.txt`, `locintcurve.txt`, `pleavgcurve.txt`) go to the current directory. `--export PATH` additionally writes the grid as a cube file after the operation.

## Topology analysis

```
openmtf topo <file> [actions ...] [--nthreads N] [--json | --json-envelope | --json-legacy]
             actions: --func N --orbital k --iri-type 1|2 --set name=value --restore-defaults
             --search-atoms LIST --search-frags L1 L2 --search 2|3|4|5 --start x,y,z[,A] --start-atoms i[,j]
             --start-file F --sphere center|all|LIST --paths 8|9 --summary --cp-summary b|a --cps-full --cps-txt
             --load-cps F --add-cp x,y,z,type --delete-cps MODE[:ARGS] --cpprop N --paths-summary --path-detail N
             --delete-paths LIST|0 --paths-txt --load-paths F --retain L1 L2 y|n --bpcp --surfaces N --surpath N
             --shannon LIST --curvature P DIR --measure SPEC
```

<!-- BEGIN GENERATED options:topo (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--func` | integer |  |  |  | `func` |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--iri-type` | integer |  |  |  | `iri_type` |
| `--set` | string |  |  |  | `set` |
| `--restore-defaults` | flag |  |  |  | `restore_defaults` |
| `--search-atoms` | index_set |  |  | 1-based | `search_atoms` |
| `--search-frags` | string |  |  |  | `search_frags` |
| `--search` | integer 2/3/4/5 |  |  |  | `search` |
| `--start` | string |  |  |  | `start` |
| `--start-atoms` | index_set |  |  | 1-based | `start_atoms` |
| `--start-file` | string |  |  |  | `start_file` |
| `--sphere` | string |  |  |  | `sphere` |
| `--paths` | integer |  |  |  | `paths` |
| `--summary` | flag |  |  |  | `summary` |
| `--cp-summary` | string |  |  |  | `cp_summary` |
| `--cps-full` | flag |  |  |  | `cps_full` |
| `--cps-txt` | flag |  |  |  | `cps_txt` |
| `--load-cps` | string |  |  |  | `load_cps` |
| `--add-cp` | string |  |  |  | `add_cp` |
| `--delete-cps` | string |  |  |  | `delete_cps` |
| `--cpprop` | integer |  |  |  | `cpprop` |
| `--paths-summary` | flag |  |  |  | `paths_summary` |
| `--path-detail` | integer |  |  |  | `path_detail` |
| `--delete-paths` | string |  |  |  | `delete_paths` |
| `--paths-txt` | flag |  |  |  | `paths_txt` |
| `--load-paths` | string |  |  |  | `load_paths` |
| `--retain` | string |  |  |  | `retain` |
| `--bpcp` | flag |  |  |  | `bpcp` |
| `--surfaces` | integer |  |  |  | `surfaces` |
| `--surpath` | integer |  |  |  | `surpath` |
| `--shannon` | index_set |  |  | 1-based | `shannon` |
| `--curvature` | string |  |  |  | `curvature` |
| `--measure` | string |  |  |  | `measure` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:topo -->

Multiwfn main function 2. The options are the actions of the original's menus, run in the order given; each may be repeated (`--search 2 --search 3`). The help of each action (`openmtf help topo`) gives its menu entry. The screen text is printed after the last action. Files written by the actions (`CPs.txt`, `paths.txt`, `CPprop.txt`, `bpcp.txt`, `surpath.txt`) go to the current directory; a later action reads a file an earlier one wrote (`--cps-txt ... --load-cps CPs.txt`). `--json` prints the report, the files written, the critical points (`cps`: type and coordinates in Bohr) and `num_paths`.

In Python, `openmtf.run("topo", path, search=2, summary=True)` runs the keywords in their order; repeated actions are given as `steps=[("search", 2), ("search", 3), ("summary", True)]`.

## Basin analysis

```
openmtf basin <file> [actions ...] [--nthreads N] [--json | --json-envelope | --json-legacy]
              actions: --method 1|2|3 --minima --clus-value PCT --clus-dist N --lowval 1|2|3 --orbital k
              --grid-mode 1-8|11 --grid-ext 1:D|2:S|3:ISO --spacing D --counts nx,ny,nz --origin x,y,z --step dx,dy,dz
              --center x,y,z|aI[,aJ] --lengths a,b,c --gen FUNC --regen --load --cluster LIST --info --info-nosort
              --measure SPEC --attfile 1-4 --cubes a|LIST:IGRID|b:MONO:DI|c:LIST:VAL --export
              --integrate FUNC|0|-1:F.cub --multipoles N|-1|-2 --lidi 1|2[:y] --bom 1|2 --aom 1|2 --mixed TYPE:FUNC
              --mixed-multipoles [y] --extbasin A:B[,A:B]|none --help-helv LIST[:ELF:RHO] --orbcomp Q[;Q...]
              --elf-labels --centers-from basinana.txt --aim-charges QUALITY [--chg] --aim-di QUALITY
```

<!-- BEGIN GENERATED options:basin (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--method` | integer |  |  |  | `method` |
| `--minima` | flag |  |  |  | `minima` |
| `--clus-value` | real |  |  |  | `clus_value` |
| `--clus-dist` | integer |  |  |  | `clus_dist` |
| `--lowval` | integer |  |  |  | `lowval` |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--grid-mode` | integer |  |  |  | `grid_mode` |
| `--grid-ext` | string |  |  |  | `grid_ext` |
| `--spacing` | real |  |  |  | `spacing` |
| `--counts` | string |  |  |  | `counts` |
| `--origin` | string |  |  |  | `origin` |
| `--step` | string |  |  |  | `step` |
| `--center` | string |  |  |  | `center` |
| `--lengths` | string |  |  |  | `lengths` |
| `--gen` | integer |  |  |  | `gen` |
| `--regen` | flag |  |  |  | `regen` |
| `--load` | flag |  |  |  | `load` |
| `--cluster` | index_set |  |  | 1-based | `cluster` |
| `--info` | flag |  |  |  | `info` |
| `--info-nosort` | flag |  |  |  | `info_nosort` |
| `--measure` | string |  |  |  | `measure` |
| `--attfile` | integer 1/2/3/4 |  |  |  | `attfile` |
| `--cubes` | string |  |  |  | `cubes` |
| `--export` | flag |  |  |  | `export` |
| `--integrate` | string |  |  |  | `integrate` |
| `--multipoles` | string |  |  |  | `multipoles` |
| `--lidi` | string |  |  |  | `lidi` |
| `--bom` | integer |  |  |  | `bom` |
| `--aom` | integer |  |  |  | `aom` |
| `--mixed` | string |  |  |  | `mixed` |
| `--mixed-multipoles` | enumeration y |  |  |  | `mixed_multipoles` |
| `--extbasin` | string |  |  |  | `extbasin` |
| `--help-helv` | string |  |  |  | `help_helv` |
| `--orbcomp` | string |  |  |  | `orbcomp` |
| `--elf-labels` | flag |  |  |  | `elf_labels` |
| `--centers-from` | string |  |  |  | `centers_from` |
| `--aim-charges` | integer |  |  |  | `aim_charges` |
| `--chg` | flag |  |  |  | `chg` |
| `--aim-di` | integer |  |  |  | `aim_di` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:basin -->

Multiwfn main function 17 (and 7 → 14, 9 → 12 for `--aim-charges` and `--aim-di`). The input may be a wavefunction or a cube file (grid data; `--regen` generates the basins from it). As for `topo`, the options are actions run in the order given. Files (`basinana.txt`, `basinana.cub`, `LIDI.txt`, `BOM.txt`, `AOM.txt`, `multipole.txt`, `atom_moment.txt`, `attractors.*`, `basin*.cub`, `orbcomp.txt`, `<name>.chg`) go to the current directory; `--load` reads the `basinana.txt` and `basinana.cub` of an earlier `--export` (of the same run or of the folder). `--chg` must follow `--aim-charges` directly. `--json` adds the function, the attractors and the grid.

## Surface analysis

```
openmtf surface <file> [actions ...] [--nthreads N] [--json | --json-envelope | --json-legacy]
                actions: --orbital k --surface 1:ISO|2:FUNC:ISO|5:LIST|6:LIST|10:CUBE:ISO --mapped N[:ARG]
                --spacing D --vdw-scale S --toggle-elim [CRIT] --nbisec N --analyze --analyze-nomap --surf-cube
                --extrema-txt --extrema-pdb --discard-min lo,hi|d --discard-max lo,hi|d --vtx-pdb [S]
                --vtx-pdb-conect [S] --vtx-txt --vtx-pqr --area-range FRAG;lo,hi;n[;unit] --dist SPEC
                --atom-props [y] --frag-props LIST[:y] --mapfunc-cube --extreme-area type,index,crit --surf-basins
                --tri-pdb --discard-ext T:LIST --merge-ext T:LIST --contact-in LIST[:EL] --contact-out LIST[:EL]
                --contacts [files] --element-contacts
```

<!-- BEGIN GENERATED options:surface (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--surface` | string |  |  |  | `surface` |
| `--mapped` | string |  |  |  | `mapped` |
| `--spacing` | real |  |  |  | `spacing` |
| `--vdw-scale` | real |  |  |  | `vdw_scale` |
| `--toggle-elim` | real |  |  |  | `toggle_elim` |
| `--nbisec` | integer |  |  |  | `nbisec` |
| `--analyze` | flag |  |  |  | `analyze` |
| `--analyze-nomap` | flag |  |  |  | `analyze_nomap` |
| `--surf-cube` | flag |  |  |  | `surf_cube` |
| `--extrema-txt` | flag |  |  |  | `extrema_txt` |
| `--extrema-pdb` | flag |  |  |  | `extrema_pdb` |
| `--discard-min` | string |  |  |  | `discard_min` |
| `--discard-max` | string |  |  |  | `discard_max` |
| `--vtx-pdb` | real |  |  |  | `vtx_pdb` |
| `--vtx-pdb-conect` | real |  |  |  | `vtx_pdb_conect` |
| `--vtx-txt` | flag |  |  |  | `vtx_txt` |
| `--vtx-pqr` | flag |  |  |  | `vtx_pqr` |
| `--area-range` | string |  |  |  | `area_range` |
| `--dist` | string |  |  |  | `dist` |
| `--atom-props` | string |  |  |  | `atom_props` |
| `--frag-props` | string |  |  |  | `frag_props` |
| `--mapfunc-cube` | flag |  |  |  | `mapfunc_cube` |
| `--extreme-area` | string |  |  |  | `extreme_area` |
| `--surf-basins` | flag |  |  |  | `surf_basins` |
| `--tri-pdb` | flag |  |  |  | `tri_pdb` |
| `--discard-ext` | string |  |  |  | `discard_ext` |
| `--merge-ext` | string |  |  |  | `merge_ext` |
| `--contact-in` | string |  |  |  | `contact_in` |
| `--contact-out` | string |  |  |  | `contact_out` |
| `--contacts` | string |  |  |  | `contacts` |
| `--element-contacts` | flag |  |  |  | `element_contacts` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:surface -->

Multiwfn main function 12. The options are actions run in the order given (definition and settings, then `--analyze`, then post-processing). Options shown with `[value]` take the value only if the next argument does not start with `--`. Files (`surf.cub`, `surfanalysis.txt/.pdb`, `vtx.*`, `extrema.pqr`, `locsurf.pqr`, `mapfunc.cub`, `selsurf.pqr`, `surfbasin.pdb`, `tri.pdb`, fingerprint files) go to the current directory. `--json` adds the number of vertices and triangles, the area (Bohr²) and the volume (Bohr³).

## Geometry and wavefunction sessions

```
openmtf geom <file> [actions ...] [--nthreads N] [--json | --json-envelope | --json-legacy]
                --export-xyz F --export-pdb F --export-cif F --mpp --size --size-pdb --ring --fragdist
                --restore --point-report --displace SPEC --translate --center --rotate --apply-matrix --align
                --mirror --invert --plane --scale --reorder --add-atom --supercell --whole --scale-cell --wrap
                --translate-axes --center-cell --extract --set-cell --orthocell --slab --hetero --distmap
                --free-region --cavity --homa --eda-ff --mcvol --primcell --transform-cell --boundary --swap-axes
                --remove --crop --connect --avgbond --bla --props --connmat
openmtf modwfn <file> [actions ...] [--nthreads N] [--json | --json-envelope | --json-legacy]
                --keep-atoms --drop-atoms --swap-gtf --gtf-center --gtf-type --gtf-exp --gtf-coef --set-coef
                --fod --occ --orbtype --energy --swap-orb --ene-occ --translate --translate-dup --rotate-xyz
                --zero-inner --irrep --invert --split-spin --aufbau --ab-overlap --orb-centroid --biortho --orbloc
                --promol-wfn --eda-sbl --hf-energy --gtf-eri --orb-eri --orb-as-basis --frag-nucatt --swap-occ-ene
                --edf-info --sanity --multipole --atm-bond-dip --coul-exc --orb-corres --intermol-ovlp --combine
                --orb-int --fch-no --lowdin-occ --orb-energy --fock-export --export-xyz F --write-wfn F --write-fch F
                --write-mwfn F --list-gtf --list-basis --list-orb --orb --fock --cmat --pmat --intmat
```

<!-- BEGIN GENERATED options:geom (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--export-xyz` | string |  |  |  | `export_xyz` |
| `--export-pdb` | string |  |  |  | `export_pdb` |
| `--export-cif` | string |  |  |  | `export_cif` |
| `--mpp` | string |  |  |  | `mpp` |
| `--size` | flag |  |  |  | `size` |
| `--size-pdb` | flag |  |  |  | `size_pdb` |
| `--ring` | string |  |  |  | `ring` |
| `--fragdist` | string |  |  |  | `fragdist` |
| `--restore` | flag |  |  |  | `restore` |
| `--point-report` | string |  |  |  | `point_report` |
| `--displace` | string |  |  |  | `displace` |
| `--translate` | string |  |  |  | `translate` |
| `--center` | string |  |  |  | `center` |
| `--rotate` | string |  |  |  | `rotate` |
| `--apply-matrix` | string |  |  |  | `apply_matrix` |
| `--align` | string |  |  |  | `align` |
| `--mirror` | string |  |  |  | `mirror` |
| `--invert` | string |  |  |  | `invert` |
| `--plane` | string |  |  |  | `plane` |
| `--scale` | string |  |  |  | `scale` |
| `--reorder` | string |  |  |  | `reorder` |
| `--add-atom` | string |  |  |  | `add_atom` |
| `--supercell` | string |  |  |  | `supercell` |
| `--whole` | flag |  |  |  | `whole` |
| `--scale-cell` | string |  |  |  | `scale_cell` |
| `--wrap` | flag |  |  |  | `wrap` |
| `--translate-axes` | string |  |  |  | `translate_axes` |
| `--center-cell` | string |  |  |  | `center_cell` |
| `--extract` | string |  |  |  | `extract` |
| `--set-cell` | string |  |  |  | `set_cell` |
| `--orthocell` | string |  |  |  | `orthocell` |
| `--slab` | string |  |  |  | `slab` |
| `--hetero` | string |  |  |  | `hetero` |
| `--distmap` | string |  |  |  | `distmap` |
| `--free-region` | string |  |  |  | `free_region` |
| `--cavity` | string |  |  |  | `cavity` |
| `--homa` | string |  |  |  | `homa` |
| `--eda-ff` | string |  |  |  | `eda_ff` |
| `--mcvol` | string |  |  |  | `mcvol` |
| `--primcell` | string |  |  |  | `primcell` |
| `--transform-cell` | string |  |  |  | `transform_cell` |
| `--boundary` | flag |  |  |  | `boundary` |
| `--swap-axes` | string |  |  |  | `swap_axes` |
| `--remove` | string |  |  |  | `remove` |
| `--crop` | string |  |  |  | `crop` |
| `--connect` | string |  |  |  | `connect` |
| `--avgbond` | string |  |  |  | `avgbond` |
| `--bla` | string |  |  |  | `bla` |
| `--props` | string |  |  |  | `props` |
| `--connmat` | flag |  |  |  | `connmat` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:geom -->

<!-- BEGIN GENERATED options:modwfn (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--keep-atoms` | string |  |  |  | `keep_atoms` |
| `--drop-atoms` | string |  |  |  | `drop_atoms` |
| `--swap-gtf` | string |  |  |  | `swap_gtf` |
| `--gtf-center` | string |  |  |  | `gtf_center` |
| `--gtf-type` | string |  |  |  | `gtf_type` |
| `--gtf-exp` | string |  |  |  | `gtf_exp` |
| `--gtf-coef` | string |  |  |  | `gtf_coef` |
| `--set-coef` | string |  |  |  | `set_coef` |
| `--fod` | flag |  |  |  | `fod` |
| `--occ` | string |  |  |  | `occ` |
| `--orbtype` | string |  |  |  | `orbtype` |
| `--energy` | string |  |  |  | `energy` |
| `--swap-orb` | string |  |  |  | `swap_orb` |
| `--ene-occ` | string |  |  |  | `ene_occ` |
| `--translate` | string |  |  |  | `translate` |
| `--translate-dup` | string |  |  |  | `translate_dup` |
| `--rotate-xyz` | string |  |  |  | `rotate_xyz` |
| `--zero-inner` | flag |  |  |  | `zero_inner` |
| `--irrep` | string |  |  |  | `irrep` |
| `--invert` | string |  |  |  | `invert` |
| `--split-spin` | flag |  |  |  | `split_spin` |
| `--aufbau` | flag |  |  |  | `aufbau` |
| `--ab-overlap` | string |  |  |  | `ab_overlap` |
| `--orb-centroid` | string |  |  |  | `orb_centroid` |
| `--biortho` | string |  |  |  | `biortho` |
| `--orbloc` | string |  |  |  | `orbloc` |
| `--promol-wfn` | string |  |  |  | `promol_wfn` |
| `--eda-sbl` | string |  |  |  | `eda_sbl` |
| `--hf-energy` | flag |  |  |  | `hf_energy` |
| `--gtf-eri` | string |  |  |  | `gtf_eri` |
| `--orb-eri` | string |  |  |  | `orb_eri` |
| `--orb-as-basis` | string |  |  |  | `orb_as_basis` |
| `--frag-nucatt` | string |  |  |  | `frag_nucatt` |
| `--swap-occ-ene` | flag |  |  |  | `swap_occ_ene` |
| `--edf-info` | flag |  |  |  | `edf_info` |
| `--sanity` | string |  |  |  | `sanity` |
| `--multipole` | flag |  |  |  | `multipole` |
| `--atm-bond-dip` | string |  |  |  | `atm_bond_dip` |
| `--coul-exc` | string |  |  |  | `coul_exc` |
| `--orb-corres` | string |  |  |  | `orb_corres` |
| `--intermol-ovlp` | string |  |  |  | `intermol_ovlp` |
| `--combine` | string |  |  |  | `combine` |
| `--orb-int` | string |  |  |  | `orb_int` |
| `--fch-no` | string |  |  |  | `fch_no` |
| `--lowdin-occ` | flag |  |  |  | `lowdin_occ` |
| `--orb-energy` | string |  |  |  | `orb_energy` |
| `--fock-export` | string |  |  |  | `fock_export` |
| `--export-xyz` | string |  |  |  | `export_xyz` |
| `--write-wfn` | string |  |  |  | `write_wfn` |
| `--write-fch` | string |  |  |  | `write_fch` |
| `--write-mwfn` | string |  |  |  | `write_mwfn` |
| `--list-gtf` | flag |  |  |  | `list_gtf` |
| `--list-basis` | flag |  |  |  | `list_basis` |
| `--list-orb` | flag |  |  |  | `list_orb` |
| `--orb` | string |  |  |  | `orb` |
| `--fock` | string |  |  |  | `fock` |
| `--cmat` | string |  |  |  | `cmat` |
| `--pmat` | string |  |  |  | `pmat` |
| `--intmat` | string |  |  |  | `intmat` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:modwfn -->

`geom` and `modwfn` execute actions in the order given. Argument syntax is documented in `cpp/include/openmtf/geometry.hpp` and `cpp/include/openmtf/modwfn.hpp`. Python uses the same registry keywords; for repeated ordered actions pass `steps=[(keyword, value), ...]`. Files are returned as artifacts by `openmtf.run()` and are not written by Python.

## AdNDP, CDA, CDFT, ETS-NOCV and other analyses

```
openmtf adndp <NBO-output> --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf cda <complex> --frags "F1;F2;..." --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf cdft <file> --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf etsnocv <complex> --frags "F1;F2;..." --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf other <file> --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:adndp (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:adndp -->

<!-- BEGIN GENERATED options:cdft (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:cdft -->

<!-- BEGIN GENERATED options:other (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:other -->

<!-- BEGIN GENERATED options:etsnocv (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--frags` | string |  |  |  | `frags` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:etsnocv -->

<!-- BEGIN GENERATED options:cda (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--frags` | string |  |  |  | `frags` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:cda -->

The action grammars are documented in `adndp.hpp`, `cda.hpp`, `cdft.hpp`, `ets_nocv.hpp` and `otherfunc.hpp`. The CLI writes produced files to the current directory; Python returns the same text and file contents in the canonical envelope.

## Fuzzy atomic space

```
openmtf fuzzy <file> --task N [--partition 1-5] [--pbc-spacing S] [--fom-mayer T] [--pbc-partition-spacing S]
                [--radius -1|1|2|3|4] [--radius-set Z,R] [--becke-iter N] [--aom-grid 1|2] [--atoms LIST]
                [--flu-ref Z1,Z2,V] [--func N] [--orbital k] [--frag1 LIST] [--frag2 LIST] [--ring LIST] [--set LIST]
                [--orbitals LIST] [--info 1|2|3] [--free Z=path] [--to-file] [--atomwfn DIR] [--atmrad DIR]
                [--all-orbitals] [--ispecial2] [--radpot N] [--sphpot N] [--radcut R] [--no-auto-grid]
                [--no-files] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:fuzzy (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--task` | integer, required |  |  |  | `task` |
| `--partition` | integer |  |  |  | `partition` |
| `--pbc-spacing` | real |  | bohr |  | `pbc_spacing` |
| `--fom-mayer` | real |  |  |  | `fom_mayer` |
| `--pbc-partition-spacing` | real |  | bohr |  | `pbc_partition_spacing` |
| `--radius` | integer |  |  |  | `radius` |
| `--radius-set` | string |  |  |  | `radius_set` |
| `--becke-iter` | integer |  |  |  | `becke_iter` |
| `--aom-grid` | integer |  |  |  | `aom_grid` |
| `--atoms` | string |  |  |  | `atoms` |
| `--flu-ref` | string |  |  |  | `flu_ref` |
| `--func` | integer | `1` |  |  | `func` |
| `--orbital` | integer |  |  | 1-based | `orbital` |
| `--frag1` | string |  |  |  | `frag1` |
| `--frag2` | string |  |  |  | `frag2` |
| `--ring` | string |  |  |  | `ring` |
| `--set` | string |  |  |  | `set` |
| `--orbitals` | string |  |  |  | `orbitals` |
| `--info` | integer | `1` |  |  | `info` |
| `--free` | string |  |  |  | `free` |
| `--to-file` | flag |  |  |  | `to_file` |
| `--atomwfn` | string |  |  |  | `atomwfn` |
| `--atmrad` | string |  |  |  | `atmrad` |
| `--all-orbitals` | flag |  |  |  | `all_orbitals` |
| `--ispecial2` | flag |  |  |  | `ispecial2` |
| `--radpot` | integer |  |  |  | `radpot` |
| `--sphpot` | integer |  |  |  | `sphpot` |
| `--radcut` | real |  | bohr |  | `radcut` |
| `--no-auto-grid` | flag |  |  |  | `no_auto_grid` |
| `--no-files` | flag |  |  |  | `no_files` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:fuzzy -->

Multiwfn main function 15. One task is run per call; generated files are returned as artifacts by Python.

## Export files

```
openmtf export <file> --format FORMAT --out FILE [--orca] [--bohr] [--fock gen|FILE] [--date TEXT]
                [--mwfn-matrices 0|1|2] [--zmat 0|1|2] [--guess] [--custom Q,M,ATOMS] [--bq Q,M,ATOMS]
                [--template FILE] [--mopac KEYS] [--dalton-guess N] [--mol-out FILE] [--bndmat FILE]
                [--orca-input KEYS] [--psi4 KEYS] [--cp2k KEYS] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:export (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--format` | string, required |  |  |  | `format` |
| `--out` | string, required |  |  |  | `out` |
| `--orca` | flag |  |  |  | `orca` |
| `--bohr` | flag |  |  |  | `bohr` |
| `--fock` | string |  |  |  | `fock` |
| `--date` | string |  |  |  | `date` |
| `--mwfn-matrices` | integer | `0` |  |  | `mwfn_matrices` |
| `--zmat` | integer | `0` |  |  | `zmat` |
| `--guess` | flag |  |  |  | `guess` |
| `--custom` | string |  |  |  | `custom` |
| `--bq` | string |  |  |  | `bq` |
| `--template` | string |  |  |  | `template` |
| `--mopac` | string |  |  |  | `mopac` |
| `--dalton-guess` | integer | `0` |  |  | `dalton_guess` |
| `--mol-out` | string |  |  |  | `mol_out` |
| `--bndmat` | string |  |  |  | `bndmat` |
| `--orca-input` | string |  |  |  | `orca_input` |
| `--psi4` | string |  |  |  | `psi4` |
| `--cp2k` | string |  |  |  | `cp2k` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:export -->

Writes wavefunction, structure and quantum-chemistry input files (Multiwfn main function 100, option 2).

## SCF monitor

```
openmtf scfmon <Gaussian-output> [--last N] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:scfmon (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--last` | integer | `0` |  |  | `last` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:scfmon -->

Prints the SCF convergence table from a Gaussian output (Multiwfn main function 100, option 6).
