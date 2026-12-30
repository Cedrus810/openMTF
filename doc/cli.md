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
              [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--user N] [--user-par NAME=VALUE ...] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]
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
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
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

`--func 100` is the user-defined function `--user N` with its `--user-par NAME=VALUE` settings; see [user-functions.md](user-functions.md).

`--edr-d` is the length scale *d* of function 20. `--esp-code` selects which of the original's two ESP codes evaluates function 12 (`libreta` by default, as in Multiwfn main functions 3–5; `old` as in main function 1).

## Point report

```
openmtf point-report <file> (--xyz X Y Z [--unit bohr|angstrom] | --atom N) [--func N]
                     [--orbital k] [--user N] [--user-par NAME=VALUE ...] [--alie-decomp] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:point-report (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--alie-decomp` | flag |  |  |  | `alie_decomp` |
| `--atom` | integer | `0` |  |  | `atom` |
| `--func` | integer | `1` |  |  | `func` |
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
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
                  [--edr-d D] [--ref x,y,z[A]] [--user N] [--user-par NAME=VALUE ...] [--nthreads N] [--json | --json-envelope | --json-legacy]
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
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:integrate -->

`integrate` integrates a function over all space on the Becke grid; the atomic contributions are always printed (`--per-atom` is accepted for compatibility and changes nothing). `--orbital`, `--edr-d` and `--ref` are the parameters of functions 4/44, 20 and 17/19, as for `func`. `--radpot` and `--sphpot` are the numbers of radial and spherical points per atom, `--radcut` the radial cutoff in Bohr. `intgrid` writes the grid itself in the `intpt.txt` format of the original.

## Lines, planes, grids

```
openmtf line  <file> --func N (--atoms a,b [--aug 1.5] | --points x1,y1,z1,x2,y2,z2[A]) [--unit bohr|angstrom]
               [--npts N] [--out line.txt] [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--user N] [--user-par NAME=VALUE ...] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf plane <file> --func N (--points "P1;P2;P3" | --atoms a,b,c | --axis xy|xz|yz --at V)
               [--unit bohr|angstrom] [--n 100,100] [--aug 4.5] [--parallel-atoms a,b,c --distance D --length L] [--out plane.txt]
               [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--user N] [--user-par NAME=VALUE ...] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf grid  <file> --func N (--quality low|medium|high | --counts nx,ny,nz | --origin x,y,z --spacing d[,dy,dz] --n nx,ny,nz)
               [--unit bohr|angstrom] [--aug 6] [--cube out.cub] [--vti out.vti] [--vasp out.vasp] [--stats]
               [--lengths a,b,c] [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--user N] [--user-par NAME=VALUE ...] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]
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
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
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
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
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
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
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
openmtf bondorder <file> --method M [--atoms ...] [--bod-mode 1-4] [--bod-file F] [--bod-energy 0|1|2] [--bod-fock F]
                  [--bod-out NAdOs.mwfn] [--ibsi-grid 1-5] [--ibsi-igm 1|2|-1] [--orbital K] [--out bndmat.txt]
                  [--mcbo-type 0|1|2] [--frag1 ...] [--frag2 ...] [--pbc-spacing S] [--nthreads N]
                  [--json | --json-envelope | --json-legacy]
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
| `--bod-energy` | integer 0/1/2 | `0` |  |  | `bod_energy` |
| `--bod-fock` | string |  |  |  | `bod_fock` |
| `--bod-out` | string | `NAdOs.mwfn` |  |  | `bod_out` |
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

`--bod-mode`, `--bod-file`, `--bod-energy`, `--bod-fock` and `--bod-out` belong to method 20; `--ibsi-grid` and `--ibsi-igm` to method 10. For NAdO energies, `--bod-energy 1` builds the Fock matrix from the input orbitals, `--bod-energy 2` reads it from `--bod-fock`, and `--bod-energy 0` leaves the energies at zero. `--bod-out` sets the exported `.mwfn` file (default `NAdOs.mwfn`). `aom` writes the atomic overlap matrices of the occupied orbitals (`AOM.txt`, main function 15, option 3).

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

## Excitation output

```
openmtf excitation <Gaussian/ORCA/GAMESS/Firefly/BDF/plain-text-output> [--details] [--wfn FILE] [--state N] [--tdm] [--nto]
                  [--tdm-type 1|2] [--tdm-out tdmat.txt] [--nto-out NTO.mwfn]
                  [--delta-r] [--delta-r-out delta_r.txt] [--dipole-decomp]
                  [--transdip-out transdip.txt] [--trdip-out trdipcontri.txt]
                  [--dipole-type electric|magnetic] [--state2 N] [--atom-dipole-matrix] [--state-dipoles] [--ground-only]
                  [--natural-orbitals] [--no-threshold 0.01] [--g-factor ecd|cpl]
                  [--ifct] [--ifct-out IFCT.txt] [--cts] [--frag LIST ...]
                  [--transcharge] [--major-transitions] [--major-threshold 5] [--major-out FILE]
                  [--lambda] [--lambda-out lambda.txt] [--lambda-threshold 0]
                  [--ghost-hunter] [--ghost-grid-quality 1] [--ghost-aug3d 6] [--ghost-cross-threshold 0.01]
                  [--ghost-nthreads 1] [--ghost-cubes] [--ghost-out ghost_hunter.txt]
                  [--hole-electron] [--he-cubes all|LIST] [--he-magnetic] [--he-coulomb] [--he-out hole_electron.txt]
                  [--he-mo] [--he-basis] [--he-atoms mulliken|hirshfeld] [--he-threshold 0.5]
                  [--set-coeff 'I->J=C' ...] [--pairs C] [--export-state FILE] [--tdm-symmetrize none|mean|sqrt2]
                  [--transition-matrix 1-4] [--tm-spin total|alpha|beta] [--tm-hydrogens] [--tm-normalize]
                  [--ct] [--ct-cubes]
                   [--density-polarization] [--charge x,y,z,q ...] [--polar-spacing 0.2] [--polar-aug3d 6]
                   [--polar-state 1] [--polar-nthreads 1] [--polar-cubes] [--polar-out density_polarization.txt]
                  [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:excitation (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--details` | flag |  |  |  | `details` |
| `--wfn` | string |  |  |  | `wfn` |
| `--state` | integer | `1` |  | 1-based | `state` |
| `--tdm` | flag |  |  |  | `tdm` |
| `--nto` | flag |  |  |  | `nto` |
| `--tdm-type` | integer 1/2 | `1` |  |  | `tdm_type` |
| `--tdm-out` | string | `tdmat.txt` |  |  | `tdm_out` |
| `--nto-out` | string | `NTO.mwfn` |  |  | `nto_out` |
| `--delta-r` | flag |  |  |  | `delta_r` |
| `--delta-r-out` | string | `delta_r.txt` |  |  | `delta_r_out` |
| `--dipole-decomp` | flag |  |  |  | `dipole_decomp` |
| `--dipole-type` | enumeration electric/magnetic | `electric` |  |  | `dipole_type` |
| `--state2` | integer |  |  | 1-based | `state2` |
| `--atom-dipole-matrix` | flag |  |  |  | `atom_dipole_matrix` |
| `--state-dipoles` | flag |  |  |  | `state_dipoles` |
| `--ground-only` | flag |  |  |  | `ground_only` |
| `--natural-orbitals` | flag |  |  |  | `natural_orbitals` |
| `--no-threshold` | real | `0.01` |  |  | `no_threshold` |
| `--g-factor` | enumeration ecd/cpl |  |  |  | `g_factor` |
| `--transdip-out` | string | `transdip.txt` |  |  | `transdip_out` |
| `--trdip-out` | string | `trdipcontri.txt` |  |  | `trdip_out` |
| `--ifct` | flag |  |  |  | `ifct` |
| `--ifct-out` | string | `IFCT.txt` |  |  | `ifct_out` |
| `--cts` | flag |  |  |  | `cts` |
| `--transcharge` | flag |  |  |  | `transcharge` |
| `--major-transitions` | flag |  |  |  | `major_transitions` |
| `--major-threshold` | real | `5` |  |  | `major_threshold` |
| `--major-out` | string |  |  |  | `major_out` |
| `--lambda` | flag |  |  |  | `lambda_index` |
| `--lambda-out` | string | `lambda.txt` |  |  | `lambda_out` |
| `--lambda-threshold` | real | `0` |  |  | `lambda_threshold` |
| `--ghost-hunter` | flag |  |  |  | `ghost_hunter` |
| `--ghost-grid-quality` | integer | `1` |  |  | `ghost_grid_quality` |
| `--ghost-aug3d` | real | `6` |  |  | `ghost_aug3d` |
| `--ghost-cross-threshold` | real | `0.01` |  |  | `ghost_cross_threshold` |
| `--ghost-nthreads` | integer | `1` |  |  | `ghost_nthreads` |
| `--ghost-cubes` | flag |  |  |  | `ghost_cubes` |
| `--ghost-out` | string | `ghost_hunter.txt` |  |  | `ghost_out` |
| `--hole-electron` | flag |  |  |  | `hole_electron` |
| `--he-cubes` | string |  |  |  | `he_cubes` |
| `--he-magnetic` | flag |  |  |  | `he_magnetic` |
| `--he-coulomb` | flag |  |  |  | `he_coulomb` |
| `--he-out` | string | `hole_electron.txt` |  |  | `he_out` |
| `--he-mo` | flag |  |  |  | `he_mo` |
| `--he-basis` | flag |  |  |  | `he_basis` |
| `--he-atoms` | enumeration mulliken/hirshfeld |  |  |  | `he_atoms` |
| `--he-threshold` | real | `0.5` |  |  | `he_threshold` |
| `--set-coeff` | string |  |  |  | `set_coeff` |
| `--pairs` | real |  |  |  | `pairs` |
| `--export-state` | string |  |  |  | `export_state` |
| `--tdm-symmetrize` | enumeration none/mean/sqrt2 | `none` |  |  | `tdm_symmetrize` |
| `--transition-matrix` | integer |  |  |  | `transition_matrix` |
| `--tm-spin` | enumeration total/alpha/beta | `total` |  |  | `tm_spin` |
| `--tm-hydrogens` | flag |  |  |  | `tm_hydrogens` |
| `--tm-normalize` | flag |  |  |  | `tm_normalize` |
| `--ct` | flag |  |  |  | `ct` |
| `--ct-cubes` | flag |  |  |  | `ct_cubes` |
| `--density-polarization` | flag |  |  |  | `density_polarization` |
| `--charge` | string |  |  |  | `charge` |
| `--polar-spacing` | real | `0.2` |  |  | `polar_spacing` |
| `--polar-aug3d` | real | `6` |  |  | `polar_aug3d` |
| `--polar-state` | integer | `1` |  |  | `polar_state` |
| `--polar-nthreads` | integer | `1` |  |  | `polar_nthreads` |
| `--polar-cubes` | flag |  |  |  | `polar_cubes` |
| `--polar-out` | string | `density_polarization.txt` |  |  | `polar_out` |
| `--frag` | index_set |  |  | 1-based | `frag` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:excitation -->

Reads excited-state energies, multiplicities, oscillator strengths and MO-pair coefficients from Gaussian, ORCA,
GAMESS-US, Firefly, BDF or Multiwfn plain-text excitation files. A GAMESS-US/Firefly output (`.gms`) can also be the
`--wfn` file. Closed-shell coefficients of GAMESS-US, Firefly and BDF are rescaled to the Gaussian normalization (0.5).
BDF prints only coefficients above its `cthrd` threshold (0.1 by default). BDF states are numbered in the order printed.
When BDF used symmetry, its orbitals are renumbered by energy, so the `--wfn` file must list them in that order; use
group C(1) if it does not. `--details` also prints every MO pair. With `--wfn` and `--state`, the command can build the transition density matrix and NTOs (`--tdm`, `--nto`), calculate Delta_r (`--delta-r`), decompose the
electric transition dipole into MO-pair/basis/atom contributions (`--dipole-decomp`), run Mulliken IFCT/CTS
(`--ifct`, `--cts` with repeated `--frag`), write Mulliken atomic transition charges (`--transcharge`), list the
major MO transitions (`--major-transitions`), calculate the lambda index (`--lambda`), run the grid-based
ghost-hunter analysis (`--ghost-hunter`), and calculate density polarization from external point charges
(`--density-polarization` with repeated `--charge x,y,z,q`; coordinates in Angstrom, charge in e). JSON includes
the numerical results; the corresponding text files and optional cubes are written as artifacts.

Restricted open-shell (ROHF) references are supported through their shared spatial orbitals; beta electrons can be
excited into the singly occupied ones, and NTOs are written as separate alpha and beta sets. Spin-flip states keep
the left occupied and right virtual spin blocks distinct: Delta_r, lambda, major-transition labels, hole/electron,
state-to-state moments, excited-state natural orbitals and density polarization are available. The ground-state
transition electric/magnetic dipole and transition density of a spin-flip state vanish by spin orthogonality, so
`--dipole-decomp` reports zero and density polarization contributes zero. `--tdm`, `--nto` and analyses that require
the ground-state transition density reject spin-flip states with an explicit error. Contribution entries in JSON
include `left_spin` and `right_spin` (`0` = alpha+beta, `1` = alpha, `2` = beta).

`--state-dipoles` gives the (transition) dipole moments of and between all states (`transdipmom.txt`), the input of
`openmtf polar --type sos` (`SOS.txt`) and the total dipole moment of each state (`dipmom.txt`). `--dipole-type magnetic`
applies to it and to `--dipole-decomp`; `--state2 N` decomposes the moment between `--state` and state N.
`--natural-orbitals` writes the natural orbitals of the excited state, and `--g-factor ecd|cpl` calculates dissymmetry
factors from the transition moments of a Gaussian or ORCA output (no `--wfn` needed).

`--hole-electron` runs the complete hole-electron analysis on a grid: integrals, Sm and Sr, centroids, D, H and t indices,
HDI/EDI, transition moments and the ghost-hunter index (`hole_electron.txt`). `--he-cubes` takes `all` or a list of
`hole`, `hole-local`, `hole-cross`, `electron`, `electron-local`, `electron-cross`, `sm`, `sr`, `transdens`,
`transdip-x|y|z|norm`, `cdd`, `cele`, `chole` and `magdip-x|y|z|norm`; `--he-magnetic` adds the transition magnetic
dipole density and `--he-coulomb` the Coulomb attraction between Cele and Chole (isolated systems only). The grid follows
`--ghost-grid-quality`, `--ghost-aug3d`, `--ghost-cross-threshold` and `--ghost-nthreads`. `--he-mo`, `--he-basis` and
`--he-atoms mulliken|hirshfeld` list the contributions of orbitals, basis functions, and atoms and `--frag` fragments
(`he_atm.txt`, `he_atmnoh.txt` without hydrogens, `he_frag.txt`).

`--set-coeff 'I->J=C'` changes configuration coefficients of `--state` before every other analysis; I and J are an
orbital, a range or `*`, with A or B for unrestricted references, and the arrow is `->`, `<-` or `<>` for both
directions. `--pairs C` lists the pairs with |coefficient| >= C, `--export-state` writes the state as a plain-text
excitation file. `--transition-matrix` contracts the transition density matrix to atoms (or `--frag` fragments): 1 sum
of squares, 2 its square root, 3 sum of absolute values, 4 Chem. Rev. 102, 3171 (2002). `tmat.txt` leaves out hydrogens,
numbering the remaining atoms consecutively, unless `--tm-hydrogens` is given. The input may also be a `tdmat*.txt`,
`AAtrdip*.txt` or `atmCTmat.txt` file, recognized by its name. `--ct` analyses the charge transfer in a
density-difference grid file, e.g. `openmtf excitation CDD.cub --ct --ct-cubes` (no `--wfn` needed).

## Spectra

```
openmtf spectrum <Gaussian/ORCA/BDF/CP2K/plain-text-file> --type ir|raman|uv-vis|ecd|vcd|roa|nmr
                  [--broadening lorentzian|gaussian|pseudo-voigt] [--fwhm X] [--gaussian-weight 0.5]
                  [--scale X] [--shift X] [--points 3000] [--xlow X --xhigh X]
                  [--unit cm-1|ev|nm|1000cm-1|ppm] [--rotatory-form length|velocity] [--roa-type 1-6]
                  [--incident-frequency 1] [--curve-out spectrum_curve.txt] [--line-out spectrum_line.txt]
                  [--transition-out transinfo.txt] [--uv-direction 0-7] [--uv-vector X,Y,Z]
                  [--contributions --contribution-threshold X] [--contribution-out spectrum_contributions.txt]
                  [--element E] [--shift-mode shielding|reference|scaling] [--reference X] [--slope X]
                  [--intercept X] [--degeneracy X] [--weight X] [--mix FILE=WEIGHT ...] [--no-normalize-mix]
                  [--curve-all-out curveall.txt] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:spectrum (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--type` | enumeration ir/raman/uv-vis/ecd/vcd/roa/nmr, required |  |  |  | `type` |
| `--broadening` | enumeration lorentzian/gaussian/pseudo-voigt |  |  |  | `broadening` |
| `--fwhm` | real |  |  |  | `fwhm` |
| `--gaussian-weight` | real | `0.5` |  |  | `gaussian_weight` |
| `--scale` | real |  |  |  | `scale` |
| `--shift` | real | `0` |  |  | `shift` |
| `--points` | integer | `3000` |  |  | `points` |
| `--xlow` | real |  |  |  | `xlow` |
| `--xhigh` | real |  |  |  | `xhigh` |
| `--unit` | enumeration cm-1/ev/nm/1000cm-1/ppm |  |  |  | `unit` |
| `--uv-direction` | integer 0/1/2/3/4/5/6/7 | `0` |  |  | `uv_direction` |
| `--uv-vector` | string | `1,0,0` |  |  | `uv_vector` |
| `--contributions` | flag |  |  |  | `contributions` |
| `--contribution-threshold` | real | `0` |  |  | `contribution_threshold` |
| `--contribution-out` | string | `spectrum_contributions.txt` |  |  | `contribution_out` |
| `--element` | string |  |  |  | `element` |
| `--shift-mode` | enumeration shielding/reference/scaling | `shielding` |  |  | `shift_mode` |
| `--reference` | real | `0` |  |  | `reference` |
| `--slope` | real | `1` |  |  | `slope` |
| `--intercept` | real | `0` |  |  | `intercept` |
| `--degeneracy` | real | `0.05` |  |  | `degeneracy` |
| `--weight` | real | `1` |  |  | `weight` |
| `--mix` | string |  |  |  | `mix` |
| `--no-normalize-mix` | flag |  |  |  | `no_normalize_mix` |
| `--curve-all-out` | string | `curveall.txt` |  |  | `curve_all_out` |
| `--rotatory-form` | enumeration length/velocity | `velocity` |  |  | `rotatory_form` |
| `--roa-type` | integer 1/2/3/4/5/6 | `2` |  |  | `roa_type` |
| `--incident-frequency` | integer | `1` |  |  | `incident_frequency` |
| `--curve-out` | string | `spectrum_curve.txt` |  |  | `curve_out` |
| `--line-out` | string | `spectrum_line.txt` |  |  | `line_out` |
| `--transition-out` | string | `transinfo.txt` |  |  | `transition_out` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:spectrum -->

Reads spectral lines from Gaussian, ORCA, BDF, CP2K or Multiwfn plain-text files and broadens them with
Lorentzian, Gaussian or pseudo-Voigt functions. Vibrational spectra use cm^-1; electronic spectra can use eV, nm
or 1000 cm^-1; NMR uses ppm. `--uv-direction` selects Cartesian or arbitrary-vector polarized UV-Vis.
`--contributions` writes the total curve plus one column per transition passing `--contribution-threshold`.
Repeated `--mix FILE=WEIGHT` adds systems to a weighted mixture; `curveall.txt` contains the individual curves.

## Density of states

```
openmtf dos <file> [--type dos|cohp|ldos|ldos-line|pes] [--unit au|ev] [--spin alpha|beta|both]
               [--broadening lorentzian|gaussian|pseudo-voigt] [--gaussian-weight 0.5] [--fwhm X] [--scale X]
               [--shift X|homo] [--xlow X] [--xhigh X] [--points 3000]
               [--method mulliken|scpa|hirshfeld|becke] [--frag LIST ...] [--frag-basis LIST ...]
               [--frag-mo LIST ...] [--no-opdos] [--opdos-nearest] [--degeneracy EV]
               [--set energy|occ|strength|fwhm:LIST:VALUE ...] [--fock-file F] [--lowdin]
               [--point X Y Z] [--from X Y Z --to X Y Z] [--line-points 200] [--levels]
               [--curve-out F] [--line-out F] [--levels-out F] [--nthreads N]
               [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:dos (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--type` | enumeration dos/cohp/ldos/ldos-line/pes | `dos` |  |  | `type` |
| `--unit` | enumeration au/ev |  |  |  | `unit` |
| `--spin` | enumeration alpha/beta/both |  |  |  | `spin` |
| `--broadening` | enumeration lorentzian/gaussian/pseudo-voigt | `gaussian` |  |  | `broadening` |
| `--gaussian-weight` | real | `0.5` |  |  | `gaussian_weight` |
| `--fwhm` | real |  |  |  | `fwhm` |
| `--scale` | real |  |  |  | `scale` |
| `--shift` | string | `0` |  |  | `shift` |
| `--xlow` | real |  |  |  | `xlow` |
| `--xhigh` | real |  |  |  | `xhigh` |
| `--points` | integer | `3000` |  |  | `points` |
| `--method` | enumeration mulliken/scpa/hirshfeld/becke |  |  |  | `method` |
| `--frag` | index_set |  |  | 1-based | `frag` |
| `--frag-basis` | index_set |  |  | 1-based | `frag_basis` |
| `--frag-mo` | index_set |  |  | 1-based | `frag_mo` |
| `--no-opdos` | flag |  |  |  | `no_opdos` |
| `--opdos-nearest` | flag |  |  |  | `opdos_nearest` |
| `--degeneracy` | real |  |  |  | `degeneracy` |
| `--set` | string |  |  |  | `set` |
| `--fock-file` | string |  |  |  | `fock_file` |
| `--lowdin` | flag |  |  |  | `lowdin` |
| `--point` | vec3 |  | bohr |  | `point` |
| `--from` | vec3 |  | bohr |  | `line_from` |
| `--to` | vec3 |  | bohr |  | `line_to` |
| `--line-points` | integer | `200` |  |  | `line_points` |
| `--levels` | flag |  |  |  | `levels` |
| `--curve-out` | string |  |  |  | `curve_out` |
| `--line-out` | string |  |  |  | `line_out` |
| `--levels-out` | string |  |  |  | `levels_out` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:dos -->

`--type` selects the DOS with PDOS/OPDOS (`dos`), the COHP between two fragments or between nearest atoms (`cohp`),
the local DOS at a point or along a line (`ldos`, `ldos-line`; coordinates in Bohr) or the photoelectron spectrum
(`pes`, always in eV). The input is a wavefunction file with basis functions, a Gaussian output with `pop=full`, or a
`.txt`/`.dat` level file: the number of levels and a type on the first line, then one level per line (type 1/3: energy
and occupation in a.u./eV; 2/4: also strength and FWHM). `--levels` writes such a file. Up to 10 fragments are given
with repeated `--frag` (atoms), `--frag-basis` (basis functions) or `--frag-mo` (orbitals). Options are applied in the
order unit, FWHM, `--set`, shift; an explicit `--xlow`/`--xhigh` is not moved by the shift. The exported COHP is -COHP.

## Hyperpolarizability

```
openmtf polar <file> [--type parse|sos|vectors|density|inputs] [--order alpha|beta|gamma|delta]
              [--task 1-7] [--unit au|si|esu] [--frequency K] [--shg] [--hrs-angle DEG] [--tensors]
              [--freq W1,W2,...[nm]] [--states N] [--scan-states] [--states-step N] [--scan-freq A,B,STEP] [--freq-file F]
              [--scan-w1 A,B,N --scan-w2 A,B,N] [--levels N|N,M|N-M]
              [--structure F] [--sphere-radius R] [--sphere-points 600] [--arrow-scale 0.015] [--arrow-radius 0.025]
              [--vector-scale 0.05] [--vector-radius 0.15] [--no-color] [--longest L]
              [--direction x|y|z] [--wfx-dir DIR] [--contribution] [--grid-quality 1-3] [--grid-n NX,NY,NZ]
              [--grid-spacing S] [--cube-out F] [--charge Q] [--multiplicity M] [--nthreads N]
              [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:polar (tools/api/check_consistency.py --write-generated) -->

| Option | Type | Default | Unit | Index | Python |
|---|---|---|---|---|---|
| `--type` | enumeration parse/sos/vectors/density/inputs | `parse` |  |  | `type` |
| `--order` | enumeration alpha/beta/gamma/delta | `alpha` |  |  | `order` |
| `--task` | integer 1/2/3/4/5/6/7 | `1` |  |  | `task` |
| `--unit` | enumeration au/si/esu | `au` |  |  | `unit` |
| `--frequency` | integer |  |  | 1-based | `frequency` |
| `--shg` | flag |  |  |  | `shg` |
| `--hrs-angle` | real |  |  |  | `hrs_angle` |
| `--tensors` | flag |  |  |  | `tensors` |
| `--freq` | string |  |  |  | `freq` |
| `--states` | integer |  |  |  | `states` |
| `--scan-states` | flag |  |  |  | `scan_states` |
| `--states-step` | integer | `1` |  |  | `states_step` |
| `--scan-freq` | string |  |  |  | `scan_freq` |
| `--freq-file` | string |  |  |  | `freq_file` |
| `--scan-w1` | string |  |  |  | `scan_w1` |
| `--scan-w2` | string |  |  |  | `scan_w2` |
| `--levels` | string |  |  |  | `levels` |
| `--structure` | string |  |  |  | `structure` |
| `--sphere-radius` | real |  | angstrom |  | `sphere_radius` |
| `--sphere-points` | integer | `600` |  |  | `sphere_points` |
| `--arrow-scale` | real | `0.015` |  |  | `arrow_scale` |
| `--arrow-radius` | real | `0.025` |  |  | `arrow_radius` |
| `--vector-scale` | real | `0.05` |  |  | `vector_scale` |
| `--vector-radius` | real | `0.15` |  |  | `vector_radius` |
| `--no-color` | flag |  |  |  | `no_color` |
| `--longest` | real |  |  |  | `longest` |
| `--direction` | enumeration x/y/z | `z` |  |  | `direction` |
| `--wfx-dir` | string | `.` |  |  | `wfx_dir` |
| `--contribution` | flag |  |  |  | `contribution` |
| `--grid-quality` | integer | `1` |  |  | `grid_quality` |
| `--grid-n` | int_list |  |  |  | `grid_n` |
| `--grid-spacing` | real |  | bohr |  | `grid_spacing` |
| `--cube-out` | string | `polar_density.cub` |  |  | `cube_out` |
| `--charge` | integer |  |  |  | `charge` |
| `--multiplicity` | integer |  |  |  | `multiplicity` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | CLI only |
| `--json-legacy` | flag |  |  |  | CLI only |
| `--json-envelope` | flag |  |  |  | CLI only |

<!-- END GENERATED options:polar -->

- `parse` (default): polarizability and hyperpolarizabilities of a Gaussian `polar` output (`#P` needed). `--task` is the
  kind of the task: 1 HF/DFT (alpha, beta), 2 MP2/TDDFT, 3 `polar=cubic`, 4 CCSD, 5 `polar=doublenumer`, 6 energies only,
  7 `polar=gamma`. `--frequency K` takes the K-th frequency of a frequency-dependent task (the first one is static).
- `sos`: sum over states from a Gaussian excited-state output (alpha only) or a text file: the number of states, one
  `index energy(eV)` line per state, and `i j x y z` lines with the dipole integrals of all pairs i <= j (0 = ground state;
  a negative number of states: only the pairs 0-j). Frequencies are in a.u., or in nm with a trailing `nm`.
- `vectors`: unit-sphere and vector representations as VMD scripts, from a tensor file written with `--tensors`.
- `inputs`, `density`: Gaussian inputs under finite fields, and the (hyper)polarizability density as a cube file from the
  resulting `.wfx` files.

Atomic polarizabilities (24 -> 4) are `openmtf fuzzy --task 13`.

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
             actions: --func N --orbital k --user N --user-par NAME=VALUE --iri-type 1|2 --set name=value --restore-defaults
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
| `--user` | integer |  |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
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
              --user N --user-par NAME=VALUE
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
| `--user` | integer |  |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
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
                actions: --orbital k --user N --user-par NAME=VALUE --surface 1:ISO|2:FUNC:ISO|5:LIST|6:LIST|10:CUBE:ISO --mapped N[:ARG]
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
| `--user` | integer |  |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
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
                [--flu-ref Z1,Z2,V] [--func N] [--orbital k]
                [--user N] [--user-par NAME=VALUE ...] [--frag1 LIST] [--frag2 LIST] [--ring LIST] [--set LIST]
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
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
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
