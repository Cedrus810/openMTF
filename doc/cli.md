# Command line

[中文](cli.zh-CN.md)

The executable is `build/apps/openmtf/openmtf`. Called without arguments it prints its usage.

## General rules

- `<file>` is a wavefunction file unless stated otherwise: `.wfn`, `.wfx`, `.fch`/`.fchk`, `.molden`/`.molden.input`, `.mwfn`.
- Coordinates on the command line are in Bohr unless `--unit angstrom` is given. `gridproc` is the exception: its lengths are in Angstrom, as in the prompts of the original.
- Atom and orbital indices are 1-based.
- Lists are comma separated: `--orbitals 1,2`, `--frag1 1,3-5`.
- `--nthreads` sets the number of OpenMP threads; the default is 1, and 0 uses the number of physical cores. `OMP_NUM_THREADS` is not read.
- Several commands accept `--json` and then print one JSON object instead of the screen text of the original.
- Files are written to the current directory with the names the original uses, unless `--out` or `--cube` is given.

## Wavefunction information

```
openmtf info      <file> [--json] [--with-coef]
openmtf orthonorm <file> [--json]
```

`info` prints the system summary (atoms, basis, orbitals, EDF). `--with-coef` includes the orbital coefficients. `orthonorm` prints the largest deviation of C S Cᵀ from the identity over the orbitals in the file.

## Density and orbitals at points

```
openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]
              [--orbitals i,j,...] [--nthreads N] [--json]
```

Prints the electron density, the alpha and beta densities and the spin density at each point; with `--deriv 1` also the gradient, with `--deriv 2` (default) also the Hessian. `--orbitals` adds the values of the listed orbitals. A points file holds one point per line, as `x y z` or `x,y,z`.

## Real-space functions at points

```
openmtf func <file> --func N (--xyz X Y Z | --points-file F) [--unit bohr|angstrom]
              [--orbital k] [--edr-d D] [--esp-code libreta|old] [--nthreads N] [--json]
```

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
                     [--orbital k] [--alie-decomp] [--json]
```

All properties at a point or at a nucleus, in the screen format of Multiwfn main function 1.

## Whole-space integration

```
openmtf integrate <file> --func N [--radpot 75] [--sphpot 434] [--radcut 10] [--per-atom] [--nthreads N] [--json]
openmtf intgrid   <file> [--radpot 75] [--sphpot 434] [--radcut 10] [--out intpt.txt]
```

`integrate` integrates a function over all space on the Becke grid; `--per-atom` also prints the atomic contributions. `--radpot` and `--sphpot` are the numbers of radial and spherical points per atom, `--radcut` the radial cutoff in Bohr. `intgrid` writes the grid itself in the `intpt.txt` format of the original.

## Lines, planes, grids

```
openmtf line  <file> --func N (--atoms a,b [--aug 1.5] | --points x1,y1,z1,x2,y2,z2[A]) [--unit bohr|angstrom]
               [--npts N] [--out line.txt]
openmtf plane <file> --func N (--points "P1;P2;P3" | --atoms a,b,c | --axis xy|xz|yz --at V)
               [--unit bohr|angstrom] [--n 100,100] [--aug 4.5] [--parallel-atoms a,b,c --distance D --length L] [--out plane.txt]
openmtf grid  <file> --func N (--quality low|medium|high | --counts nx,ny,nz | --origin x,y,z --spacing d[,dy,dz] --n nx,ny,nz)
               [--unit bohr|angstrom] [--aug 6] [--cube out.cub] [--stats]
```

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
               [--nthreads N] [--json]
```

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
openmtf chgint <file.chg> --frag1 LIST --frag2 LIST [--json]
```

Electrostatic interaction energy between two fragments of point charges read from a `.chg` file (menu 7, option −2).

## Orbital composition

```
openmtf orbcomp <file> --method M [--orbitals 1,2] [--loba-threshold P] [--mloba] [--frag1 ...] [--frag2 ...]
                [--atmrad DIR] [--nthreads N] [--json]
```

`--method` is an option number of Multiwfn main menu 8: `1 2 3 4 5 6 8 9 10 100`. Methods 1, 2 and 3 are the matrix-based composition analyses, 4, 5 and 6 are the fragment-based ones. Method `100` is the LOBA oxidation-state analysis, with `--loba-threshold` as the percentage threshold and `--mloba` for mLOBA.

## Bond orders and atomic overlap matrices

```
openmtf bondorder <file> --method M [--atoms ...] [--bod-mode 1-4] [--bod-file F] [--ibsi-grid 1-5] [--ibsi-igm 1|2|-1]
                  [--out bndmat.txt] [--mcbo-type 0|1|2] [--frag1 ...] [--frag2 ...] [--nthreads N] [--json]
openmtf aom <file> [--out AOM.txt] [--nthreads N]
```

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
openmtf nbo <NBO-output> [--json]
```

Reads an NBO output file and reports the NAO analysis (NAO populations, NAO/MO and NAO/NAO matrices).

## Weak interactions

```
openmtf weak   <file> --option 1|2|4|5 [--grid-quality 1-3] [--scatter] [--cubes] [--set-within lo,hi,v]
               [--set-outside lo,hi,v] [--restore] [--screen-covalent] [--f2-range lo,hi] [--nthreads N]
openmtf igm    <file> --type 1|-1|2 --frag LIST [--frag LIST ...] [--sl2r 1|2] [--grid-quality 1-3] [--vdwscl S]
               [--screen-intra lo,hi] [--set-dg lo,hi,v] [--set-dginter lo,hi,v] [--scatter] [--cubes]
               [--pairs i,j] [--pair-grid 1-5] [--pdb] [--nthreads N]
openmtf vdwpot <file> [--probe Z] [--grid-quality 1-3] [--cubes] [--nthreads N]
openmtf aigm   <traj.xyz> --type 1|-1 --frag LIST --frag LIST [...] [--frames first,last] [--grid-quality 1-3]
               [--vdwscl S] [--scatter] [--cubes] [--avgrdg] [--tfi] [--std] [--nthreads N]
openmtf anci   <traj.xyz> [--frames first,last] [--grid-quality 1-3] [--scatter] [--cubes] [--tfi] [--avgdens]
               [--nthreads N]
```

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
openmtf gridproc <file.cub> --option 0-20 [--value V] [--value2 V] [--range a,b] [--range2 a,b] [--file2 F]
                 [--calc 1-22] [--var X|Y|Z] [--atoms LIST] [--frag1 LIST] [--frag2 LIST] [--points 9 numbers]
                 [--tol T] [--no-project] [--region 0-3] [--vrange a,b] [--cyl 7 numbers] [--sphere 4 numbers]
                 [--dir X|Y|Z] [--interp curve,pos] [--fractions a,b,c] [--wrap] [--dup n1,n2,n3] [--dup-atoms]
                 [--export out.cub]
```

The operations of Multiwfn main function 13 on a cube file. Each option takes the inputs the original asks for; the complete list per option is in the comments of `cpp/include/openmtf/gridproc.hpp`.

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
