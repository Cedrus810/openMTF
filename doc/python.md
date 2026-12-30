# Python API

[中文](python.zh-CN.md)

The module is built into the build tree and is not installed:

```sh
PYTHONPATH=build/python python3 your_script.py
```

```python
import openmtf
w = openmtf.load("water.fch")
```

NumPy is required: points are passed as an `(n, 3)` array-like and arrays are returned as NumPy arrays.

The complete reference is the built-in help: `help(openmtf)`, `help(openmtf.Wavefunction)`. Every function carries a short description of the Multiwfn menu entry it corresponds to.

Plots and 3D views of the results: `openmtf.viz`, see [viz.md](viz.md).

## Conventions

- Coordinates are in Bohr. Methods that take points accept `unit="angstrom"`.
- Orbital and atom indices are 1-based, as in Multiwfn.
- `func` is the number of a Multiwfn real-space function (1–25, 44), see [cli.md](cli.md#real-space-functions-at-points).
- Method numbers are the option numbers of the corresponding Multiwfn menu.
- `nthreads` sets the number of OpenMP threads; the default is 1, and 0 uses the number of physical cores.
- Result dictionaries that have a `report` key hold the screen text of the original in it.
- Malformed input raises `openmtf.ParseError` (with file and line); a file type or feature that is not supported raises `openmtf.Unsupported`.

## Commands through the registry

`openmtf.run(command, path, **params)` runs a stable CLI command (`info`, `orthonorm`, `point`, `func`, `integrate`) with the same code as the CLI and returns the same dictionary as `openmtf <command> --json` (`schema_version`, `input`, `parameters`, `units`, `result`, `report`, `artifacts`, `diagnostics`). Keyword names, defaults and allowed values are those of the command registry, listed in the option tables of [cli.md](cli.md) and by `openmtf.command_specs()` / `openmtf.command_help(command)`; an unknown or missing keyword raises `TypeError`. Points are given as `points=[[x, y, z], ...]` in the unit `unit=` (default Bohr).

```python
r = openmtf.run("func", "water.fch", func=1, points=[[0, 0, 0]])
r["result"]["values"]
openmtf.render_text(r)                 # the CLI text output
openmtf.write_artifacts(r, "out/")     # file products, if the command has any
```

Legacy commands raise `openmtf.Unsupported` from `run()` and name the Python methods that cover them.

## Module functions

| Function | Result |
|---|---|
| `load(path)` | a `Wavefunction`, from `.wfn`, `.wfx`, `.fch`/`.fchk`, `.molden`/`.molden.input` or `.mwfn` |
| `read_cube(path, mo_select=1)` | a cube file as a dictionary (`values`, `origin`, `nx`/`ny`/`nz`, `axes`, `points`, `atoms`, `title1`, `title2`, ...) |
| `read_nbo_output(path)` | an `NaoInfo` with the NAO analysis of an NBO output file |
| `read_excitations(path)` | excited-state data from Gaussian, ORCA, GAMESS-US, Firefly, BDF or plain text (`program`, `states`, each with energies, multiplicity, oscillator strength and MO-pair transitions) |
| `analyze_excitation(wfn, excitation_path, state_index=1, tdm_type=1, with_nto=True, with_delta_r=False, with_dipole=False, with_ifct=False, with_cts=False, fragments=[], with_transcharge=False, with_major_transitions=False, major_threshold=5.0, with_lambda=False, lambda_threshold=0.0, with_ghost_hunter=False, ghost_grid_quality=1, ghost_aug3d=6.0, ghost_cross_threshold=0.01, ghost_nthreads=1, ghost_cubes=False, with_density_polarization=False, point_charges=[], polar_spacing=0.2, polar_aug3d=6.0, polar_state=1, polar_nthreads=1, polar_cubes=False, with_tdm=True)` | transition density matrices, NTOs, Delta_r, electric-dipole decomposition, IFCT/CTS, Mulliken transition charges, major MO transitions, lambda index, ghost-hunter and density-polarization analysis |
| `read_spectrum(path, spectrum_type, rotatory_form="velocity", roa_type=2, incident_frequency=1)` | spectral lines from Gaussian, ORCA, BDF, CP2K or plain text (`type`, `program`, `lines`) |
| `analyze_spectrum(path, spectrum_type, broadening="", fwhm=None, gaussian_weight=0.5, scale=None, shift=0.0, points=3000, xlow=None, xhigh=None, unit="", rotatory_form="velocity", roa_type=2, incident_frequency=1, uv_direction=0, uv_vector=None, contributions=False, contribution_threshold=0.0, element="", shift_mode="shielding", reference=0.0, slope=1.0, intercept=0.0, degeneracy=0.05, mix=None, weight=1.0, no_normalize_mix=False)` | broadened curve, discrete lines, NMR/directional UV-Vis, mixture curves and optional individual contributions |
| `analyze_dos(path, type="dos", **options)` | DOS, COHP, local DOS or photoelectron spectrum; options as in `run("dos", ...)`; lists are numpy arrays (`x`, `tdos`, `pdos`, `opdos`, `cohp`, `ldos`, `map`, ...) |
| `analyze_polar(path, type="parse", **options)` | (hyper)polarizabilities; options as in `run("polar", ...)`; tensors and tables are numpy arrays (`alpha`, `beta`, `gamma`, `table`, ...), `files` holds the text files |
| `gridproc(cube, option, ...)` | one operation of main function 13 on a cube; `cube` is a dictionary from `read_cube` |
| `chg_interaction(chg_file, fragment1, fragment2)` | electrostatic interaction energy between two fragments of point charges (`hartree`, `kcal_mol`, `kj_mol`) |
| `becke_grid(wfn, radpot=75, sphpot=434, radcut=10.0, nthreads=1)` | the Becke integration grid (`points`, `atom1`, `w_grid`, `w_becke`, ...) |
| `anci(path, frames=None, grid_quality=1, tfi=False, ..., nthreads=1)` | aNCI on a multi-frame `.xyz` trajectory |
| `aigm(path, type, fragments, frames=None, grid_quality=1, vdw_scale=2.0, nthreads=1)` | aIGM (`type=1`) or amIGM (`type=-1`) on a trajectory |

ROHF references use one shared spatial orbital set (beta electrons can go into the singly occupied orbitals); their NTOs
are separate alpha and beta sets. Spin-flip states support Delta_r, dipole decomposition (zero by
the spin selection rule), major transitions, lambda, hole/electron, state-to-state moments, excited-state natural
orbitals and density polarization (zero transition density). Ground-state TDM and NTO are not defined for spin-flip
states and raise `ValueError`; call `analyze_excitation(..., with_tdm=False, with_nto=False)` for the supported
metrics. Delta_r, dipole, lambda and major-transition contribution dictionaries include `left_spin` and
`right_spin` (`0` = alpha+beta, `1` = alpha, `2` = beta).

### `NaoInfo`

Fields: `natoms`, `nnao`, `nmo`, `open_shell`, and per-NAO arrays `center`, `symbol`, `type`, `set`, `shell`, `occupancy`, `energy`; the density matrices `dmnao`, `dmnao_alpha`, `dmnao_beta`; the matrices `naomo`, `naomo_beta`, `aonao`.

Methods: `orbital_composition(orbital, spin)` (orbital index 1-based) and `multicenter_bond_order(atoms, type)`, `decompose_wiberg(atom1, atom2)`.

## `Wavefunction`

### Properties

`path`, `format`, `title`, `kind`, `kind_name` (wavefunction type as read from the file), `natoms`, `nprims`, `nmo`, `nbasis`, `Z`, `nuclear_charges`, `coords_bohr` (`natoms` × 3), `occ`, `energy`, `spin`, `total_energy`, `virial_ratio`, `n_alpha`, `n_beta`, `needs_edf`, `n_edf_prims`, `edf_source`, `warnings`.

### Density, orbitals, integrals

| Method | Result |
|---|---|
| `density(points, deriv=2, unit="bohr", nthreads=1)` | dict with `rho`, `rho_alpha`, `rho_beta`; with `deriv>=1` `grad` (n × 3); with `deriv=2` `hess` (n × 3 × 3) |
| `orbitals(points, orbitals, unit="bohr", nthreads=1)` | array `(n_points, len(orbitals))` |
| `overlap()` | overlap matrix of the basis functions |
| `dipole(origin=[0.0, 0.0, 0.0])` | the x, y, z dipole integral matrices |
| `basis_coef` | MO coefficients in the basis-function layer (`nmo` × `nbasis`) |

```python
import numpy as np
w = openmtf.load("water.fch")
d = w.density(np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]]), deriv=2)
print(d["rho"], d["grad"].shape, d["hess"].shape)
```
### Real-space functions

| Method | Result |
|---|---|
| `func(func, points, unit="bohr", nthreads=1, ...)` | array of the function values at the points |
| `point_report(xyz, func=1, orbital=0, ..., as_text=False, unit="bohr", nthreads=1)` | all properties at a point as a dictionary, or as the text of main function 1 with `as_text=True` |
| `line(func, atoms=None, points=None, npts=0, aug=1.5, unit="bohr", out="", nthreads=1)` | dict with `points`, `values`, `org`, `end`, `npts`, `min`, `max`, `sum`, `integral`, ... |
| `plane(func, atoms=None, points=None, axis="", at=0.0, n=[100, 100], aug=4.5, unit="bohr", out="", nthreads=1)` | dict with `points`, `values`, `org`, `n1`, `n2`, `v1`, `v2`, `min`, `max` |
| `grid(func, spec, cube="", nthreads=1)` | dict with `values` (nx × ny × nz), `points`, `origin`, `spacing`, `nx`/`ny`/`nz`, `min`/`max` and their positions, `sum`, `sum_pos`, `sum_neg`; `cube` also writes a cube file |
| `integrate(func, radpot=75, sphpot=434, radcut=10.0, nthreads=1)` | dict with `total`, `accumulated`, `per_atom`, `npoints` |

Function 100 takes `user=N` and `user_par` (a dict or a list of `"NAME=VALUE"`), see [user-functions.md](user-functions.md).

The `spec` of `grid` is either `{"quality": "low" | "medium" | "high"}` (optionally with `"aug"`) or explicit: `{"origin": [x, y, z], "spacing": d or [dx, dy, dz], "n": [nx, ny, nz]}`.

```python
pts = np.array([[0.0, 0.0, 0.0]])
elf = w.func(9, pts)                     # ELF

line = w.line(1, atoms=[1, 2], npts=100) # density along the bond between atoms 1 and 2
print(line["points"].shape, line["values"].shape)

grid = w.grid(12, {"quality": "medium"}, cube="ESP.cub")   # total ESP
res = w.integrate(1)
print(res["total"], res["per_atom"])
```

### Population analysis

| Method | Content |
|---|---|
| `charges(method, fragment=None, atmrad_dir="", net_charge=None, eem_set=2, qeq_variant=1, eqeq=False, nthreads=1)` | the population analyses of menu 7; `method` 5/6/7/8/9 = Mulliken, Löwdin, SCPA, Stout–Politzer, Bickelhaupt. Result keys include `charge`, `population`, `normalized_charge`, `fragment_charge`, `fragment_population`, `report` |
| `cmbis(grid=0, constraint=0, dblint=False, plot_input="", variant=21, nthreads=1)` | cMBIS (`variant=21`), EMBIS (`22`) or AEMBIS (`23`); charges, multipoles, atomic volumes, bond orders |
| `esp_fit(method, atoms=[], esp_type=1, radii=1, mk_density=0.0, mk_layers=[], chelpg_spacing=0.0, chelpg_extension=0.0, nthreads=1)` | CHELPG (`method=12`) or MK (`method=13`); `charge`, `points`, `rmse`, `rrmse` |
| `resp(two_stage=True, grid_type=1, equivalence=2, equivalence_groups=[], charge_constraints=[], esp_type=1, nthreads=1)` | RESP charges (menu 7, option 18) |

```python
q = w.charges(5)
print(q["charge"])            # Mulliken charges
q = w.esp_fit(12)             # CHELPG
```

### Orbital composition

| Method | Content |
|---|---|
| `orbcomp(method, orbitals=[], fragment1=None, fragment2=None, atmrad_dir="", nthreads=1)` | composition of menu 8; methods 1, 2, 3 and the fragment modes 4, 5, 6. Result keys: `atom_total`, `shell_total`, `basis_total`, `fragment1`, ... |
| `loba(threshold=50.0, mloba=False, fragment=None, nthreads=1)` | LOBA / mLOBA oxidation states (menu 8, option 100) |

### Bond orders

| Method | Content |
|---|---|
| `bond_order(method, fragment1=None, fragment2=None, nthreads=1)` | two-center bond order matrix; `method` 1/3/4/7/8 = Mayer, Wiberg, Mulliken, FBO, LBO |
| `multicenter_bond_order(atoms, type=0)` | multicenter bond order for a list of 1-based atoms |
| `av1245(atoms)` | AV1245 and AVmin for a connectivity-ordered atom sequence |
| `ibsi(grid=2, igm_type=0, atoms=[], dist_threshold=3.5, fragment1=None, fragment2=None, nthreads=1)` | intrinsic bond strength index (menu 9, option 10) |
| `aom(nthreads=1)` | atomic overlap matrices in Becke fuzzy atomic spaces (`aom`, `aom_beta`, `file_text`) |
| `bod_nado(mode=1, file="", center1=0, center2=0, fragment1={}, fragment2={}, energy_mode=0, fock_file="", output_file="NAdOs.mwfn")` | bond order density / natural adaptive orbitals (menu 9, option 20); returns NAdO coefficients, eigenvalues, energies and `.mwfn` text |

### Weak interactions

| Method | Content |
|---|---|
| `weak(option, grid_quality=1, nthreads=1)` | menu 20 options 1 (NCI), 2 (promolecular NCI), 4 (IRI), 5 (DORI): `f1`, `f2` and the `grid` |
| `igm(type, fragments, sl2r=0, grid_quality=1, vdw_scale=0.0, pairs=None, pair_grid=2, nthreads=1)` | IGM (`type=1`), mIGM (`-1`), IGMH (`2`); `sl2r`, `dg_inter`, `dg_intra`, `dg`, atomic-pair indices |
| `vdw_potential(probe=6, grid_quality=1, nthreads=1)` | vdW potential of a probe atom: `repulsion`, `dispersion`, `vdw` |

```python
r = w.weak(1)
mask = (r["f2"] < 0.5) & (r["f1"] < 0)     # RDG scatter points in the attractive region
```

## Grid processing

```python
cube = openmtf.read_cube("ESP.cub")
stats = openmtf.gridproc(cube, 17)             # statistics of all points
moved = openmtf.gridproc(cube, 19, fractions=[0.5, 0.0, 0.0])   # translate by half the box along x
```

`gridproc` takes the option number of main function 13 and the inputs that option needs (`value`, `range`, `other`, `calc`, `atoms`, `frag1`, `frag2`, `points`, ...). The result holds the processed `cube`, the `report` lines, the statistics (`integral`, `position`, ...), the integral curves (`integral`, `local_integral`, `plane_average`) and the texts of the files the original writes (`file`, `intcurve_txt`, `locintcurve_txt`, `pleavgcurve_txt`). The options are listed in [cli.md](cli.md#grid-processing).
