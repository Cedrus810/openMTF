# Python 接口

[English](python.md)

模块构建在构建目录里，不做安装：

```sh
PYTHONPATH=build/python python3 your_script.py
```

```python
import openmtf
w = openmtf.load("water.fch")
```

需要 NumPy：点以 `(n, 3)` 的类数组形式传入，返回的数组是 NumPy 数组。

完整的参考是内置的帮助：`help(openmtf)`、`help(openmtf.Wavefunction)`。每个函数都带一句说明，指出它对应 Multiwfn 的哪个菜单项。

结果的绘图与三维显示：`openmtf.viz`，见 [viz.zh-CN.md](viz.zh-CN.md)。

## 约定

- 坐标单位是 Bohr。接受点坐标的方法可传 `unit="angstrom"`。
- 轨道序号和原子序号从 1 开始，与 Multiwfn 一致。
- `func` 是 Multiwfn 的实空间函数编号（1–25、44），见 [cli.zh-CN.md](cli.zh-CN.md#点上的实空间函数)。
- 方法编号是对应 Multiwfn 菜单的选项号。
- `nthreads` 设定 OpenMP 线程数，默认 1；给 0 时取物理核数。
- 结果字典里如果有 `report` 键，里面是原版的屏幕文本。
- 文件格式有误时抛出 `openmtf.ParseError`（带文件和行号）；文件类型或功能不支持时抛出 `openmtf.Unsupported`。

## 经注册表调用命令

`openmtf.run(命令, 路径, **参数)` 用与 CLI 相同的代码运行 stable 命令（`info`、`orthonorm`、`point`、`func`、`integrate`），返回与 `openmtf <命令> --json` 相同的字典（`schema_version`、`input`、`parameters`、`units`、`result`、`report`、`artifacts`、`diagnostics`）。关键字名、默认值和可选值取自命令注册表，见 [cli.zh-CN.md](cli.zh-CN.md) 的选项表，或 `openmtf.command_specs()` / `openmtf.command_help(命令)`；未知或缺少的关键字抛 `TypeError`。点用 `points=[[x, y, z], ...]` 给出，单位由 `unit=` 定（默认 Bohr）。

```python
r = openmtf.run("func", "water.fch", func=1, points=[[0, 0, 0]])
r["result"]["values"]
openmtf.render_text(r)                 # CLI 的文本输出
openmtf.write_artifacts(r, "out/")     # 命令有文件产物时写出
```

legacy 命令调用 `run()` 抛 `openmtf.Unsupported`，并给出覆盖该命令的 Python 方法。

## 模块级函数

| 函数 | 结果 |
|---|---|
| `load(path)` | 一个 `Wavefunction`，来自 `.wfn`、`.wfx`、`.fch`/`.fchk`、`.molden`/`.molden.input` 或 `.mwfn` |
| `read_cube(path, mo_select=1)` | cube 文件，字典（`values`、`origin`、`nx`/`ny`/`nz`、`axes`、`points`、`atoms`、`title1`、`title2` 等） |
| `read_nbo_output(path)` | 一个 `NaoInfo`，含 NBO 输出文件的 NAO 分析 |
| `read_excitations(path)` | Gaussian、ORCA、GAMESS-US、Firefly、BDF 或纯文本的激发态数据（`program`、`states`，含能量、多重度、振子强度和 MO 对跃迁） |
| `analyze_excitation(wfn, excitation_path, state_index=1, tdm_type=1, with_nto=True, with_delta_r=False, with_dipole=False, with_ifct=False, with_cts=False, fragments=[], with_transcharge=False, with_major_transitions=False, major_threshold=5.0, with_lambda=False, lambda_threshold=0.0, with_ghost_hunter=False, ghost_grid_quality=1, ghost_aug3d=6.0, ghost_cross_threshold=0.01, ghost_nthreads=1, ghost_cubes=False, with_density_polarization=False, point_charges=[], polar_spacing=0.2, polar_aug3d=6.0, polar_state=1, polar_nthreads=1, polar_cubes=False, with_tdm=True)` | 跃迁密度矩阵、NTO、Δr、电偶极分解、IFCT/CTS、Mulliken 跃迁电荷、主要 MO 跃迁、Λ 指标、ghost-hunter 和密度极化分析 |
| `read_spectrum(path, spectrum_type, rotatory_form="velocity", roa_type=2, incident_frequency=1)` | Gaussian、ORCA、BDF、CP2K 或纯文本谱线（`type`、`program`、`lines`） |
| `analyze_spectrum(path, spectrum_type, broadening="", fwhm=None, gaussian_weight=0.5, scale=None, shift=0.0, points=3000, xlow=None, xhigh=None, unit="", rotatory_form="velocity", roa_type=2, incident_frequency=1, uv_direction=0, uv_vector=None, contributions=False, contribution_threshold=0.0, element="", shift_mode="shielding", reference=0.0, slope=1.0, intercept=0.0, degeneracy=0.05, mix=None, weight=1.0, no_normalize_mix=False)` | 展宽曲线、离散谱线、NMR/方向 UV-Vis、混合谱与可选逐跃迁贡献 |
| `analyze_dos(path, type="dos", **options)` | DOS、COHP、局域 DOS 或光电子能谱；选项同 `run("dos", ...)`；列表以 numpy 数组返回（`x`、`tdos`、`pdos`、`opdos`、`cohp`、`ldos`、`map` 等） |
| `analyze_polar(path, type="parse", **options)` | （超）极化率；选项同 `run("polar", ...)`；张量和表以 numpy 数组返回（`alpha`、`beta`、`gamma`、`table` 等），`files` 为各文本文件 |
| `gridproc(cube, option, ...)` | 对 cube 执行主功能 13 的一项操作；`cube` 是 `read_cube` 返回的字典 |
| `chg_interaction(chg_file, fragment1, fragment2)` | 两个点电荷片段之间的静电相互作用能（`hartree`、`kcal_mol`、`kj_mol`） |
| `becke_grid(wfn, radpot=75, sphpot=434, radcut=10.0, nthreads=1)` | Becke 积分格点（`points`、`atom1`、`w_grid`、`w_becke` 等） |
| `anci(path, frames=None, grid_quality=1, tfi=False, ..., nthreads=1)` | 多帧 `.xyz` 轨迹上的 aNCI |
| `aigm(path, type, fragments, frames=None, grid_quality=1, vdw_scale=2.0, nthreads=1)` | 轨迹上的 aIGM（`type=1`）或 amIGM（`type=-1`） |

ROHF 参考态使用一套共享空间轨道（β 电子可以跃迁到单占轨道），NTO 分 α、β 两套。自旋翻转态支持 Δr、偶极分解（按自旋选择定则为零）、主要跃迁、Λ、空穴/电子、态间偶极、激发态自然轨道和密度极化（跃迁密度为零）。基态 TDM 和 NTO 对自旋翻转态没有定义，会抛出 `ValueError`；对这些指标调用
`analyze_excitation(..., with_tdm=False, with_nto=False)`。Δr、偶极、Λ 和主要跃迁的贡献字典含 `left_spin`、`right_spin`（0 = α+β，1 = α，2 = β）。

### `NaoInfo`

字段：`natoms`、`nnao`、`nmo`、`open_shell`，每个 NAO 的数组 `center`、`symbol`、`type`、`set`、`shell`、`occupancy`、`energy`；密度矩阵 `dmnao`、`dmnao_alpha`、`dmnao_beta`；矩阵 `naomo`、`naomo_beta`、`aonao`。

方法：`orbital_composition(orbital, spin)`（轨道序号从 1 开始）、`multicenter_bond_order(atoms, type)`、`decompose_wiberg(atom1, atom2)`。

## `Wavefunction`

### 属性

`path`、`format`、`title`、`kind`、`kind_name`（从文件读到的波函数类型）、`natoms`、`nprims`、`nmo`、`nbasis`、`Z`、`nuclear_charges`、`coords_bohr`（`natoms` × 3）、`occ`、`energy`、`spin`、`total_energy`、`virial_ratio`、`n_alpha`、`n_beta`、`needs_edf`、`n_edf_prims`、`edf_source`、`warnings`。

### 密度、轨道、积分

| 方法 | 结果 |
|---|---|
| `density(points, deriv=2, unit="bohr", nthreads=1)` | 字典，含 `rho`、`rho_alpha`、`rho_beta`；`deriv>=1` 时有 `grad`（n × 3）；`deriv=2` 时有 `hess`（n × 3 × 3） |
| `orbitals(points, orbitals, unit="bohr", nthreads=1)` | 数组 `(n_points, len(orbitals))` |
| `overlap()` | 基函数的重叠矩阵 |
| `dipole(origin=[0.0, 0.0, 0.0])` | x、y、z 三个偶极积分矩阵 |
| `basis_coef` | 基函数层的 MO 系数（`nmo` × `nbasis`） |

```python
import numpy as np
w = openmtf.load("water.fch")
d = w.density(np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]]), deriv=2)
print(d["rho"], d["grad"].shape, d["hess"].shape)
```

### 实空间函数

| 方法 | 结果 |
|---|---|
| `func(func, points, unit="bohr", nthreads=1, ...)` | 各点上函数值的数组 |
| `point_report(xyz, func=1, orbital=0, ..., as_text=False, unit="bohr", nthreads=1)` | 某点的全性质，字典；`as_text=True` 时是主功能 1 的文本 |
| `line(func, atoms=None, points=None, npts=0, aug=1.5, unit="bohr", out="", nthreads=1)` | 字典，含 `points`、`values`、`org`、`end`、`npts`、`min`、`max`、`sum`、`integral` 等 |
| `plane(func, atoms=None, points=None, axis="", at=0.0, n=[100, 100], aug=4.5, unit="bohr", out="", nthreads=1)` | 字典，含 `points`、`values`、`org`、`n1`、`n2`、`v1`、`v2`、`min`、`max` |
| `grid(func, spec, cube="", nthreads=1)` | 字典，含 `values`（nx × ny × nz）、`points`、`origin`、`spacing`、`nx`/`ny`/`nz`、`min`/`max` 及其位置、`sum`、`sum_pos`、`sum_neg`；给了 `cube` 则同时写 cube 文件 |
| `integrate(func, radpot=75, sphpot=434, radcut=10.0, nthreads=1)` | 字典，含 `total`、`accumulated`、`per_atom`、`npoints` |

函数 100 用 `user=N` 和 `user_par`（字典，或 `"NAME=VALUE"` 的列表），见 [user-functions.zh-CN.md](user-functions.zh-CN.md)。

`grid` 的 `spec` 一种是 `{"quality": "low" | "medium" | "high"}`（可加 `"aug"`），另一种是显式给定：`{"origin": [x, y, z], "spacing": d 或 [dx, dy, dz], "n": [nx, ny, nz]}`。

```python
pts = np.array([[0.0, 0.0, 0.0]])
elf = w.func(9, pts)                     # ELF

line = w.line(1, atoms=[1, 2], npts=100) # 沿原子 1、2 之间连线的密度
print(line["points"].shape, line["values"].shape)

grid = w.grid(12, {"quality": "medium"}, cube="ESP.cub")   # 总 ESP
res = w.integrate(1)
print(res["total"], res["per_atom"])
```

### 布居分析

| 方法 | 内容 |
|---|---|
| `charges(method, fragment=None, atmrad_dir="", net_charge=None, eem_set=2, qeq_variant=1, eqeq=False, nthreads=1)` | 菜单 7 的布居分析；`method` 5/6/7/8/9 = Mulliken、Löwdin、SCPA、Stout–Politzer、Bickelhaupt。结果的键有 `charge`、`population`、`normalized_charge`、`fragment_charge`、`fragment_population`、`report` 等 |
| `cmbis(grid=0, constraint=0, dblint=False, plot_input="", variant=21, nthreads=1)` | cMBIS（`variant=21`）、EMBIS（`22`）或 AEMBIS（`23`）；电荷、多极矩、原子体积、键级 |
| `esp_fit(method, atoms=[], esp_type=1, radii=1, mk_density=0.0, mk_layers=[], chelpg_spacing=0.0, chelpg_extension=0.0, nthreads=1)` | CHELPG（`method=12`）或 MK（`method=13`）；`charge`、`points`、`rmse`、`rrmse` |
| `resp(two_stage=True, grid_type=1, equivalence=2, equivalence_groups=[], charge_constraints=[], esp_type=1, nthreads=1)` | RESP 电荷（菜单 7 选项 18） |

```python
q = w.charges(5)
print(q["charge"])            # Mulliken 电荷
q = w.esp_fit(12)             # CHELPG
```

### 轨道成分

| 方法 | 内容 |
|---|---|
| `orbcomp(method, orbitals=[], fragment1=None, fragment2=None, atmrad_dir="", nthreads=1)` | 菜单 8 的成分分析；方法 1、2、3 和片段模式 4、5、6。结果的键有 `atom_total`、`shell_total`、`basis_total`、`fragment1` 等 |
| `loba(threshold=50.0, mloba=False, fragment=None, nthreads=1)` | LOBA / mLOBA 氧化态（菜单 8 选项 100） |

### 键级

| 方法 | 内容 |
|---|---|
| `bond_order(method, fragment1=None, fragment2=None, nthreads=1)` | 两中心键级矩阵；`method` 1/3/4/7/8 = Mayer、Wiberg、Mulliken、FBO、LBO |
| `multicenter_bond_order(atoms, type=0)` | 一组原子（序号从 1 开始）的多中心键级 |
| `av1245(atoms)` | 按连接性排序的原子序列的 AV1245 和 AVmin |
| `ibsi(grid=2, igm_type=0, atoms=[], dist_threshold=3.5, fragment1=None, fragment2=None, nthreads=1)` | 本征键强指标（菜单 9 选项 10） |
| `aom(nthreads=1)` | Becke 模糊原子空间里的原子重叠矩阵（`aom`、`aom_beta`、`file_text`） |
| `bod_nado(mode=1, file="", center1=0, center2=0, fragment1={}, fragment2={}, energy_mode=0, fock_file="", output_file="NAdOs.mwfn")` | 键级密度 / 自然适应性轨道（菜单 9 选项 20）；返回 NAdO 系数、本征值、能量和 `.mwfn` 文本 |

### 弱相互作用

| 方法 | 内容 |
|---|---|
| `weak(option, grid_quality=1, nthreads=1)` | 菜单 20 的选项 1（NCI）、2（前体 NCI）、4（IRI）、5（DORI）：`f1`、`f2` 和 `grid` |
| `igm(type, fragments, sl2r=0, grid_quality=1, vdw_scale=0.0, pairs=None, pair_grid=2, nthreads=1)` | IGM（`type=1`）、mIGM（`-1`）、IGMH（`2`）；`sl2r`、`dg_inter`、`dg_intra`、`dg`、原子对指标 |
| `vdw_potential(probe=6, grid_quality=1, nthreads=1)` | 探针原子的 vdW 势：`repulsion`、`dispersion`、`vdw` |

```python
r = w.weak(1)
mask = (r["f2"] < 0.5) & (r["f1"] < 0)     # 吸引区的 RDG 散点
```

## 格点处理

```python
cube = openmtf.read_cube("ESP.cub")
stats = openmtf.gridproc(cube, 17)             # 全部点的统计量
moved = openmtf.gridproc(cube, 19, fractions=[0.5, 0.0, 0.0])   # 沿 x 平移半个盒子
```

`gridproc` 接受主功能 13 的选项号，以及该选项需要的输入（`value`、`range`、`other`、`calc`、`atoms`、`frag1`、`frag2`、`points` 等）。结果里是处理后的 `cube`、`report` 行、统计量（`integral`、`position` 等）、积分曲线（`integral`、`local_integral`、`plane_average`），以及原版写出的各文件的文本（`file`、`intcurve_txt`、`locintcurve_txt`、`pleavgcurve_txt`）。选项列表见 [cli.zh-CN.md](cli.zh-CN.md#格点处理)。
