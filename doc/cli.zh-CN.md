# 命令行

[English](cli.md)

可执行文件是 `build/apps/openmtf/openmtf`。不带参数运行会打印用法说明。

## 通用规则

- 除特别说明外，`<file>` 是波函数文件：`.wfn`、`.wfx`、`.fch`/`.fchk`、`.molden`/`.molden.input`、`.mwfn`。
- 命令行上的坐标默认单位是 Bohr，给出 `--unit angstrom` 时为埃。例外是 `gridproc`：它的长度单位是埃，与原版的提示一致。
- 原子序号和轨道序号从 1 开始。
- 列表用逗号分隔：`--orbitals 1,2`、`--frag1 1,3-5`。
- `--nthreads` 设定 OpenMP 线程数，默认 1；给 0 时取物理核数。不读 `OMP_NUM_THREADS`。
- 所有 stable 命令都接受 `--json`，输出带 `schema_version`、输入哈希、参数、单位、结果、报告和诊断的统一 JSON envelope；`--json-envelope` 是它的别名。
- `--json-legacy` 输出 P8-M7 之前的 JSON 形状以保持兼容；它不能与 `--json` 或 `--json-envelope` 同时使用。
- stable 命令在命令注册表中登记：`openmtf help <命令>` 按注册表打印选项，下面的选项表由注册表生成；用法错误（未知选项、缺值或值格式错、缺必填选项）退出码为 2。canonical JSON 模式下还会在 stdout 输出 `status="error"` 的 envelope。`openmtf commands [--json]` 列出全部已登记命令。Python 中 `openmtf.run(命令, 路径, **参数)` 运行 stable 命令，返回与 `--json` 相同的 envelope。
- 输出文件写到当前目录，文件名与原版相同，除非给出 `--out` 或 `--cube`。

## 波函数信息

```
openmtf info      <file> [--json | --json-envelope | --json-legacy] [--with-coef]
openmtf orthonorm <file> [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:info (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |
| `--with-coef` | flag |  |  |  | `with_coef` |

<!-- END GENERATED options:info -->

<!-- BEGIN GENERATED options:orthonorm (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:orthonorm -->

`info` 打印体系概况（原子、基组、轨道、EDF）。`--with-coef` 带上轨道系数。`orthonorm` 打印对文件中各轨道 C S Cᵀ 偏离单位阵的最大值。

## 点上的密度和轨道

```
openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]
              [--orbitals i,j,...] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:point (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--xyz` | vec3 |  | 按 `--unit` |  | `points` |
| `--points-file` | string |  |  |  | 仅 CLI |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--deriv` | integer 0/1/2 | `2` |  |  | `deriv` |
| `--orbitals` | int_list |  |  | 从 1 起 | `orbitals` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:point -->

打印每个点上的电子密度、α 和 β 密度、自旋密度；`--deriv 1` 另加梯度，`--deriv 2`（默认）另加 Hessian。`--orbitals` 附加所列轨道的值。点文件每行一个点，写成 `x y z` 或 `x,y,z`。

## 点上的实空间函数

```
openmtf func <file> --func N (--xyz X Y Z | --points-file F) [--unit bohr|angstrom]
              [--orbital k] [--edr-d D] [--ref x,y,z[A]] [--user N] [--user-par NAME=VALUE ...] [--esp-code libreta|old] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:func (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--func` | integer，必填 |  |  |  | `func` |
| `--xyz` | vec3 |  | 按 `--unit` |  | `points` |
| `--points-file` | string |  |  |  | 仅 CLI |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
| `--esp-code` | enumeration libreta/old | `libreta` |  |  | `esp_code` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:func -->

`--func` 是 Multiwfn 的实空间函数编号：

| N | 函数 | N | 函数 |
|---|---|---|---|
| 1 | 电子密度 | 14 | 约化密度梯度 RDG，前体 |
| 2 | 密度梯度模 | 15 | sign(λ₂)ρ |
| 3 | 密度的 Laplacian | 16 | sign(λ₂)ρ，前体 |
| 4 | 轨道值（`--orbital k`） | 17 | 对函数 |
| 5 | 自旋密度 | 18 | 平均局部离化能 |
| 6 | Hamilton 动能密度 K(r) | 19 | 源函数 |
| 7 | Lagrang 动能密度 G(r) | 20 | 电子离域范围 EDR |
| 8 | 原子核的 ESP | 21 | 轨道重叠距离 D(r) |
| 9 | 电子定域函数 ELF | 22 | Δg，前体 |
| 10 | 定域轨道定位符 LOL | 23 | Δg，Hirshfeld |
| 11 | 局部信息熵 | 24 | 相互作用区域指示符 IRI |
| 12 | 总 ESP | 25 | vdW 势 |
| 13 | 约化密度梯度 RDG | 44 | 轨道密度 \|φ\|²（`--orbital k`） |

`--func 100` 是用户自定义函数，用 `--user N` 选、用 `--user-par NAME=VALUE` 设参数，见 [user-functions.zh-CN.md](user-functions.zh-CN.md)。

`--edr-d` 是函数 20 的长度尺度 *d*。`--esp-code` 选择原版两套 ESP 代码中的哪一套来算函数 12（默认 `libreta`，同 Multiwfn 主功能 3–5；`old` 同主功能 1）。

## 点报告

```
openmtf point-report <file> (--xyz X Y Z [--unit bohr|angstrom] | --atom N) [--func N]
                     [--orbital k] [--user N] [--user-par NAME=VALUE ...] [--alie-decomp] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:point-report (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--alie-decomp` | flag |  |  |  | `alie_decomp` |
| `--atom` | integer | `0` |  |  | `atom` |
| `--func` | integer | `1` |  |  | `func` |
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--xyz` | vec3 |  | 按 `--unit` |  | `points` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:point-report -->

某个点或某个原子核处的全性质，屏幕格式同 Multiwfn 主功能 1。

## 全空间积分

```
openmtf integrate <file> --func N [--radpot 75] [--sphpot 434] [--radcut 10] [--per-atom] [--orbital k]
                  [--edr-d D] [--ref x,y,z[A]] [--user N] [--user-par NAME=VALUE ...] [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf intgrid   <file> [--radpot 75] [--sphpot 434] [--radcut 10] [--out intpt.txt] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:intgrid (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--radpot` | integer | `75` |  |  | `radpot` |
| `--sphpot` | integer | `434` |  |  | `sphpot` |
| `--radcut` | real | `10` | bohr |  | `radcut` |
| `--out` | string |  |  |  | `out` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:intgrid -->

<!-- BEGIN GENERATED options:integrate (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--func` | integer，必填 |  |  |  | `func` |
| `--radpot` | integer | `75` |  |  | `radpot` |
| `--sphpot` | integer | `434` |  |  | `sphpot` |
| `--radcut` | real | `10` | bohr |  | `radcut` |
| `--per-atom` | flag |  |  |  | 仅 CLI |
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:integrate -->

`integrate` 在 Becke 格点上对函数做全空间积分；各原子的贡献总会打印（`--per-atom` 为兼容保留，不起作用）。`--orbital`、`--edr-d`、`--ref` 分别是函数 4/44、20、17/19 的参数，同 `func`。`--radpot` 和 `--sphpot` 是每个原子的径向点和球面点数，`--radcut` 是径向截断（Bohr）。`intgrid` 按原版的 `intpt.txt` 格式写出格点本身。

## 线、面、格点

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--func` | integer，必填 |  |  |  | `func` |
| `--atoms` | string |  |  |  | `atoms` |
| `--points` | string |  |  |  | `points` |
| `--aug` | real |  | bohr |  | `aug` |
| `--npts` | integer |  |  |  | `npts` |
| `--out` | string |  |  |  | `out` |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
| `--esp-code` | enumeration libreta/old | `libreta` |  |  | `esp_code` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:line -->

<!-- BEGIN GENERATED options:plane (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--func` | integer，必填 |  |  |  | `func` |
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
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
| `--esp-code` | enumeration libreta/old | `libreta` |  |  | `esp_code` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:plane -->

<!-- BEGIN GENERATED options:grid (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--func` | integer，必填 |  |  |  | `func` |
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
| `--stats` | flag |  |  |  | 仅 CLI |
| `--unit` | enumeration bohr/angstrom | `bohr` |  |  | `unit` |
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
| `--edr-d` | real | `0.85` | bohr |  | `edr_d` |
| `--ref` | string | `0,0,0` | bohr |  | `ref` |
| `--user` | integer | `0` |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
| `--esp-code` | enumeration libreta/old | `libreta` |  |  | `esp_code` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:grid -->

- `line`：两个原子之间（两端各延伸 `--aug` Bohr），或两个显式给定的点之间；末尾加 `A` 表示单位是埃。
- `plane`：由三个点、三个原子，或某个坐标轴平面在给定位置定义。`--n` 是沿两个方向的点数。
- `grid`：三维格点，由质量档、点数，或显式的原点、间距和点数定义。`--aug` 把包围盒向分子外侧扩展。`--stats` 打印函数值的统计量。
- 周期体系（读入的文件带晶胞）：所有函数按原版对邻近胞镜像求和。`grid` 的 `--quality` 和单独的 `--spacing D` 生成沿晶胞向量、覆盖一个晶胞的格点（原版 setgrid 选项 1–4）；`--origin x,y,z --lengths a,b,c [--spacing D]` 是选项 9（长度为 0 时取晶胞长度）。ESP 对周期体系报错。

## 原子电荷

```
openmtf charge <file> --method M [--frag1 1,3-5] [--atmrad DIR] [--chg FILE] [--net-charge Q]
               [--eem-set 1-4] [--qeq-variant 1-3] [--eqeq] [--pbc-grid 1] [--pbc-spacing 0.2] [--atoms LIST] [--esp-type 1|2] [--fit-radii 1|2]
               [--mk-density D] [--mk-layers a,b,..] [--chelpg-spacing B] [--chelpg-extension B]
               [--resp-one-stage] [--resp-grid 1|2] [--resp-eqv 0|2] [--resp-eqv-file F] [--resp-chgcons-file F]
               [--cmbis-grid Q] [--cmbis-constraint N] [--cmbis-dblint] [--cmbis-plot FILE] [--cmbis-mpl]
               [--out FILE] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:charge (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--method` | integer 1/2/5/6/7/8/9/10/11/12/13/15/16/-16/17/18/19/20/21/22/23/24，必填 |  |  |  | `method` |
| `--frag1` | index_set |  |  | 从 1 起 | `frag1` |
| `--atmrad` | string |  |  |  | `atmrad` |
| `--chg` | string |  |  |  | `chg` |
| `--net-charge` | real |  |  |  | `net_charge` |
| `--eem-set` | integer 1/2/3/4 | `2` |  |  | `eem_set` |
| `--qeq-variant` | integer 1/2/3 | `1` |  |  | `qeq_variant` |
| `--eqeq` | flag |  |  |  | `eqeq` |
| `--pbc-grid` | integer | `1` |  |  | `pbc_grid` |
| `--pbc-spacing` | real | `0.2` | bohr |  | `pbc_spacing` |
| `--atoms` | index_set |  |  | 从 1 起 | `atoms` |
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
| `--out` | string |  |  |  | 仅 CLI |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:charge -->

`--method` 是 Multiwfn 主菜单 7 的选项号。已实现：`1 2 5 6 7 8 9 10 11 12 13 15 16 -16 17 18 19 20 21 22 23 24`。

| 方法 | 选项号 |
|---|---|
| Mulliken | 5 |
| Löwdin | 6 |
| SCPA | 7 |
| Stout–Politzer | 8 |
| Bickelhaupt | 9 |
| CHELPG | 12 |
| MK | 13 |
| EEM | 17 |
| RESP | 18 |
| Gasteiger（PEOE） | 19 |
| MBIS | 20 |
| cMBIS（带原子多极矩的 MBIS） | 21 |
| EMBIS | 22 |
| AEMBIS | 23 |
| QEq / EQeq | 24 |

`--frag1` 定义一个片段，报告它的电荷和布居。`--chg` 把电荷写成 `.chg` 文件。`--eem-set` 到 `--eqeq` 属于只依赖结构的方法 17、19、24；`--esp-type` 到 `--chelpg-extension` 属于 ESP 拟合方法；`--resp-*` 属于 RESP；`--cmbis-*` 属于 cMBIS。cMBIS 一族的电荷还可以写成 `.mbis_mpl`、`.embis_mpl` 或 `.aembis_mpl` 参数文件。

周期体系：1、16、−16 照原版在沿晶胞的均匀格点上做 Hirshfeld（`--pbc-spacing` 是格点间距，Bohr；`--pbc-grid` 只支持 1）；17、24 用 3D Ewald、2D 修正 Ewald 或 1D 晶格求和；5–9 的重叠矩阵对邻近胞镜像求和；2、10、11、12、13、18 照原版报错。15、20–23 对周期体系尚未实现，会报错。

```
openmtf chgint <file.chg> --frag1 LIST --frag2 LIST [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:chgint (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--frag1` | index_set，必填 |  |  | 从 1 起 | `frag1` |
| `--frag2` | index_set，必填 |  |  | 从 1 起 | `frag2` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:chgint -->

从 `.chg` 文件读入点电荷，计算两个片段之间的静电相互作用能（菜单 7 选项 −2）。

## 轨道成分

```
openmtf orbcomp <file> --method M [--orbitals 1,2] [--loba-threshold P] [--mloba] [--frag1 ...] [--frag2 ...]
                [--atmrad DIR] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:orbcomp (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--method` | integer 1/2/3/4/5/6/8/9/10/100，必填 |  |  |  | `method` |
| `--orbitals` | int_list |  |  | 从 1 起 | `orbitals` |
| `--loba-threshold` | real | `50` |  |  | `loba_threshold` |
| `--mloba` | flag |  |  |  | `mloba` |
| `--frag1` | index_set |  |  | 从 1 起 | `frag1` |
| `--frag2` | index_set |  |  | 从 1 起 | `frag2` |
| `--atmrad` | string |  |  |  | `atmrad` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:orbcomp -->

`--method` 是 Multiwfn 主菜单 8 的选项号：`1 2 3 4 5 6 8 9 10 100`。方法 1、2、3 是矩阵类成分分析，4、5、6 是片段类。方法 `100` 是 LOBA 氧化态分析，`--loba-threshold` 是百分比阈值，`--mloba` 表示 mLOBA。

## 键级与原子重叠矩阵

```
openmtf bondorder <file> --method M [--atoms ...] [--bod-mode 1-4] [--bod-file F] [--bod-energy 0|1|2] [--bod-fock F]
                  [--bod-out NAdOs.mwfn] [--ibsi-grid 1-5] [--ibsi-igm 1|2|-1] [--orbital K] [--out bndmat.txt]
                  [--mcbo-type 0|1|2] [--frag1 ...] [--frag2 ...] [--pbc-spacing S] [--nthreads N]
                  [--json | --json-envelope | --json-legacy]
openmtf aom <file> [--out AOM.txt] [--pbc-spacing S] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:aom (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--out` | string |  |  |  | `out` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--pbc-spacing` | real | `0.0` | bohr |  | `pbc_spacing` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:aom -->

<!-- BEGIN GENERATED options:bondorder (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--method` | integer 1/2/3/4/5/6/7/8/10/11/20，必填 |  |  |  | `method` |
| `--atoms` | index_set |  |  | 从 1 起 | `atoms` |
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
| `--bod-mode` | integer 1/2/3/4 | `1` |  |  | `bod_mode` |
| `--bod-file` | string |  |  |  | `bod_file` |
| `--bod-energy` | integer 0/1/2 | `0` |  |  | `bod_energy` |
| `--bod-fock` | string |  |  |  | `bod_fock` |
| `--bod-out` | string | `NAdOs.mwfn` |  |  | `bod_out` |
| `--ibsi-grid` | integer 1/2/3/4/5 | `2` |  |  | `ibsi_grid` |
| `--ibsi-igm` | integer | `0` |  |  | `ibsi_igm` |
| `--mcbo-type` | integer 0/1/2 | `0` |  |  | `mcbo_type` |
| `--frag1` | index_set |  |  | 从 1 起 | `frag1` |
| `--frag2` | index_set |  |  | 从 1 起 | `frag2` |
| `--pbc-spacing` | real |  | bohr |  | `pbc_spacing` |
| `--out` | string |  |  |  | 仅 CLI |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:bondorder -->

`--method` 是 Multiwfn 主菜单 9 的选项号：`1 2 3 4 5 6 7 8 10 11 20`。

| 方法 | 选项号 |
|---|---|
| Mayer | 1 |
| Wiberg | 3 |
| Mulliken | 4 |
| 逐轨道两中心 Mulliken 键级 | 5 |
| 模糊键级 FBO | 7 |
| Laplacian 键级 LBO | 8 |
| 本征键强指标 IBSI | 10 |
| BOD / NAdO 分析 | 20 |

`--bod-mode`、`--bod-file`、`--bod-energy`、`--bod-fock` 和 `--bod-out` 属于方法 20；`--ibsi-grid` 和 `--ibsi-igm` 属于方法 10。NAdO 能量用 `--bod-energy 1` 从输入轨道构造 Fock 矩阵，`--bod-energy 2` 从 `--bod-fock` 读入，`--bod-energy 0` 保持为零。`--bod-out` 指定导出的 `.mwfn` 文件（默认 `NAdOs.mwfn`）。`aom` 写出占据轨道的原子重叠矩阵（`AOM.txt`，主功能 15 选项 3）。

## NBO 输出

```
openmtf nbo <NBO-output> [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:nbo (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:nbo -->

读入 NBO 输出文件，报告 NAO 分析（NAO 布居、NAO/MO 和 NAO/NAO 矩阵）。

## 激发态输出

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--details` | flag |  |  |  | `details` |
| `--wfn` | string |  |  |  | `wfn` |
| `--state` | integer | `1` |  | 从 1 起 | `state` |
| `--tdm` | flag |  |  |  | `tdm` |
| `--nto` | flag |  |  |  | `nto` |
| `--tdm-type` | integer 1/2 | `1` |  |  | `tdm_type` |
| `--tdm-out` | string | `tdmat.txt` |  |  | `tdm_out` |
| `--nto-out` | string | `NTO.mwfn` |  |  | `nto_out` |
| `--delta-r` | flag |  |  |  | `delta_r` |
| `--delta-r-out` | string | `delta_r.txt` |  |  | `delta_r_out` |
| `--dipole-decomp` | flag |  |  |  | `dipole_decomp` |
| `--dipole-type` | enumeration electric/magnetic | `electric` |  |  | `dipole_type` |
| `--state2` | integer |  |  | 从 1 起 | `state2` |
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
| `--frag` | index_set |  |  | 从 1 起 | `frag` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:excitation -->

从 Gaussian、ORCA、GAMESS-US、Firefly、BDF 或 Multiwfn 纯文本激发态文件读取激发能、多重度、振子强度和 MO 对系数。GAMESS-US/Firefly 输出（`.gms`）可以同时作为 `--wfn`。GAMESS-US、Firefly、BDF 的闭壳层系数会换算到 Gaussian 的归一化（0.5）。BDF 只打印大于 `cthrd`（默认 0.1）的系数；它的激发态按打印顺序编号；用了对称性时，轨道按能量重新编号，`--wfn` 文件的轨道也须按能量排列，否则请用 C(1) 群计算。`--details` 还会打印每个 MO 对。配合 `--wfn` 和 `--state`，可构造跃迁密度矩阵与 NTO（`--tdm`、`--nto`）、计算 Δr（`--delta-r`）、把电跃迁偶极分解为 MO 对/基函数/原子贡献（`--dipole-decomp`）、用重复的 `--frag` 运行 Mulliken IFCT/CTS（`--ifct`、`--cts`）、写出 Mulliken 原子跃迁电荷（`--transcharge`）、列出主要 MO 跃迁（`--major-transitions`）、计算 Λ 指标（`--lambda`）、运行基于格点的 ghost-hunter 分析（`--ghost-hunter`），并用外点电荷计算密度极化（`--density-polarization`，重复 `--charge x,y,z,q`；坐标为埃，电荷为 e）。JSON 包含数值结果，相应文本文件和可选 cube 作为产物写出。

限制性开壳层（ROHF）参考态通过共享空间轨道支持；β 电子可以跃迁到单占轨道，NTO 按 α、β 两套轨道写出。自旋翻转态分别保留左侧占据和右侧虚拟自旋块：可用 Δr、Λ、主要跃迁标签、空穴/电子、态间偶极、激发态自然轨道和密度极化。由自旋正交性，基态跃迁电/磁偶极和跃迁密度为零，因此 `--dipole-decomp` 报告零，密度极化贡献也为零。`--tdm`、`--nto` 及需要基态跃迁密度的分析会以明确错误拒绝自旋翻转态。JSON 贡献项含 `left_spin`、`right_spin`（0 = α+β，1 = α，2 = β）。

`--state-dipoles` 给出各态及态与态之间的（跃迁）偶极矩（`transdipmom.txt`）、供 `openmtf polar --type sos` 使用的输入（`SOS.txt`）和每个态的总偶极矩（`dipmom.txt`）。`--dipole-type magnetic` 对它和 `--dipole-decomp` 都有效；`--state2 N` 分解 `--state` 与态 N 之间的偶极。`--natural-orbitals` 写出激发态的自然轨道。`--g-factor ecd|cpl` 由 Gaussian 或 ORCA 输出里的跃迁矩计算不对称因子，不需要 `--wfn`。

`--hole-electron` 在格点上做完整的空穴-电子分析：积分、Sm 与 Sr、质心、D/H/t 指标、HDI/EDI、跃迁矩和 ghost-hunter 指标（`hole_electron.txt`）。`--he-cubes` 取 `all` 或以下名字的列表：`hole`、`hole-local`、`hole-cross`、`electron`、`electron-local`、`electron-cross`、`sm`、`sr`、`transdens`、`transdip-x|y|z|norm`、`cdd`、`cele`、`chole`、`magdip-x|y|z|norm`。`--he-magnetic` 加算跃迁磁偶极密度，`--he-coulomb` 计算 Cele 与 Chole 之间的库仑吸引能（只支持孤立体系）。格点用 `--ghost-grid-quality`、`--ghost-aug3d`、`--ghost-cross-threshold`、`--ghost-nthreads` 设置。`--he-mo`、`--he-basis`、`--he-atoms mulliken|hirshfeld` 分别列出轨道、基函数、原子及 `--frag` 片段的贡献（`he_atm.txt`、不含氢的 `he_atmnoh.txt`、`he_frag.txt`）。

`--set-coeff 'I->J=C'` 在其他分析之前修改 `--state` 的组态系数；I、J 是轨道序号、范围或 `*`，非限制性参考态要带 A 或 B，箭头用 `->`、`<-`，或用 `<>` 表示两个方向都改。`--pairs C` 列出系数绝对值不小于 C 的轨道对，`--export-state` 把该态写成纯文本激发文件。`--transition-matrix` 把跃迁密度矩阵收缩到原子（或 `--frag` 片段）：1 平方和，2 平方和开方，3 绝对值之和，4 按 Chem. Rev. 102, 3171 (2002)。`tmat.txt` 默认不含氢，其余原子连续编号；加 `--tm-hydrogens` 则包含氢。输入文件也可以是 `tdmat*.txt`、`AAtrdip*.txt` 或 `atmCTmat.txt`，按文件名识别。`--ct` 对密度差的格点文件做电荷转移分析，例如 `openmtf excitation CDD.cub --ct --ct-cubes`，不需要 `--wfn`。

## 光谱

```
openmtf spectrum <Gaussian/ORCA/BDF/CP2K/纯文本文件> --type ir|raman|uv-vis|ecd|vcd|roa|nmr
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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--type` | enumeration ir/raman/uv-vis/ecd/vcd/roa/nmr，必填 |  |  |  | `type` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:spectrum -->

从 Gaussian、ORCA、BDF、CP2K 或 Multiwfn 纯文本文件读取谱线，并用 Lorentzian、Gaussian 或 pseudo-Voigt 函数展宽。振动光谱使用 cm^-1；电子光谱可使用 eV、nm 或 1000 cm^-1；NMR 使用 ppm。`--uv-direction` 选择 Cartesian 分量或任意向量偏振的 UV-Vis。`--contributions` 写出总曲线及通过 `--contribution-threshold` 筛选的逐跃迁贡献列。重复 `--mix FILE=WEIGHT` 可加入加权混合体系；`curveall.txt` 保存各体系曲线。

## 态密度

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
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
| `--frag` | index_set |  |  | 从 1 起 | `frag` |
| `--frag-basis` | index_set |  |  | 从 1 起 | `frag_basis` |
| `--frag-mo` | index_set |  |  | 从 1 起 | `frag_mo` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:dos -->

`--type` 选择计算内容：`dos` 为 TDOS 及 PDOS/OPDOS；`cohp` 为两个片段之间或最近邻原子之间的 COHP；`ldos`、`ldos-line` 为某点或沿一条线的局域 DOS（坐标单位 Bohr）；`pes` 为光电子能谱（固定用 eV）。输入可以是带基函数的波函数文件、用了 `pop=full` 的 Gaussian 输出，或 `.txt`/`.dat` 能级文件：第一行是能级数和类型，之后每行一个能级（类型 1/3：能量和占据数，单位 a.u./eV；2/4：再加强度和 FWHM）。`--levels` 会写出这种文件。片段最多 10 个，重复使用 `--frag`（原子）、`--frag-basis`（基函数）或 `--frag-mo`（轨道）来定义。选项的生效顺序是单位、FWHM、`--set`、平移；明确给出的 `--xlow`/`--xhigh` 不随平移移动。导出的 COHP 是 -COHP。

## （超）极化率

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--type` | enumeration parse/sos/vectors/density/inputs | `parse` |  |  | `type` |
| `--order` | enumeration alpha/beta/gamma/delta | `alpha` |  |  | `order` |
| `--task` | integer 1/2/3/4/5/6/7 | `1` |  |  | `task` |
| `--unit` | enumeration au/si/esu | `au` |  |  | `unit` |
| `--frequency` | integer |  |  | 从 1 起 | `frequency` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:polar -->

- `parse`（默认）：读 Gaussian `polar` 任务的输出（需要 `#P`），给出极化率和超极化率。`--task` 是任务种类：1 为 HF/DFT（alpha、beta），2 为 MP2/TDDFT，3 为 `polar=cubic`，4 为 CCSD，5 为 `polar=doublenumer`，6 为只有能量，7 为 `polar=gamma`。`--frequency K` 取含频任务的第 K 个频率（第 1 个是静态）。
- `sos`：态求和。输入为 Gaussian 激发态输出（只能算 alpha）或文本文件：第一行是态数，接着每个态一行 `序号 能量(eV)`，再按 i <= j 逐对给出偶极积分 `i j x y z`（0 为基态；态数写成负数时只给 0-j）。频率单位为 a.u.，末尾加 `nm` 则按 nm。
- `vectors`：单位球面和矢量表示，写成 VMD 脚本；输入为 `--tensors` 写出的张量文件。
- `inputs`、`density`：生成有限电场下的 Gaussian 输入；再由算出的 `.wfx` 得到（超）极化率密度，写成 cube。

原子极化率（24 -> 4）用 `openmtf fuzzy --task 13`。

## 弱相互作用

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--type` | integer，必填 |  |  |  | `type` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:aigm -->

<!-- BEGIN GENERATED options:anci (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--frames` | string |  |  |  | `frames` |
| `--grid-quality` | integer | `1` |  |  | `grid_quality` |
| `--scatter` | flag |  |  |  | `scatter` |
| `--cubes` | flag |  |  |  | `cubes` |
| `--tfi` | flag |  |  |  | `tfi` |
| `--avgdens` | flag |  |  |  | `avgdens` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:anci -->

<!-- BEGIN GENERATED options:vdwpot (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--probe` | integer | `6` |  | 从 1 起 | `probe` |
| `--grid-quality` | integer | `1` |  |  | `grid_quality` |
| `--cubes` | flag |  |  |  | `cubes` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:vdwpot -->

<!-- BEGIN GENERATED options:weak (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--option` | integer 1/2/4/5，必填 |  |  |  | `option` |
| `--grid-quality` | integer | `1` |  |  | `grid_quality` |
| `--scatter` | flag |  |  |  | `scatter` |
| `--cubes` | flag |  |  |  | `cubes` |
| `--set-within` | string |  |  |  | `set_within` |
| `--set-outside` | string |  |  |  | `set_outside` |
| `--restore` | flag |  |  |  | `restore` |
| `--screen-covalent` | flag |  |  |  | `screen_covalent` |
| `--f2-range` | string |  |  |  | `f2_range` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:weak -->

<!-- BEGIN GENERATED options:igm (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--type` | integer 1/-1/2 | `1` |  |  | `type` |
| `--frag` | string，必填 |  |  |  | `frag` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:igm -->

这些对应 Multiwfn 主功能 20。`--grid-quality 1|2|3` 是 Multiwfn 的低、中、高格点质量。

| 命令 | 选项 | 分析 |
|---|---|---|
| `weak` | 1 | NCI：sign(λ₂)ρ 和 RDG |
| `weak` | 2 | 前体 NCI |
| `weak` | 4 | IRI |
| `weak` | 5 | DORI |
| `anci` | 3 | 轨迹各帧的 aNCI |
| `vdwpot` | 6 | 探针原子的 vdW 势（`--probe`，元素序号） |
| `igm` | 10 / −10 / 11 | IGM（`--type 1`）、mIGM（`-1`）、IGMH（`2`） |
| `aigm` | 12 / −12 | aIGM（`--type 1`）、amIGM（`-1`） |

`--scatter` 把散点写到 `output.txt`。`--cubes` 写 cube 文件：`weak` 是 `func1.cub` 和 `func2.cub`；`igm` 是 `sl2r.cub`、`dg_inter.cub` 及该分析的其他格点；`vdwpot` 是 `repul.cub`、`disp.cub` 和 `vdW.cub`；`aigm` 和 `anci` 是各平均格点。`--set-*`、`--screen-*` 和 `--restore` 选项按 sign(λ₂)ρ 的区间修改函数值，作用同原版的后处理菜单。

## 格点处理

```
openmtf gridproc <grid-file> --option 0-20 [--value V] [--value2 V] [--range a,b] [--range2 a,b] [--file2 F]
                 [--calc 1-22] [--var X|Y|Z] [--atoms LIST] [--frag1 LIST] [--frag2 LIST] [--points 9 numbers]
                 [--tol T] [--no-project] [--region 0-3] [--vrange a,b] [--cyl 7 numbers] [--sphere 4 numbers]
                 [--dir X|Y|Z] [--interp curve,pos] [--fractions a,b,c] [--wrap] [--dup n1,n2,n3] [--dup-atoms]
                 [--export out.cub] [--vasp-second] [--chg-density] [--locpot-esp] [--locpot-au]
                 [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:gridproc (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--option` | integer 0/1/2/3/4/5/6/7/8/9/10/11/12/13/14/15/16/17/18/19/20，必填 |  |  |  | `option` |
| `--value` | real |  |  |  | `value` |
| `--value2` | real |  |  |  | `value2` |
| `--range` | string |  |  |  | `range` |
| `--range2` | string |  |  |  | `range2` |
| `--file2` | string |  |  |  | `file2` |
| `--calc` | integer |  |  |  | `calc` |
| `--var` | string | `X` |  |  | `var` |
| `--atoms` | index_set |  |  | 从 1 起 | `atoms` |
| `--frag1` | index_set |  |  | 从 1 起 | `frag1` |
| `--frag2` | index_set |  |  | 从 1 起 | `frag2` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:gridproc -->

对格点文件（cube、.grd、.vti、.dx、CHGCAR/CHG/ELFCAR/LOCPOT）执行 Multiwfn 主功能 13 的操作；`--vasp-second`、`--chg-density`、`--locpot-esp`、`--locpot-au` 回答原版读 VASP 文件时的提问。每个选项接受的输入就是原版逐项询问的那些；各选项的完整输入清单见 `cpp/include/openmtf/gridproc.hpp` 的注释。

| 选项 | 操作 |
|---|---|
| 0 | 把格点导出为 cube 文件（`--export`，本选项必填） |
| 1 | 全部点写到 `output.txt`（埃） |
| 2、3、4 | 最接近给定位置的 XY、YZ 或 XZ 平面上的点 |
| 5、6、7 | 某范围内 XY、YZ 或 XZ 平面的平均 |
| 8、9 | 投影到过三个原子（8）或三个点（9）的平面 |
| 10 | 函数值落在某个区间内的点 |
| 11 | 格点数据计算，子选项 1–22（`--calc`） |
| 12 | 在函数值与给定值相差不超过某百分比的点处，取另一个格点的值 |
| 13 | 把给定原子的 vdW 半径若干倍以外（或以内）的点设为某值 |
| 14 | 把两个片段重叠区以外的点设为某值 |
| 15 | 把某个区间内的函数值设为某值 |
| 16 | 把一个函数值区间缩放到另一个区间 |
| 17 | 统计量：全部点，或长方体、圆柱、球内（`--region`） |
| 18 | 沿 X、Y 或 Z 的积分曲线 |
| 19 | 按盒子的分数平移格点 |
| 20 | 复制格点 |

带计算值的屏幕行打印到标准输出。原版写出的文件（`output.txt`、`grid.xyz`、`intcurve.txt`、`locintcurve.txt`、`pleavgcurve.txt`）写到当前目录。`--export PATH` 在操作之后另外把格点写成 cube 文件。

## 拓扑分析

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--func` | integer |  |  |  | `func` |
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
| `--user` | integer |  |  |  | `user` |
| `--user-par` | string |  |  |  | `user_par` |
| `--iri-type` | integer |  |  |  | `iri_type` |
| `--set` | string |  |  |  | `set` |
| `--restore-defaults` | flag |  |  |  | `restore_defaults` |
| `--search-atoms` | index_set |  |  | 从 1 起 | `search_atoms` |
| `--search-frags` | string |  |  |  | `search_frags` |
| `--search` | integer 2/3/4/5 |  |  |  | `search` |
| `--start` | string |  |  |  | `start` |
| `--start-atoms` | index_set |  |  | 从 1 起 | `start_atoms` |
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
| `--shannon` | index_set |  |  | 从 1 起 | `shannon` |
| `--curvature` | string |  |  |  | `curvature` |
| `--measure` | string |  |  |  | `measure` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:topo -->

Multiwfn 主功能 2。选项就是原版菜单里的操作，按给出的顺序执行，每个都可以重复（`--search 2 --search 3`）。各操作对应的菜单项见 `openmtf help topo`。屏幕文本在最后一个操作之后打印。操作写出的文件（`CPs.txt`、`paths.txt`、`CPprop.txt`、`bpcp.txt`、`surpath.txt`）写到当前目录；后面的操作可以读前面写出的文件（`--cps-txt ... --load-cps CPs.txt`）。`--json` 输出报告、写出的文件、临界点（`cps`：类型和坐标，Bohr）和 `num_paths`。

Python 中 `openmtf.run("topo", path, search=2, summary=True)` 按关键字的顺序执行；重复的操作写成 `steps=[("search", 2), ("search", 3), ("summary", True)]`。

## 盆分析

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--method` | integer |  |  |  | `method` |
| `--minima` | flag |  |  |  | `minima` |
| `--clus-value` | real |  |  |  | `clus_value` |
| `--clus-dist` | integer |  |  |  | `clus_dist` |
| `--lowval` | integer |  |  |  | `lowval` |
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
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
| `--cluster` | index_set |  |  | 从 1 起 | `cluster` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:basin -->

Multiwfn 主功能 17（`--aim-charges`、`--aim-di` 对应 7 → 14、9 → 12）。输入可以是波函数，也可以是 cube 文件（格点数据，用 `--regen` 由它生成盆）。与 `topo` 一样，选项是按顺序执行的操作。文件（`basinana.txt`、`basinana.cub`、`LIDI.txt`、`BOM.txt`、`AOM.txt`、`multipole.txt`、`atom_moment.txt`、`attractors.*`、`basin*.cub`、`orbcomp.txt`、`<name>.chg`）写到当前目录；`--load` 读之前 `--export` 写出的 `basinana.txt` 和 `basinana.cub`（同一次运行或目录中已有的）。`--chg` 必须紧跟在 `--aim-charges` 后面。`--json` 另给出函数、吸引子和格点。

## 表面分析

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:surface -->

Multiwfn 主功能 12。选项是按顺序执行的操作（先定义与设置，再 `--analyze`，再后处理）。写成 `[value]` 的选项只在下一个参数不以 `--` 开头时取它作为值。文件（`surf.cub`、`surfanalysis.txt/.pdb`、`vtx.*`、`extrema.pqr`、`locsurf.pqr`、`mapfunc.cub`、`selsurf.pqr`、`surfbasin.pdb`、`tri.pdb`、指纹图文件）写到当前目录。`--json` 另给出顶点数、三角形数、面积（Bohr²）和体积（Bohr³）。

## 几何与波函数会话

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:geom -->

<!-- BEGIN GENERATED options:modwfn (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:modwfn -->

`geom` 和 `modwfn` 按给定顺序执行动作。参数语法见 `cpp/include/openmtf/geometry.hpp` 与 `cpp/include/openmtf/modwfn.hpp`。Python 使用同一套注册表关键字；重复的有序动作传 `steps=[(keyword, value), ...]`。`openmtf.run()` 把文件作为 artifacts 返回，Python 不落盘。

## AdNDP、CDA、CDFT、ETS-NOCV 与其他分析

```
openmtf adndp <NBO-output> --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf cda <complex> --frags "F1;F2;..." --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf cdft <file> --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf etsnocv <complex> --frags "F1;F2;..." --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
openmtf other <file> --actions "A;B;..." [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:adndp (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:adndp -->

<!-- BEGIN GENERATED options:cdft (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:cdft -->

<!-- BEGIN GENERATED options:other (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:other -->

<!-- BEGIN GENERATED options:etsnocv (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--frags` | string |  |  |  | `frags` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:etsnocv -->

<!-- BEGIN GENERATED options:cda (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--actions` | string |  |  |  | `actions` |
| `--frags` | string |  |  |  | `frags` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:cda -->

动作语法见 `adndp.hpp`、`cda.hpp`、`cdft.hpp`、`ets_nocv.hpp` 和 `otherfunc.hpp`。CLI 把产物写到当前目录；Python 在 canonical envelope 中返回相同的文本和文件内容。

## 模糊原子空间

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

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--task` | integer，必填 |  |  |  | `task` |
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
| `--orbital` | integer |  |  | 从 1 起 | `orbital` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:fuzzy -->

Multiwfn 主功能 15。每次调用执行一个任务；Python 把生成文件作为 artifacts 返回。

## 导出文件

```
openmtf export <file> --format FORMAT --out FILE [--orca] [--bohr] [--fock gen|FILE] [--date TEXT]
                [--mwfn-matrices 0|1|2] [--zmat 0|1|2] [--guess] [--custom Q,M,ATOMS] [--bq Q,M,ATOMS]
                [--template FILE] [--mopac KEYS] [--dalton-guess N] [--mol-out FILE] [--bndmat FILE]
                [--orca-input KEYS] [--psi4 KEYS] [--cp2k KEYS] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:export (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--format` | string，必填 |  |  |  | `format` |
| `--out` | string，必填 |  |  |  | `out` |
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
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:export -->

写出波函数、结构和量子化学输入文件（Multiwfn 主功能 100 选项 2）。

## SCF 监视表

```
openmtf scfmon <Gaussian-output> [--last N] [--nthreads N] [--json | --json-envelope | --json-legacy]
```

<!-- BEGIN GENERATED options:scfmon (tools/api/check_consistency.py --write-generated) -->

| 选项 | 类型 | 默认值 | 单位 | 序号 | Python |
|---|---|---|---|---|---|
| `--last` | integer | `0` |  |  | `last` |
| `--nthreads` | integer | `1` |  |  | `nthreads` |
| `--json` | flag |  |  |  | 仅 CLI |
| `--json-legacy` | flag |  |  |  | 仅 CLI |
| `--json-envelope` | flag |  |  |  | 仅 CLI |

<!-- END GENERATED options:scfmon -->

从 Gaussian 输出中打印 SCF 收敛表（Multiwfn 主功能 100 选项 6）。
