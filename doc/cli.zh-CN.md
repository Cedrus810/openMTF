# 命令行

[English](cli.md)

可执行文件是 `build/apps/openmtf/openmtf`。不带参数运行会打印用法说明。

## 通用规则

- 除特别说明外，`<file>` 是波函数文件：`.wfn`、`.wfx`、`.fch`/`.fchk`、`.molden`/`.molden.input`、`.mwfn`。
- 命令行上的坐标默认单位是 Bohr，给出 `--unit angstrom` 时为埃。例外是 `gridproc`：它的长度单位是埃，与原版的提示一致。
- 原子序号和轨道序号从 1 开始。
- 列表用逗号分隔：`--orbitals 1,2`、`--frag1 1,3-5`。
- `--nthreads` 设定 OpenMP 线程数，默认 1；给 0 时取物理核数。不读 `OMP_NUM_THREADS`。
- 部分命令接受 `--json`，此时输出一个 JSON 对象，而不是原版的屏幕文本。
- 输出文件写到当前目录，文件名与原版相同，除非给出 `--out` 或 `--cube`。

## 波函数信息

```
openmtf info      <file> [--json] [--with-coef]
openmtf orthonorm <file> [--json]
```

`info` 打印体系概况（原子、基组、轨道、EDF）。`--with-coef` 带上轨道系数。`orthonorm` 打印对文件中各轨道 C S Cᵀ 偏离单位阵的最大值。

## 点上的密度和轨道

```
openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]
              [--orbitals i,j,...] [--nthreads N] [--json]
```

打印每个点上的电子密度、α 和 β 密度、自旋密度；`--deriv 1` 另加梯度，`--deriv 2`（默认）另加 Hessian。`--orbitals` 附加所列轨道的值。点文件每行一个点，写成 `x y z` 或 `x,y,z`。

## 点上的实空间函数

```
openmtf func <file> --func N (--xyz X Y Z | --points-file F) [--unit bohr|angstrom]
              [--orbital k] [--edr-d D] [--esp-code libreta|old] [--nthreads N] [--json]
```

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

`--edr-d` 是函数 20 的长度尺度 *d*。`--esp-code` 选择原版两套 ESP 代码中的哪一套来算函数 12（默认 `libreta`，同 Multiwfn 主功能 3–5；`old` 同主功能 1）。

## 点报告

```
openmtf point-report <file> (--xyz X Y Z [--unit bohr|angstrom] | --atom N) [--func N]
                     [--orbital k] [--alie-decomp] [--json]
```

某个点或某个原子核处的全性质，屏幕格式同 Multiwfn 主功能 1。

## 全空间积分

```
openmtf integrate <file> --func N [--radpot 75] [--sphpot 434] [--radcut 10] [--per-atom] [--nthreads N] [--json]
openmtf intgrid   <file> [--radpot 75] [--sphpot 434] [--radcut 10] [--out intpt.txt]
```

`integrate` 在 Becke 格点上对函数做全空间积分；`--per-atom` 另打印各原子的贡献。`--radpot` 和 `--sphpot` 是每个原子的径向点和球面点数，`--radcut` 是径向截断（Bohr）。`intgrid` 按原版的 `intpt.txt` 格式写出格点本身。

## 线、面、格点

```
openmtf line  <file> --func N (--atoms a,b [--aug 1.5] | --points x1,y1,z1,x2,y2,z2[A]) [--unit bohr|angstrom]
               [--npts N] [--out line.txt]
openmtf plane <file> --func N (--points "P1;P2;P3" | --atoms a,b,c | --axis xy|xz|yz --at V)
               [--unit bohr|angstrom] [--n 100,100] [--aug 4.5] [--parallel-atoms a,b,c --distance D --length L] [--out plane.txt]
openmtf grid  <file> --func N (--quality low|medium|high | --counts nx,ny,nz | --origin x,y,z --spacing d[,dy,dz] --n nx,ny,nz)
               [--unit bohr|angstrom] [--aug 6] [--cube out.cub] [--stats]
```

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
               [--nthreads N] [--json]
```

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
openmtf chgint <file.chg> --frag1 LIST --frag2 LIST [--json]
```

从 `.chg` 文件读入点电荷，计算两个片段之间的静电相互作用能（菜单 7 选项 −2）。

## 轨道成分

```
openmtf orbcomp <file> --method M [--orbitals 1,2] [--loba-threshold P] [--mloba] [--frag1 ...] [--frag2 ...]
                [--atmrad DIR] [--nthreads N] [--json]
```

`--method` 是 Multiwfn 主菜单 8 的选项号：`1 2 3 4 5 6 8 9 10 100`。方法 1、2、3 是矩阵类成分分析，4、5、6 是片段类。方法 `100` 是 LOBA 氧化态分析，`--loba-threshold` 是百分比阈值，`--mloba` 表示 mLOBA。

## 键级与原子重叠矩阵

```
openmtf bondorder <file> --method M [--atoms ...] [--bod-mode 1-4] [--bod-file F] [--ibsi-grid 1-5] [--ibsi-igm 1|2|-1]
                  [--out bndmat.txt] [--mcbo-type 0|1|2] [--frag1 ...] [--frag2 ...] [--nthreads N] [--json]
openmtf aom <file> [--out AOM.txt] [--nthreads N]
```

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

`--bod-mode` 和 `--bod-file` 属于方法 20，`--ibsi-grid` 和 `--ibsi-igm` 属于方法 10。`aom` 写出占据轨道的原子重叠矩阵（`AOM.txt`，主功能 15 选项 3）。

## NBO 输出

```
openmtf nbo <NBO-output> [--json]
```

读入 NBO 输出文件，报告 NAO 分析（NAO 布居、NAO/MO 和 NAO/NAO 矩阵）。

## 弱相互作用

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
openmtf gridproc <file.cub> --option 0-20 [--value V] [--value2 V] [--range a,b] [--range2 a,b] [--file2 F]
                 [--calc 1-22] [--var X|Y|Z] [--atoms LIST] [--frag1 LIST] [--frag2 LIST] [--points 9 numbers]
                 [--tol T] [--no-project] [--region 0-3] [--vrange a,b] [--cyl 7 numbers] [--sphere 4 numbers]
                 [--dir X|Y|Z] [--interp curve,pos] [--fractions a,b,c] [--wrap] [--dup n1,n2,n3] [--dup-atoms]
                 [--export out.cub]
```

对 cube 文件执行 Multiwfn 主功能 13 的操作。每个选项接受的输入就是原版逐项询问的那些；各选项的完整输入清单见 `cpp/include/openmtf/gridproc.hpp` 的注释。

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
