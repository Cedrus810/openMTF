# openMTF

[Multiwfn](http://sobereva.com/multiwfn/) 2026.11.29（卢天）的 C++20 重写。

openMTF 把 Multiwfn 的波函数分析重新实现为 C++20 库，附命令行工具（`openmtf`）和 Python 模块（`openmtf`）。计算规则照原版，结果逐值对照原版程序检验。

**状态**：开发中。Multiwfn 主菜单的大部分分析已实现。P5 已加入 Gaussian、ORCA、GAMESS-US/Firefly/BDF（仅激发态）和纯文本的激发态/谱线读入器，Lorentzian/Gaussian/pseudo-Voigt 展宽，以及跃迁密度矩阵、NTO、Δr、电跃迁偶极分解、IFCT/CTS、Mulliken 跃迁电荷、主要 MO 跃迁、Λ 指标、ghost-hunter、完整空穴-电子分析和密度极化分析，以及 DOS/PDOS/COHP/局域 DOS/光电子能谱和（超）极化率；NMR、方向 UV-Vis、多体系光谱和用户自定义实空间函数也已实现；不少分支支持周期体系。验证数字、已知差异和剩余缺口见 [doc/status.zh-CN.md](doc/status.zh-CN.md)。

**这不是原版 Multiwfn。** 本项目是 Multiwfn 兼容行为的独立 C++20 实现，不是原版的直接替代品：没有交互式菜单，也没有带菜单的图形界面；绘图和三维显示从命令行或 Python 生成。

## 目录

- [已实现的功能](#已实现的功能)
- [输入格式](#输入格式)
- [构建](#构建)
- [快速上手](#快速上手)
- [约定](#约定)
- [文档](#文档)
- [验证](#验证)
- [致谢](#致谢)
- [许可与引用](#许可与引用)
- [English](README.md)

## 已实现的功能

方括号里是对应的 Multiwfn 主功能号或菜单选项号。

| 方面 | 内容 |
|---|---|
| 波函数读写 | `.wfn`、`.wfx`、`.fch`/`.fchk`、`.molden`/`.molden.input`、`.mwfn` 读入；cube 文件 |
| 密度 | 电子密度、自旋密度、梯度、Hessian；ECP 原子按原版规则补 EDF 核密度 |
| 积分 | 重叠积分、偶极积分、电子 ESP |
| 实空间函数 | Multiwfn 函数 1–25 和 44 [3、4、5]；用户自定义函数（100）及其泛函和动能密度，见 [doc/user-functions.zh-CN.md](doc/user-functions.zh-CN.md)；能量信息项目 [2000] |
| 点值与报告 | 点上的函数值；点或原子的全性质报告 [1] |
| 积分格点 | Lebedev–Laikov 球面格点、Becke 原子格点、全空间积分 [5] |
| 线、面、格点 | 线和面的剖面、三维格点、cube 导出 [3、4、5] |
| 原子电荷 | 布居菜单的矩阵类、空间类和 ESP 拟合类方法 [7] |
| 轨道成分 | 各类成分分析和 LOBA/mLOBA 氧化态 [8] |
| 键级 | 矩阵类和格点类键级、BOD/NAdO、原子重叠矩阵 [9、15] |
| 外部 NBO 输出 | 读入 NBO 输出文件（NAO 分析）；由 NAOMO 系数重算 NAO/NBO 成分 |
| 格点处理 | 主功能 13 的格点数据操作，选项 0–20 [13] |
| 弱相互作用 | NCI、前体 NCI、IRI、DORI、IGM/mIGM/IGMH、aNCI、aIGM/amIGM、vdW 势 [20] |
| 拓扑分析 | 主功能 2 的临界点、键径及相关报告（`topo`） |
| 盆分析 | 主功能 17（`basin`），含 AIM 电荷与离域指数 |
| 表面分析 | 主功能 12（`surface`） |
| 模糊原子空间 | 主功能 15（`fuzzy`） |
| 几何与波函数会话 | 几何工具、周期操作、波函数修改与轨道工具（`geom`、`modwfn`、`orthonorm`、`intgrid`、`chgint`） |
| AdNDP、CDA、CDFT、ETS-NOCV 等 | `adndp`、`cda`、`cdft`、`etsnocv`、`other`，含 EDA-FF 与 EDA-SBL |
| 导出 | 波函数、结构与量化程序输入文件，主功能 100 选项 2（`export`、`modwfn`） |
| SCF 监视 | Gaussian 输出的 SCF 收敛表，主功能 100 选项 6（`scfmon`） |
| 绘图与三维显示 | 线图、平面图、散点图、矩阵图；分子、等值面、临界点与路径、分子表面、盆（`python3 -m openmtf.viz`，[doc/viz.zh-CN.md](doc/viz.zh-CN.md)） |

未实现：光谱和激发态分析的部分分支（主功能 11、18），交互式菜单和带菜单的 GUI，以及 [doc/status.zh-CN.md](doc/status.zh-CN.md)“未实现”一节列出的分支。

## 输入格式

波函数文件：`.wfn`、`.wfx`、`.fch`/`.fchk`、`.molden`/`.molden.input`、`.mwfn`。其他输入：Gaussian/CP2K cube 文件、`.chg` 文件、NBO 输出文件、多帧 `.xyz` 轨迹（用于 aNCI、aIGM 和 amIGM）。

带晶胞的周期体系可以用于实空间函数、格点、部分布居方法和周期分析；每个命令里哪些选项能在周期体系上运行、哪些会被拒绝，[doc/cli.zh-CN.md](doc/cli.zh-CN.md) 有逐条说明。ESP 只支持孤立体系。

## 构建

需要 CMake 3.24 或更新、支持 OpenMP 的 C++20 编译器（参考构建用 GCC 14）；要 Python 绑定的话还需要 Python 及其开发头文件。第三方依赖（Eigen、libcint、libxc、Catch2、pybind11）由 CMake 按固定版本下载，不会装到构建目录之外。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 16
```

命令行工具是 `build/apps/openmtf/openmtf`。Python 模块在 `build/python`；把它加进 `PYTHONPATH`，或用 `cmake --install build --component python --prefix /path/to/site-packages` 安装。

细节、离线构建和运行测试见 [doc/build.zh-CN.md](doc/build.zh-CN.md)。

## 快速上手

```sh
# 波函数文件概况
openmtf info water.fch

# 某点的密度、梯度、Hessian（默认 Bohr，加 --unit angstrom 改用埃）
openmtf point water.fch --xyz 0 0 0 --deriv 2

# 某点的全性质报告，格式同 Multiwfn 主功能 1
openmtf point-report water.fch --xyz 0 0 0.8 --func 1

# 电子密度全空间积分
openmtf integrate water.fch --func 1

# 三维格点上的电子定域函数，输出 cube 文件
openmtf grid water.fch --func 9 --quality medium --cube ELF.cub

# CHELPG 电荷
openmtf charge water.fch --method 12
```

```python
import sys
sys.path.append("build/python")
import openmtf

w = openmtf.load("water.fch")
rho = w.density([[0.0, 0.0, 0.0]], deriv=1)
print(w.natoms, w.nmo, rho)
```

命令参考：[doc/cli.zh-CN.md](doc/cli.zh-CN.md)。Python 接口：[doc/python.zh-CN.md](doc/python.zh-CN.md)。

## 约定

以下都照 Multiwfn。

- 库和 Python 模块里的坐标单位是 Bohr，接受点坐标的方法可传 `unit="angstrom"`。命令行工具接受 `--unit bohr|angstrom`（默认 Bohr）。
- 轨道序号和原子序号从 1 开始。
- `charge`、`orbcomp`、`bondorder` 的方法编号就是 Multiwfn 主菜单 7、8、9 的选项号。
- 实空间函数编号就是 Multiwfn 函数列表的编号。
- 可调参数的默认值取 Multiwfn `settings.ini` 的默认值。

## 文档

| 文档 | 中文 | English |
|---|---|---|
| 构建与测试 | [doc/build.zh-CN.md](doc/build.zh-CN.md) | [doc/build.md](doc/build.md) |
| 命令行 | [doc/cli.zh-CN.md](doc/cli.zh-CN.md) | [doc/cli.md](doc/cli.md) |
| Python 接口 | [doc/python.zh-CN.md](doc/python.zh-CN.md) | [doc/python.md](doc/python.md) |
| 用户自定义函数 | [doc/user-functions.zh-CN.md](doc/user-functions.zh-CN.md) | [doc/user-functions.md](doc/user-functions.md) |
| 交换相关泛函 | [doc/functionals.zh-CN.md](doc/functionals.zh-CN.md) | [doc/functionals.md](doc/functionals.md) |
| 绘图与三维显示 | [doc/viz.zh-CN.md](doc/viz.zh-CN.md) | [doc/viz.md](doc/viz.md) |
| 验证状态 | [doc/status.zh-CN.md](doc/status.zh-CN.md) | [doc/status.md](doc/status.md) |

不带参数运行 `openmtf` 会打印完整的用法说明。

## 验证

结果在 Multiwfn 2026.11.29 的示例波函数集上与原版二进制逐值对照，容差为参考值最后一位的 1 个单位。对照脚本在 `tools/parity/`（统一引擎是 `tools/parity/parity.py` 和包 `tools/parity/openmtf_parity/`；较早的逐分析脚本现在是它的薄包装），容差在 `refdata/tolerances.toml`，报告在 `experiments/`。各部分的具体数字、已知差异和 openMTF 修正的原版 bug 见 [doc/status.zh-CN.md](doc/status.zh-CN.md)。

命令行与 Python 模块之间由 `tools/api/check_consistency.py` 检查一致性（最近一次运行 35 个 stable 命令）。

## 致谢

openMTF 的开发使用了由阶跃星辰[「阶跃科研助力计划（StepThesis）」](https://platform.stepfun.com/stepthesis)提供的大语言模型支持。

## 许可与引用

openMTF 是开源软件，不出售，采用 [MIT 许可证](LICENSE)。

开发过程中以卢天的 Multiwfn 作为兼容性和数值参考。发表使用 openMTF 的研究时，请引用：

   - Tian Lu, Feiwu Chen, *J. Comput. Chem.* **33**, 580–592 (2012). [DOI: 10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885)
   - Tian Lu, *J. Chem. Phys.* **161**, 082503 (2024). [DOI: 10.1063/5.0216316](https://doi.org/10.1063/5.0216316)

参考来源见 [UPSTREAM.md](UPSTREAM.md)，归属摘要见 [NOTICE](NOTICE)。

第三方组件沿用各自的许可证：[Eigen](https://eigen.tuxfamily.org)（MPL2）、[libcint](https://github.com/sunqm/libcint)（BSD-3）、[libxc](https://libxc.gitlab.io)（MPL2）、[Catch2](https://github.com/catchorg/Catch2)（BSL-1.0）、[pybind11](https://github.com/pybind/pybind11)（BSD-3）。
