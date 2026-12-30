# 交换相关泛函

[English](functionals.md)

openMTF 用 [libxc](https://libxc.gitlab.io) 7.0.0 计算交换相关泛函。另有一套自写的实现，程序不调用它，保留作备用，并在测试中与 libxc
互相核对。

用到泛函的地方：[用户自定义函数](user-functions.zh-CN.md) 34、60–62、69、−69、110、1000、1100–1102（`special=1` 时还有 63–65、111–113），以及能量信息项目
（菜单 2000）的能量密度 4、7、−7。

## 编号

`--user-par xc=N` 沿用 Multiwfn 的 `iDFTxcsel`：

| `xc` | 泛函 | libxc |
|---|---|---|
| 0 | Slater 交换（LSDA） | `XC_LDA_X` |
| 1 | B88 交换 | `XC_GGA_X_B88` |
| 2 | PBE 交换 | `XC_GGA_X_PBE` |
| 3 | PW91 交换 | `XC_GGA_X_PW91` |
| 30 | VWN5 相关 | `XC_LDA_C_VWN` |
| 31 | P86 相关 | `XC_GGA_C_P86` |
| 32 | LYP 相关 | `XC_GGA_C_LYP` |
| 33 | PW91 相关 | `XC_GGA_C_PW91` |
| 34 | PBE 相关 | `XC_GGA_C_PBE` |
| 70 | B97（半局域部分，不含精确交换） | `XC_HYB_GGA_XC_B97` |
| 71 | HCTH/407 | `XC_GGA_XC_HCTH_407` |
| 80–85 | SVWN5（0+30）、BP86（1+31）、BLYP（1+32）、BPW91（1+33）、PBE（2+34，默认）、PW91（3+33） | 对应两项之和 |

总密度不超过 1e-20 时返回 0，与原版相同。

## 与原版 Multiwfn 的差别

- **PW91 相关（33、83、85）**：libxc 与原版的结果不同。梯度系数 C(r_s)（Rasolt–Geldart）的分母，原版是
  1 + 8.723 r_s + 0.472 r_s² + 0.07389 r_s³，libxc 7.0.0 的 PW91 相关少了最后的三次项，而它自己的 P86 含这一项。加回这一项后两者相等
  （`tests/test_dftxc.cpp`）。在 H2O、CH3 的测试点上，能量密度的相对差最大 2.5e-5；CH3 上单独 PW91 相关的势最大 0.6 %，
  BPW91 和 PW91 的势最大 6e-5。
- **LDA 势（0、30、80）**：原版用了没有赋值的导数，结果是错的；openMTF 的正确。
- 其余泛函的能量密度和闭壳层势，在印出的 10 位数字内与原版一致。开壳层势原版用数值差分，相对差在 1e-8 以内。

## 自写的实现

| 文件 | 内容 |
|---|---|
| `cpp/src/dftxc.hpp` | 两套实现的共同接口 |
| `cpp/src/dftxc_libxc.cpp` | `XcFunctional`：libxc，程序使用 |
| `cpp/src/dftxc.cpp` | `own_xc_energy_density`、`own_xc_derivatives`：自写，备用 |
| `tests/test_dftxc.cpp` | 两套互相核对 |

- 覆盖上表全部 17 个编号，按论文公式编写，没有翻译原版所用的 Fortran 库（该库的许可要求源码不得修改）。
- 每个泛函写成一个模板函数，用 `double` 算能量，用二阶自动微分类型 `Jet` 同时得到对
  (ρα, ρβ, \|∇ρα\|², \|∇ρβ\|², ∇ρα·∇ρβ) 的全部一阶、二阶导数，不需要手推导数。
- 公式出处：VWN5（Can. J. Phys. 58, 1200）；B88（PRA 38, 3098）；P86（PRB 33, 8822）配 PZ81（PRB 23, 5048）；LYP（PRB 37, 785）；
  PW91（PRB 46, 6671）配 PW92（PRB 45, 13244）；PBE（PRL 77, 3865）；B97（JCP 107, 8554）；HCTH/407（JCP 114, 5497）。
- 常数取法：PW91、B97、HCTH 用 PW92 论文的舍入参数，PBE 用高精度参数；HCTH/407 反自旋相关的第三个系数取 −19.2218，与原版和 libxc 一致。

**精度**（2026-12-29 实测，每个泛函 4000 个随机点，ρ 从 1e-6 到 1e2，闭壳层和自旋极化都有）：除 33、83、85 外，与 libxc 的能量密度、一阶、
二阶导数的相对差最大 1.6e-13。33、83、85 的差别就是上面说的三次项，自写实现含这一项，与原版一致。

**以后可以用在哪里**

- 要逐位重现原版的 PW91 相关时。
- 不想依赖 libxc 的构建。
- 核对 libxc 新版本，或作为新泛函的模板。

**怎样换用**：`cpp/src/userfunc.cpp` 只在 `xc_energy` 和 `xc_potential` 两处调用泛函。把 `s.xc->energy_density(x)`、`s.xc->derivatives(x)`
换成 `own_xc_energy_density(u.xc, x)`、`own_xc_derivatives(u.xc, x)` 即可，参数和返回值相同。

**怎样加泛函**

- 只用 libxc：在 `dftxc_libxc.cpp` 的 `functional_ids()` 加一行。目前支持 LDA 和 GGA；meta-GGA 还需要动能密度，要扩展 `XcInput`。
- 自写：在 `dftxc.cpp` 加一个 `template <class T> T name(const Spins<T>&)`，返回单位体积的能量，在 `energy()` 里登记，并把编号加进
  `tests/test_dftxc.cpp`。

## 引用和许可

用到泛函时请引用 libxc：S. Lehtola, C. Steigemann, M. J. T. Oliveira, M. A. L. Marques, SoftwareX 7, 1–5 (2018)，以及所用泛函的原始论文。
libxc 的许可是 MPL-2.0；openMTF 静态链接未经修改的 7.0.0，源码由 CMake 从 libxc 官方仓库下载。
