# 用户自定义实空间函数

[English](user-functions.md)

Multiwfn 的函数 100 是“用户自定义函数”，由 `settings.ini` 的 `iuserfunc` 选择。openMTF 用 `--func 100` 加 `--user N`
（编号相同），参数用 `--user-par NAME=VALUE`（可重复）。

```
openmtf func water.fch --func 100 --user 1200 --user-par ked=5 --xyz 0 0 1
openmtf integrate water.fch --func 100 --user 1000 --user-par xc=84
openmtf grid water.fch --func 100 --user 98 --quality medium --cube dual.cub
openmtf topo water.fch --user 50 --func 100 --search 2 --search 3 --summary
openmtf surface water.fch --user 98 --mapped -1 --analyze
openmtf other water.fch --actions "moment=3:100:1200:ked=5|1"
```

```python
w.func(100, pts, user=1200, user_par={"ked": 5})     # 也可以写 user_par=["ked=5"]
w.integrate(100, user=1000, user_par={"xc": 84})
```

`func`、`point-report`、`integrate`、`line`、`plane`、`grid`、`fuzzy`、`topo`、`basin`、`surface` 都支持。后三个命令里，
`--user` 和 `--user-par` 要写在用到该函数的动作前面；`--mapped -1` 把它映射到分子表面。`openmtf other` 中需要选函数的动作写
`100:N[:NAME=VALUE...]`。

## 函数

| `--user` | 函数 |
|---|---|
| −3、−1 | 格点文件（`grid`）的三次样条 / 三线性插值 |
| −2 | 准分子密度 |
| 1、2 | α、β 密度 |
| 3、6、9 | r²ρ；4πr²ρ；形状函数 ρ/N |
| 4、5 | Weizsäcker 势；Weizsäcker 动能密度 |
| 7、1204 | 局部温度，用 G(r) 或用 `ked` 选的动能密度（`uservar` 为密度截断） |
| 8 | 平均局部静电势 V/ρ |
| 10、11、−11 | 势能密度；能量密度；乘以（维里比 − 1）的能量密度 |
| 12、14、39 | 核吸引能密度；电子的 ESP；去掉核 `skipnuc` 的 ESP |
| 13、17、25、35 | G/ρ；H/ρ；\|∇ρ\|/2ρ；\|V\|/G |
| 15、16 | 键金属性及其无量纲形式 |
| 18、19、20、37 | RoSE；SEDD；DORI；强共价相互作用指数 SCI |
| 21–23 | 电偶极矩 x、y、z 分量的被积函数 |
| 24 | 近似线性响应核（`--ref`，闭壳层） |
| 26 | Thomas-Fermi 动能密度 |
| 27、−27、28、29 | 局部电子亲和能；局部电子附着能；局部 Mulliken 电负性；局部硬度（需要虚轨道） |
| 30、31、32、115 | 椭率；η 指数；η − 1；刚度 |
| 33、34 | 作用于分子中一个电子的势 PAEM，用对密度 / 用交换相关势 |
| 36 | on-top 对密度 |
| 38 | 密度 Hessian 第二本征矢与 `plane` 法向的夹角 |
| 40–47 | 位阻能量密度、势、电荷、力；阻尼势及其力；阻尼力；阻尼电荷（`steric-add`、`steric-cutrho`、`steric-const`） |
| 49、50、51、52 | 相对 Shannon 熵（`atomwfn`）；Shannon 熵；Fisher 与第二 Fisher 信息密度 |
| 53、54 | Ghosh 熵密度，用 G(r) / G(r) − ∇²ρ/8 |
| 55、56、100 | ρ²；ρ³；ρ² |
| 57–59 | 相对准分子的 g₁、g₂、g₃（`atomwfn`） |
| 60–62、63–65、66–67 | Pauli 势、力、电荷；量子势、力、电荷；静电力、电荷 |
| 68、69、−69、110–113 | SBL 能量分解的各项和总量：能量、势、力、电荷 |
| 70 | 相空间定义的 Fisher 信息密度 |
| 71–74、75–78 | 线动量密度 / 磁偶极矩密度的 x、y、z 分量和大小 |
| 79、80 | 能量密度的梯度模和 Laplacian |
| 81–83、84–86 | K(r) / G(r) 的 x、y、z 分量 |
| 87–89、90 | 局部总、动态、非动态电子相关；FOD（需要自然轨道或分数占据） |
| 91 | IGMH 模型中 `frag1` 与 `frag2` 之间的 Δg_inter |
| 92–94 | vdW 势、排斥势、色散势（`probe`） |
| 95–98 | 轨道权重 f⁺、f⁻、f⁰、双描述符（`orbwei-delta`） |
| 99 | IRI |
| 101、102、103 | ESP 的正部、负部；电场强度大小 |
| 114、1200–1203、1210 | `ked` 动能密度：减 Weizsäcker；本身；减 Weizsäcker；减 G(r)；与 G(r) 之差的绝对值；它的势（`ked` = 3、5、7） |
| 116–118 | 应力张量刚度、极化率、椭率 |
| 802–807、812–817 | LSB 函数 2–7 及其倒数 |
| 819、820、821 | USI；BNI；ρ^(4/3)/\|∇ρ\| |
| 900–902 | x、y、z |
| 910–914 | 原子 `uservar` 的权重：Hirshfeld；两套半径的 Becke；LT1、LT2 |
| 999 | 局部 Hartree-Fock 交换能 |
| 1000、1100、1101、1102 | 交换相关能量密度 `xc`；闭壳层、α、β 的交换相关势 |
| 1303 | 轨道的分数阶导数，阶数 `alpha`、内层整数阶 `p`（0 或 1）；对应菜单 1000 → 1303 |
| 10000 + N | 标准函数 N |

没有的编号：−10（原版的测试代码）、200（随机数）、48（原版未定义）。

## 参数

| 名称 | 默认 | 对应的原版设置 |
|---|---|---|
| `uservar` | 0 | `uservar`；与 `ked` 合用时是附加 Laplacian 项的除数 |
| `ked` | 0 | `iKEDsel`，1–24 |
| `xc` | 84 | `iDFTxcsel`：0 LSDA-X，1 B88，2 PBE-X，3 PW91-X，30 VWN5，31 P86，32 LYP，33 PW91-C，34 PBE-C，70 B97，71 HCTH407，80 SVWN5，81 BP86，82 BLYP，83 BPW91，84 PBE，85 PW91 |
| `skipnuc` | 0 | `iskipnuc` |
| `special` | 0 | `ispecial`：1 = Pauli 势和量子势用严格定义（需要 `ked`） |
| `steric-add`、`steric-cutrho`、`steric-const` | 1e-4、0、0 | `steric_addminimal`、`steric_potcutrho`、`steric_potcons` |
| `orbwei-delta` | 0.1 | 轨道权重函数的 delta（a.u.） |
| `plane` | — | `A,B,C`，函数 38 所用平面的法向 |
| `alpha`、`p` | 0、1 | 函数 1303 的阶数和内层阶数 |
| `probe` | 6 | `ivdwprobe` |
| `atomwfn` | — | 元素波函数目录（`C .wfn`、`Cl.wfn` 等） |
| `grid` | — | −1 和 −3 的格点文件 |
| `frag1`、`frag2` | — | 函数 91 的两组原子 |

泛函由 libxc 计算，见 [functionals.zh-CN.md](functionals.zh-CN.md)。

## 能量信息项目（主菜单 2000）

```
openmtf other water.fch --actions "energy-info=INFO,DENSITY[,scaled][|promol=DIR 或 |ref=FILE][|grid=GRID][|NAME=VALUE...]"
```

INFO：1 Shannon 熵，2 Fisher 信息，3 另一种 Fisher 信息，4–6 是相对于参考态的同类量（`promol`：由元素波函数目录生成的准分子；
`ref`：另一个波函数文件）。DENSITY：1 总能量，2/−2 动能 K(r)/G(r)，3 静电，4 交换相关（`xc`），5 Weizsäcker，6 Pauli（`ked`），
7/−7 费米量子能。`scaled` 把能量密度除以它的积分。给出 `grid` 时写 `ITA.cub`，否则打印积分和各原子的贡献。能量密度为负的地方，
1、3、4、6 的对数得 NaN，与原版相同。Python：`openmtf.other.energy_information`。

## 与原版的差别

- 74、78 是大小；原版给出的是平方。
- 42、43、46、47 和势（41）一样包含 EDF 内层密度；原版求导时漏了。
- `xc` 为 0、30、80（LDA）时的 1100、1101、1102：原版用了没有赋值的导数。
- 1303 取一般 `alpha`：原版 2F2 的参数少了因子 1/2。openMTF 直接计算定义中的积分。
- 36、46、47 在原版里会改全局变量，多线程时个别点可能出错。
- `ked=21`（LG94）用约化梯度的 6 次方；原版写成乘以 6。
- `energy-info` 用静电能量密度并以准分子为参考时，原版给准分子用了分子的 ESP。
- 999：原版的单精度常数带来 3–5 × 10⁻⁸ 的相对误差。
- PW91 相关（`xc` = 33、83、85）用 libxc 的，与原版略有不同（[functionals.zh-CN.md](functionals.zh-CN.md)）。
- 1101、1102 用解析式；原版用数值差分。
