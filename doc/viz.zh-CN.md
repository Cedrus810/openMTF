# 绘图与三维显示（`openmtf.viz`）

[English](viz.md)

`openmtf.viz` 用来画 openMTF 的结果：线图、平面图、散点图、矩阵图用 Matplotlib；分子、等值面、临界点与路径、分子表面、盆用 VTK。它替代 Multiwfn 的 DISLIN 图形层，是放在编译模块旁边的纯 Python 包。Matplotlib（2D）和 VTK（3D）都是可选依赖，只有用到对应视图时才需要。

```sh
pip install matplotlib vtk          # 装进运行 openMTF Python 模块的那个环境
PYTHONPATH=build/python python3 -m openmtf.viz --help
```

没有显示器时，3D 图走离屏渲染（VTK 自动选 EGL 或 OSMesa；VTK ≥ 9.4 的 wheel 不需要 Xvfb）。`--show` 打开交互窗口，需要显示器。

## 命令行

```
python3 -m openmtf.viz line    line.txt | <波函数> --func N --atoms a,b   [--unit angstrom] [--log-y] [--y-range lo,hi] -o line.png
python3 -m openmtf.viz plane   plane.txt | <波函数> --func N (--atoms a,b,c | --axis xy --at V) [--n 200,200]
                               [--kind fill+contour] [--levels general|elf|v1,v2,...] [--vmin V --vmax V]
                               [--molecule <波函数>] [--cps CPs.txt --paths paths.txt] -o plane.png
python3 -m openmtf.viz scatter output.txt [--xcol 4 --ycol 5] [--x-range lo,hi --y-range lo,hi] -o scatter.png
python3 -m openmtf.viz matrix  table.txt [--cmap 名称 --vmin V --vmax V] -o matrix.png
python3 -m openmtf.viz cube    a.cub [--iso 0.05] [--one-sign] [--style solid|mesh|points] [--mo k]
                               [--color-by b.cub --range lo,hi --cmap bgr --colorbar 标题] -o iso.png
python3 -m openmtf.viz mol     <文件> [--labels] -o mol.png
python3 -m openmtf.viz topo    <波函数> [--func N] [--ring-paths] [--cps CPs.txt --paths paths.txt] -o topo.png
python3 -m openmtf.viz surface <波函数> [--surface 1:0.001] [--mapped 1] [--range lo,hi] [--labels] -o esp.png
python3 -m openmtf.viz basin   <波函数 | cube> [--func N] [--grid-mode 1-4] [--min-value 0.001] [--basins 1,2] -o basins.png
python3 -m openmtf.viz scene   <输出>.scene.json [-o 另一个.png] [--show]
```

- `-o` 的扩展名决定格式：2D 视图可写 `.png`、`.svg`、`.pdf` 等；3D 视图写 `.png`（图片），或写 `.gltf`、`.glb`、`.obj`、`.vtm`、`.vtp`（几何文件，供其它查看器用）。
- 3D 视图的选项：`--size W,H`（默认 2000,2000，同原版）、`--angles XVU,YVU[,zoom]`（默认 150,30，同原版）、`--parallel`、`--opacity`、`--labels`、`--show`。
- `--nthreads` 传给核心库，用于需要计算的视图（从波函数出发的 line/plane、topo、surface、basin）。
- `plane --kind` 用 `+` 组合以下几种：`fill`（色填图）、`contour`（等值线，正值实线、负值虚线）、`gradient`（梯度线）、`vector`（矢量场）。
- `topo` 不给 `--cps/--paths` 时，依次搜索核、原子对、三原子、四原子，并生成 (3,−1)→(3,−3) 路径；加 `--ring-paths` 再生成 (3,+1)→(3,+3) 路径。
- 按原版 `RDGfill.vmd` 的样式画 NCI 图：先运行 `openmtf weak <波函数> --option 1 --cubes`，再运行 `cube func2.cub --iso 0.5 --color-by func1.cub --range -0.035,0.02 --colorbar "sign(lambda2)rho (a.u.)"`。

### 场景文件

每次出图都会写一个 `<输出>.scene.json`（加 `--no-scene` 不写），里面记录：视图类型、全部参数、每个输入文件的路径和 SHA-256、实际用到的显示参数（范围、等值线值、色表、各类对象的个数、显示了哪些 CP 和原子），3D 视图还记录相机。`scene <文件>` 按它重画同一张图。若输入文件已经改过，会打印警告说明是哪个文件，并按当前文件画。

## Python

```python
import openmtf
from openmtf import viz

w = openmtf.load("H2O.fch")
mol = viz.Molecule.from_wavefunction(w)

curve = viz.Curve.from_line_result(w.line(1, atoms=[1, 2], npts=300), mol, atoms=[1, 2])
fig, params = viz.plot_line(curve, unit="angstrom")
viz.save(fig, "line.png")

field = viz.PlaneField.from_plane_result(w.plane(9, atoms=[1, 2, 3], n=[200, 200]))
fig, params = viz.plot_plane(field, kind="fill+contour", levels="elf", molecule=mol)

vol = viz.Volume.from_grid_result(w.grid(4, {"quality": "medium"}, orbital=5), mol)
scene = viz.Scene(size_px=(1000, 1000)).add_molecule(mol, labels=True).add_isosurface(vol, 0.05)
scene.render_png("mo5.png")
scene.export("mo5.gltf")
scene.show()                                   # 交互窗口，需要显示器
```

数据对象（`openmtf.viz.data`）：`Molecule`、`Curve`、`PlaneField`、`Scatter`、`Matrix`、`Volume`、`Mesh`、`Topology`、`Basins`。每个对象都有两类入口：一是读 openMTF 输出文件的读入函数（`read_line_txt`、`read_plane_txt`、`Volume.read_cube`、`Topology.read_files` 等），二是从 Python 结果构造的函数（`from_line_result`、`from_plane_result`、`from_grid_result`、`Mesh.from_surface`、`Topology.from_topology`、`Basins.from_basins`）。每个对象带一条 `source` 记录（文件路径和 SHA-256，或生成它的调用）。长度单位为 Bohr，数值单位为 a.u.。

`Scene` 的图层方法：`add_molecule`、`add_atom_labels`、`add_cell`、`add_isosurface`、`add_colored_isosurface`、`add_plane`、`add_mesh`、`add_points`、`add_topology`、`add_basins`。相机：`set_view(azimuth, elevation, zoom)`、`camera()`/`set_camera()`。输出：`render_png`、`export`、`show`。`params()` 列出画了哪些东西。

## 照搬原版的默认值

| 项目 | 取值 | 出处 |
|---|---|---|
| 原子球 | 半径为 vdW 半径的 1/4；颜色同 `loadsetting`（H 白，C (0.85,0.85,0.55)，N (0.5,0.5,1)，O (1,0.2,0.2) 等） | `plot.f90:206`、`fileIO.f90:9725` |
| 键 | 距离 < 1.15 ×（两原子共价半径之和）时成键；管半径 0.2 Bohr，颜色 (0.1,1,0.1) | `plot.f90:240`、`define.f90:417,465` |
| 等值面颜色 | 同号 (0.3,0.75,0.3)，异号 (0.3,0.45,0.9) | `define.f90:445` |
| CP | (3,−3) 紫色，半径 0.15；(3,−1) 橙、(3,+1) 黄、(3,+3) 绿，半径 0.1 Bohr；2D 图中 (3,−1) 为蓝色 | `define.f90:419-420` |
| 路径 | 管半径 0.03 Bohr，按路径类型着色（键径为 (0.9,0.7,0)） | `plot.f90`、`topology.f90:2044` |
| 生成路径之后 | 隐藏原子和键，保留原子标签 | `topology.f90:1570` |
| 表面极值点 | 极小蓝、极大红，半径 0.15 Bohr | `plot.f90:466-485` |
| 视角 | XVU = 150°，YVU = 30°；观察者位于 (sin XVU cos YVU, cos XVU cos YVU, sin YVU) 方向 | `define.f90:466` |
| 线图 | 红线，线宽 5，Y = 0 处画灰色虚线，两端原子处画红点；尺寸 1600×1000 | `plot.f90:812` |
| 等值线 | ±1e-3、±2/4/8×10^k×1e-3（k = 0…9）；ELF/LOL 取 0–1、步长 0.05；正值实线、负值虚线，黑色 | `0123dim.f90:3266`、`define.f90:432` |
| 色填图 | DISLIN `RAIN` 色表（`dislin_rain`，从原版存的图上采样）；默认不标原子 | `plot.f90:2064`、`0123dim.f90:625` |
| 平面图上的原子/CP 标记 | 只标离平面 0.5 Bohr 以内的 | `define.f90:416` |

以下几处有意与原版不同：

- 线图横坐标用每个点的真实距离 (i−1)·步长。原版写出和绘制的都是 i·步长（i 从 1 开始），原子标记却用真实距离，所以原版图上曲线比原子标记偏右一个步长（`0123dim.f90:168,247`）。读原版或 `openmtf line` 写出的 `line.txt` 时也按真实距离处理。
- `plane.txt` 第 4–5 列是 i·d（i 从 1 开始），而原版作图用 (i−1)·d（`0123dim.f90:1776`、`plot.f90:1198`）。读入时按作图坐标处理，所以画出来与原版图一致。
- 梯度线和矢量场由平面采样值的中心差分得到；原版是对解析梯度积分，所以在原子核附近线的走向可能不同。仅影响显示。
- 原版 GUI 里没有、这里新增的：按映射函数给分子表面着色（蓝白红）、用另一个格点给等值面着色（NCI，配色同原版的 VMD 脚本）、盆表面（做过平滑，仅影响显示）、几何文件导出、场景文件。
- 原版 3D 图里的坐标轴框和网格这里不画。

暂未提供：光谱、DOS、跃迁热图和响应矢量（P5 暂缓），以及能带图、STM 图和能级图。
