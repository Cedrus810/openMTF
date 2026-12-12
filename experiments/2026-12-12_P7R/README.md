# P7-R 可视化后端原型

验收基准：`docs/plans/P7_visualization.md`。本目录只做 P7-R 的视图清单和后端原型，不改变数值核心。

## 1. 原版视图与交互清单

来源：`GUI.f90`、`plot.f90` 与 `settings.ini`。

| 视图 | 原版入口 | 主要交互/显示项 |
|---|---|---|
| 结构/轨道 | `GUI.f90:63 drawmolgui` | 轨道选择；等值面实体/网格/点/透明；正负颜色交换；质量 25k–1.5M 点；旋转/缩放/焦点/正交投影；原子样式、标签、键、晶胞、数据范围；保存画面与设置 |
| 等值面 | `GUI.f90:427 drawisosurgui` | 同号/异号样式；等值值；分子、原子标签、轴、数据范围、晶胞；非正交格点警告；保存 `isosur.ini` |
| 平面 | `GUI.f90:360 drawplanegui` | 水平/垂直角度；旋转、缩放、重置、保存 |
| 拓扑 | `GUI.f90:630 drawmoltopogui` | CP 标签/颜色；路径、盆表面；分子、轴、晶胞；四类 CP 开关；原子/CP/标签大小 |
| 定量表面 | `GUI.f90:759 drawsurfanalysis` | 最小/最大标签与位置；原子标签、轴；原子和标签大小 |
| 盆 | `GUI.f90:840 drawbasinintgui` | 盆选择；吸引子标签；盆内部；分子、轴；原子/吸引子/标签大小 |
| 域/空腔 | `GUI.f90:973 drawdomaingui` | 域选择与域中心；分子、轴、原子标签、晶胞、边界原子 |
| 线图 | `plot.f90:812 drawcurve` | Bohr/Angstrom；线性/对数 Y；轴标签与位数；零线、竖线、原子标记；PNG/PDF/SVG 等导出 |
| 散点 | `plot.f90:934 drawscatter` | 一组或两组散点；4:3/1:1；轴标签 |
| 热图 | `plot.f90:1021 drawmatcolor` | 矩阵、插值、色标、轴标签、截断/透明策略 |
| 平面场 | `plot.f90:1095 drawplane` | 颜色/等值线/梯度/矢量场；CP/路径叠加；Bohr/Angstrom |

默认值：`graphformat=png`，线图 `1600×1000`，2D `1500×1200`，3D `2000×2000`，线图标点位数 `3,3`；等值面同号 RGB `(0.3,0.75,0.3)`，异号 `(0.3,0.45,0.9)`。

## 2. 原型数据

同一份 H2O 数据供三个后端使用：

- `line.txt`：O–H 线，200 点，5 列；X 为 Angstrom，Y 为 a.u.。
- `mo5.cub`：MO 5，17³ 点，原点 `(-4,-4,-4)` Bohr，轴长 `0.5` Bohr。
- `mo5_49.cub`：MO 5，49³（117,649）点，用于较大输入基准。

SHA-256：

```text
line.txt     8a5f8c64c7b1246ff8361e9c68e61dc1f5d2a8fc699a358b96d364ff0b0a8661
mo5.cub      11bcdee151762620aedfc243d1c041a14a7f6c099364274d9aa3c30d39666317
mo5_49.cub   34e7b4f96188a610079a72555f4116b80981c525036ce4e816df80c922bf263d
```

## 3. 候选后端

| 后端 | 2D/3D | 交互 | 无显示导出 | 49³ 实测 | 依赖体积 | 结论 |
|---|---|---|---|---|---|---|
| Matplotlib 3.11.2 | 2D 强；3D 静态可用 | GUI 嵌入有限，Web 交互弱 | Agg PNG/SVG/PDF | 1.44 s，107 MiB RSS | 约 37 MiB（另需 NumPy/SciPy/scikit-image） | 2D 出版/静态导出最轻 |
| Plotly 7.2.0 | 2D/3D WebGL | 浏览器旋转/缩放/悬停 | 自包含 HTML；静态 PNG 需 Kaleido+Chrome，未测 | 0.60 s，102 MiB RSS | 约 58 MiB（另需 NumPy） | 交互 HTML 最轻、最易分享 |
| VTK 9.7.2 | 原生 2D/3D | 原生交互潜力最强 | Xvfb 离屏 PNG 稳定 | 6.01 s，786 MiB RSS | 约 566 MiB | 3D/无显示最强，但依赖和内存重 |

共同网格提取结果：17³ cube 正/负等值面各 382 顶点、760 三角形；49³ 各 1562 顶点、3120 三角形。

## 4. 目视检查

- 三个后端使用同一 cube、同一 `±0.02 a.u.` 等值值。
- Matplotlib/VTK 线图均为 X=Position、Y=Value；峰位一致。
- 正负相位分别为绿色/蓝色；O/H 原子与键位置一致。
- Plotly HTML 含 `Plotly.newPlot`、`Mesh3d`、`Scatter3d`，可离线打开。
- 打包输出：`prototype_outputs.tar.zst`（含 `out/`、`out_large/`、`data/`）。

## 5. 复现

临时环境：

```bash
python3 -m venv /tmp/openmtf-p7r
/tmp/openmtf-p7r/bin/python -m pip install matplotlib plotly vtk scikit-image
```

设 `OPENMTF_PYTHONPATH=<build>/python`，然后：

```bash
/tmp/openmtf-p7r/bin/python experiments/2026-12-12_P7R/render_matplotlib.py \
  --data-dir <p7r>/data --out-dir <p7r>/out --pythonpath <build>/python
/tmp/openmtf-p7r/bin/python experiments/2026-12-12_P7R/render_plotly.py \
  --data-dir <p7r>/data --out-dir <p7r>/out --pythonpath <build>/python
xvfb-run -a /tmp/openmtf-p7r/bin/python experiments/2026-12-12_P7R/render_vtk.py \
  --data-dir <p7r>/data --out-dir <p7r>/out --pythonpath <build>/python
```

较大 cube 加 `--cube-name mo5_49.cub --out-dir <p7r>/out_large`。

## 6. 待用户确认

P7-R 已完成，但图形后端是用户决定。建议选项：

1. **VTK 主后端 + Matplotlib 2D 辅助**：原生 3D 交互与无显示导出最强，适合 CLI/Python 科学工作流。
2. **Plotly 主后端**：交互 HTML 最轻、最易分享，但静态高清导出需额外 Chrome/Kaleido。
3. **Matplotlib 主后端**：静态出版图最轻，3D 交互能力有限。
4. 其他组合或自定。

确认后才进入 P7-M1 数据适配与 2D 基线。
