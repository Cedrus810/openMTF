# openMTF

Multiwfn 2026.11.29（Fortran）的 C++20 重写。开源、不出售，须引用 Multiwfn 原始论文。

## 必读

- 接手先读交接文档 `docs/STATE.md`（当前在哪、下一步、指针）。
- 设计稿：`docs/PLAN_overall.md`（分期、已定决策、各期状态、待用户定）。动哪一期，就全文读那一期的计划 `docs/plans/P*.md` 和验收记录 `docs/acceptance/`。

## 规则

- 不写、不编译 Fortran（用户 2026-12-01："我说了 我们 不 fortran 了 我们换语言了"）。参考答案用官网预编译版 `Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/`；Fortran 源码只读，结构索引 `docs/decompose/struct.json`。
- 原版 bug 在 openMTF 里修正并逐条记录（用户 2026-12-05 定）。
- 容差 `refdata/tolerances.toml`：逐值 ≤ 参考值最后一位的 1 个单位（用户 2026-12-02："可"）；其余判据都由用户定。
- 运行一律在本地盘 `/home/kasuga/scratch/openMTF_p0/`，跑完只把打包文件写回 NFS（2026-12-01 NFS 故障后定的做法）。不在 NFS 上做大量并发的小文件读写。
- 构建目录必须在本地盘：`cmake -S /home/ruigengji/openMTF -B /home/kasuga/scratch/openMTF_build -DOPENMTF_DEPS_DIR=/home/kasuga/scratch/openMTF_deps -DPython_EXECUTABLE=/usr/bin/python3 && cmake --build /home/kasuga/scratch/openMTF_build -j 16`。
- 原版只在 181 上能跑（依赖 `libXm`）：`/lib64/ld-linux-x86-64.so.2 ./Multiwfn`，stdin 驱动，设 `OMP_STACKSIZE`（P0 计划"输入"）。

## 环境登记

| 环境 | 用途 | 生产环境？ |
|---|---|---|
| `/usr/bin/python3`（3.14） | 构建与测试；没有 matplotlib/vtk | — |
| `/tmp/openmtf-p7r`（venv，3.14，matplotlib + vtk） | P7-R 留下，P7 开发暂用 | 否 |
| `/home/ruigengji/miniforge3/envs/openmm_dev`（3.12，有 matplotlib、无 vtk） | 只读使用，配 `/home/kasuga/scratch/openMTF_build_py312` | 未答复（2026-12-14 问过） |
